"""Soft rod whose unknowns are the poses of its nodes, held at both ends.

Its elasticity acts directly on the nodes (add_direct_elasticity) or on mapped strains (add_strain_elasticity).
"""
import math

import numpy as np
import Sofa.Core
from scipy.spatial.transform import Rotation

# The source model has no shear (its strain orders shear_y and shear_z are -1). Here the shear stiffness is
# multiplied by this factor instead. The elements are exact for an arc of circle, so this does not lock.
SHEAR_PENALTY = 100.0


def section_stiffness(rod, shear_penalty=SHEAR_PENALTY):
    area = math.pi * rod["radius"] ** 2
    inertia = math.pi * rod["radius"] ** 4 / 4.0
    shear_modulus = rod["youngModulus"] / (2.0 * (1.0 + rod["poissonRatio"]))
    return {"EA": rod["youngModulus"] * area, "GA": shear_penalty * shear_modulus * area,
            "GI": shear_modulus * 2.0 * inertia, "EIy": rod["youngModulus"] * inertia,
            "EIz": rod["youngModulus"] * inertia}


def damping_ratio(rod):
    """Stiffness-proportional damping [s] equivalent to the damping of the source.

    Its "damping" is a shear viscosity eta: the section damping is eta (J, 3 Iy, 3 Iz, 3 A), 3 eta being the
    viscosity in extension. With nu = 0.5, E = 3 G, and eta / G = 3 eta / E is the ratio for all the strains.
    """
    assert abs(rod["poissonRatio"] - 0.5) < 1e-9, "the damping is proportional to the stiffness for nu = 0.5 only"
    return 3.0 * rod["damping"] / rod["youngModulus"]


def element_strains(poses, length):
    """Strains [kappa ; nu] of the elements for the given poses.

    The data "strain" of the force field is not the strain of the state reached by a step: it is evaluated at its
    beginning, when the end nodes have moved and their neighbours have not.
    """
    poses = np.asarray(poses)
    h, R = length / (len(poses) - 1), Rotation.from_quat(poses[:, 3:])
    phi = (R[:-1].inv() * R[1:]).as_rotvec()
    d = R[:-1].inv().apply(np.diff(poses[:, :3], axis=0))
    angle = np.linalg.norm(phi, axis=1)[:, None] + 1e-9
    # Inverse of the left Jacobian of SO(3) applied to d.
    c = 1.0 / angle ** 2 - (1.0 + np.cos(angle)) / (2.0 * angle * np.sin(angle))
    rho = d - 0.5 * np.cross(phi, d) + c * np.cross(phi, np.cross(phi, d))
    return np.hstack([phi, rho]) / h


def add_direct_elasticity(node, nodes, h, elements, stiffness):
    """Force field acting on the nodes."""
    node.addObject("CosseratFramesForceField", name="elasticity", length=[h] * elements,
                   restStrain=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]], useInertiaParams=True, **stiffness)


class EndStrains(Sofa.Core.Controller):
    """Brings the strains of both end elements up to date once the end nodes have been moved.

    The mapping is applied at the end of a step only. The end nodes move at the beginning of the next one: without
    this, their neighbours would feel the grippers one step late. The event reaches the root, where the nodes are
    moved, before this node.
    """

    def __init__(self, nodes, strain, h, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.nodes, self.strain, self.h = nodes, strain, h

    def onAnimateBeginEvent(self, _event):
        x, v, eps = self.nodes.position.array(), self.nodes.velocity.array(), 1e-6
        with self.strain.position.writeable() as strain, self.strain.velocity.writeable() as rate:
            for element, pair in ((0, slice(0, 2)), (-1, slice(-2, None))):
                def moved(time, x=x[pair], v=v[pair]):
                    turn = Rotation.from_rotvec(time * v[:, 3:]) * Rotation.from_quat(x[:, 3:])
                    return element_strains(np.hstack([x[:, :3] + time * v[:, :3], turn.as_quat()]), self.h)[0]

                strain[element] = moved(0.0)
                rate[element] = (moved(eps) - moved(-eps)) / (2.0 * eps)


def add_strain_elasticity(node, nodes, h, elements, stiffness):
    """Strains [kappa ; nu] of the elements, mapped from the nodes, with Hooke's law. Same discrete model."""
    abscissae = [i * h for i in range(elements + 1)]
    straight = [[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]] * elements
    with node.addChild("strain") as child:
        strain = child.addObject("MechanicalObject", name="state", template="Vec6d", position=straight,
                                 rest_position=straight)
        child.addObject("BeamHookeLawForceField", name="elasticity", length=[h] * elements, useInertiaParams=True,
                        **stiffness)
        child.addObject("Frames2StrainCosseratMapping", name="mapping", input=nodes.getLinkPath(),
                        output=strain.getLinkPath(), curv_abs_input=abscissae, curv_abs_output=abscissae)
        child.addObject(EndStrains(nodes, strain, h, name="endStrains"))


def add_rod_model(node, rod, poses, stiffness=None, add_elasticity=add_direct_elasticity):
    """Nodes, masses and elasticity of the rod. Both end nodes are held: their velocity is prescribed."""
    elements = len(poses) - 1
    h = rod["length"] / elements
    nodes = node.addObject("MechanicalObject", name="nodes", template="Rigid3d", position=np.asarray(poses).tolist())
    add_elasticity(node, nodes, h, elements, stiffness or section_stiffness(rod))
    # Mass rho A h per node (half at the ends), with the rotary inertia of a disc (per unit of mass).
    linear_density = rod["density"] * math.pi * rod["radius"] ** 2
    axial, transverse = rod["radius"] ** 2 / 2.0, rod["radius"] ** 2 / 4.0
    for name, indices, length in (("end_mass", [0, elements], 0.5 * h), ("mass", list(range(1, elements)), h)):
        with node.addChild(name) as mass_node:
            mass_node.addObject("UniformMass", template="Rigid3d", mstate=nodes.getLinkPath(), indices=indices,
                                vertexMass=f"{linear_density * length:.17g} 1 {axial:.17g} 0 0 0 {transverse:.17g} "
                                           f"0 0 0 {transverse:.17g}")
    node.addObject("FixedProjectiveConstraint", name="grippers", indices=[0, elements])
    return nodes


def add_rod_visual(node, rod, nodes, color=(0.30, 0.46, 0.65, 1.0), sides=16):
    """Tube around the nodes."""
    count = len(nodes.position.array())
    ring = [[0.0, rod["radius"] * math.cos(a), rod["radius"] * math.sin(a)]
            for a in np.linspace(0.0, 2.0 * math.pi, sides, endpoint=False)]
    quads = [[i * sides + k, i * sides + (k + 1) % sides, (i + 1) * sides + (k + 1) % sides, (i + 1) * sides + k]
             for i in range(count - 1) for k in range(sides)]
    with node.addChild("visual") as visual:
        visual.addObject("OglModel", name="model", position=ring * count, quads=quads, color=list(color))
        visual.addObject("RigidMapping", input=nodes.getLinkPath(), output="@model", globalToLocalCoords=False,
                         rigidIndexPerPoint=[i for i in range(count) for _ in range(sides)])


def add_rod_collision(node, rod, nodes, group):
    """Polyline through the nodes, thickened by the radius."""
    count = len(nodes.position.array())
    with node.addChild("collision") as collision:
        collision.addObject("MeshTopology", position=nodes.position.array()[:, :3].tolist(),
                            edges=[[i, i + 1] for i in range(count - 1)])
        collision.addObject("MechanicalObject", name="points", template="Vec3d", position=[[0, 0, 0]] * count)
        collision.addObject("LineCollisionModel", contactDistance=rod["radius"], group=group)
        collision.addObject("PointCollisionModel", contactDistance=rod["radius"], group=group)
        collision.addObject("RigidMapping", globalToLocalCoords=False, rigidIndexPerPoint=list(range(count)))


def initial_guess(base, tip, length, elements, turns=0):
    """Poses (x y z qx qy qz qw) along a Bezier curve of the given length, clamped to the frames base and tip.

    The frames follow the curve without twist; the missing rotation at the tip is spread along the rod. It is
    known up to full turns, and each number of turns leads to its own stable equilibrium: see turns.
    """
    s = np.linspace(0.0, 1.0, 2001)[:, None]

    def curve(handle):
        p = [base[:3, 3], base[:3, 3] + handle * base[:3, 0], tip[:3, 3] - handle * tip[:3, 0], tip[:3, 3]]
        x = (1 - s) ** 3 * p[0] + 3 * s * (1 - s) ** 2 * p[1] + 3 * s ** 2 * (1 - s) * p[2] + s ** 3 * p[3]
        return x, np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))])

    low, high = 0.0, 4.0 * length
    for _ in range(60):
        middle = 0.5 * (low + high)
        low, high = (middle, high) if curve(middle)[1][-1] < length else (low, middle)
    points, arc = curve(low)
    targets = np.linspace(0.0, arc[-1], elements + 1)
    x = np.column_stack([np.interp(targets, arc, points[:, k]) for k in range(3)])
    tangents = np.gradient(points, arc, axis=0)
    t = np.column_stack([np.interp(targets, arc, tangents[:, k]) for k in range(3)])
    t /= np.linalg.norm(t, axis=1)[:, None]
    t[0], t[-1] = base[:3, 0], tip[:3, 0]
    frames = [base[:3, :3]]
    for a, b in zip(t[:-1], t[1:]):
        axis, cosine = np.cross(a, b), float(np.clip(a @ b, -1.0, 1.0))
        sine = np.linalg.norm(axis)
        turn = Rotation.from_rotvec(axis / sine * math.atan2(sine, cosine)) if sine > 1e-12 else Rotation.identity()
        frames.append(turn.as_matrix() @ frames[-1])
    twist = Rotation.from_matrix(frames[-1].T @ tip[:3, :3]).as_rotvec()[0] + 2.0 * math.pi * turns
    poses = []
    for i, (p, R) in enumerate(zip(x, frames)):
        quaternion = Rotation.from_matrix(R) * Rotation.from_rotvec([twist * i / elements, 0.0, 0.0])
        poses.append([*p, *quaternion.as_quat()])
    poses[-1] = [*tip[:3, 3], *Rotation.from_matrix(tip[:3, :3]).as_quat()]
    return np.array(poses)
