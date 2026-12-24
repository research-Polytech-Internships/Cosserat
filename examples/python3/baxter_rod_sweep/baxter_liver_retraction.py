"""Suspension of a liver by a soft band held by two robot arms.

In abdominal surgery, a soft band may be passed under a lobe to lift it and give access to what it covers. Here the two
arms of Baxter hold the band, slide it below the free lobe of a liver, lift the lobe, hold it for two seconds, and put
it down. A mark on the drape, hidden by the lobe at first, comes into view.

This is a demonstration of the interaction of a Cosserat rod with an organ, NOT a surgical simulator: the shape of the
liver is the example mesh of SOFA, its attachments are simplified, and the properties are orders of magnitude.

    runSofa -l SofaPython3,SofaImGui -g imgui baxter_liver_retraction.py
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import baxter_rod_sweep as reference  # noqa: E402
from baxter_model import SWEEP_FAR, JointTrajectory, load  # noqa: E402
from baxter_rod_sweep_rt import ALARM_DISTANCE, add_physics_node  # noqa: E402
from baxter_soft_objects import ANGLE_CONE  # noqa: E402
from soft_bodies import add_soft_body, load_solid, volumes  # noqa: E402
from table import LIGHT, add_static_world  # noqa: E402

# The first two legs of the sweep bring the band low, between the robot and the table.
NEAR = SWEEP_FAR[1][1]
# Checked from 0.95 to 1.0 and from 0.17 to 0.19. Further, the band slips behind the organ; higher, it crushes it.
REACH, RISE = 0.98, 0.19  # part of the third leg of the sweep that is done, and rotation of the shoulders [rad]
UNDER = {joint: NEAR[joint] + REACH * (angle - NEAR[joint]) for joint, angle in SWEEP_FAR[2][1].items()}
UP = {**UNDER, "s1": UNDER["s1"] - RISE, "left_s1": UNDER["left_s1"] - RISE}
LEGS = [*SWEEP_FAR[:2], (1.5, UNDER, False),  # the band slides on the table, below the lobe
        (1.5, UP, False), (2.0, UP, False), (1.5, UNDER, False),  # lift, hold, put down
        (1.5, NEAR, False), (1.5, {}, False)]
BEFORE, HELD, AFTER = 2.9, 7.9, 12.3  # instants of the checks and of the images [s]

SCALE = 0.03  # the mesh is 6.5 units wide: 19 cm
DENSITY, YOUNG_MODULUS, POISSON_RATIO = 1060.0, 1.0e4, 0.45  # [kg/m3, Pa]: order of magnitude of a healthy liver
CENTRE = (0.64, 0.0)  # on the table [m]
HEIGHT = 0.07  # of the lowest point above the table: the ligaments carry the organ
ATTACHED = 0.2  # part of the depth, on the side away from the robot, that is held by the ligaments
FRICTION = 0.3  # a gauze band
MARK, MARK_RADIUS = (0.72, -0.04), 0.01


def place(points, low, high):
    """From the frame of the mesh (y up, wide along x) to the table (z up, wide along y)."""
    turned = np.stack([points[:, 2], points[:, 0], points[:, 1]], axis=1) * SCALE
    return turned - np.array([0.5 * (low[0] + high[0]) - CENTRE[0], 0.5 * (low[1] + high[1]) - CENTRE[1], low[2] - 0.75 - HEIGHT])


def add_liver(physics):
    points, tetrahedra = load_solid(physics.addChild("liver_mesh"), "mesh/liver.msh")
    turned = np.stack([points[:, 2], points[:, 0], points[:, 1]], axis=1) * SCALE
    low, high = turned.min(axis=0), turned.max(axis=0)
    points = place(points, low, high)
    origin = place(np.zeros((1, 3)), low, high)[0]
    body = add_soft_body(
        physics, "organ", (points, tetrahedra), DENSITY * volumes(points, tetrahedra).sum(), YOUNG_MODULUS,
        POISSON_RATIO, [0.55, 0.16, 0.13, 1.0], damping=0.03,
        skin={"filename": "mesh/liver-smooth.obj", "scale": SCALE,
              "rotation": [90.0, 0.0, 90.0], "translation": origin.tolist()})
    held = np.flatnonzero(points[:, 0] > points[:, 0].max() - ATTACHED * np.ptp(points[:, 0]))
    body.getContext().addObject("FixedProjectiveConstraint", name="ligaments", indices=held.tolist())
    return body


def add_field(parent):
    """What lies under the organ: a drape, and the mark to uncover. Both are thinner than the clearance of the band."""
    with parent.addChild("field") as field:
        x, y, z = CENTRE[0], CENTRE[1], 0.7503
        with field.addChild("drape") as drape:
            drape.addObject("OglModel", name="model", color=[0.24, 0.50, 0.47, 1.0], quads=[[0, 1, 2, 3]],
                            position=[[x + a * 0.19, y + b * 0.33, z] for a, b in ((-1, -1), (1, -1), (1, 1), (-1, 1))])
        with field.addChild("mark") as mark:
            ring = [[MARK[0] + MARK_RADIUS * math.cos(a), MARK[1] + MARK_RADIUS * math.sin(a), z + 0.0004]
                    for a in np.linspace(0.0, 2.0 * math.pi, 24, endpoint=False)]
            mark.addObject("OglModel", name="model", color=[1.0, 0.95, 0.2, 1.0], position=ring,
                           triangles=[[0, i, i + 1] for i in range(1, 23)])


def createScene(root):
    world = load("world.json")
    physics = add_physics_node(root)
    physics.addObject("RequiredPlugin", pluginName=["Sofa.Component.SolidMechanics.FEM.Elastic",
                                                    "Sofa.Component.Mapping.Linear"])
    physics.constraints.multithreading = True
    reference.ROD_OBJECT_FRICTION = FRICTION
    reference.add_contact(physics, FRICTION, ALARM_DISTANCE, ANGLE_CONE)
    tree, joints, poses = reference.add_robot(physics)
    rod_nodes, scheme = reference.add_rod(physics)
    motion = physics.addObject(reference.JointMotion(tree, joints, rod_nodes, scheme.rayleighStiffness.value,
                                                     name="motion"))
    motion.trajectory = JointTrajectory(tree.joints, LEGS)
    add_static_world(physics, world)
    add_liver(physics)
    display = root.addChild("display")
    add_field(display)
    reference.add_robot_visuals(display, tree, poses, directory=LIGHT)
    reference.VIEW = os.path.join(os.path.dirname(os.path.abspath(__file__)), "baxter_liver_retraction.py.view")
    reference.add_view(root)
    return root
