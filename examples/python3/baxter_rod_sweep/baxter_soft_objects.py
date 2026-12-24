"""Baxter sweeping soft objects off a table with a soft rod.

Same robot, rod and motion as baxter_rod_sweep_rt.py. The five objects are deformable solids (corotational finite
elements on tetrahedra) with the size and the mass of the rigid ones: the rod sinks into them, and they bend before
they slide.

    runSofa -l SofaPython3,SofaImGui -g imgui baxter_soft_objects.py
"""
import os
import sys

from scipy.spatial.transform import Rotation

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import baxter_rod_sweep as reference  # noqa: E402
from baxter_model import load  # noqa: E402
from baxter_rod_sweep_rt import ALARM_DISTANCE, add_physics_node  # noqa: E402
from soft_bodies import add_soft_body, ball, box, frustum  # noqa: E402
from table import LIGHT, add_static_world  # noqa: E402

YOUNG_MODULUS, POISSON_RATIO = 2.0e4, 0.4  # a soft foam [Pa]
# LocalMinDistance only keeps the points that stick out of a surface. On a soft face that lands flat, these are the
# corners: the points between them went through the floor. This tolerance keeps them too.
ANGLE_CONE = 0.3
MESHES = {
    "cuboid": box([0.1, 0.1, 0.2], [2, 2, 4]),
    "block": box([0.12, 0.06, 0.06], [4, 2, 2]),
    "can": frustum(0.035, 0.035, -0.06, 0.06, [3, 3, 4]),
    "sphere": ball(0.07, 4),
    "cone": frustum(0.045, 0.006, -0.03, 0.09, [3, 3, 4]),
}


def add_soft_objects(physics, world):
    parent = physics.addChild("movables")
    for item in world["objects"]:
        points, tetrahedra = MESHES[item["name"]]
        points = Rotation.from_quat(item["pose"][3:]).apply(points) + item["pose"][:3]
        body = add_soft_body(parent, item["name"], (points, tetrahedra), item["mass"], YOUNG_MODULUS, POISSON_RATIO,
                             item["color"])
        # Safety net: an edge that hits the floor at 4 m/s may go through the contact. Without effect above z = 0.
        body.getContext().addObject("PlaneForceField", normal=[0, 0, 1], d=world["floorHeight"], stiffness=2000.0,
                                    damping=1.0, showPlane=False)


def createScene(root):
    world = load("world.json")
    physics = add_physics_node(root)
    physics.addObject("RequiredPlugin", pluginName=["Sofa.Component.SolidMechanics.FEM.Elastic",
                                                    "Sofa.Component.Mapping.Linear",
                                                    "Sofa.Component.MechanicalLoad"])
    # Most of the time goes to the compliance: one linear solve per row of contact.
    physics.constraints.multithreading = True
    reference.add_contact(physics, world["friction"], ALARM_DISTANCE, ANGLE_CONE)
    tree, joints, poses = reference.add_robot(physics)
    rod_nodes, scheme = reference.add_rod(physics)
    physics.addObject(reference.JointMotion(tree, joints, rod_nodes, scheme.rayleighStiffness.value, name="motion"))
    add_static_world(physics, world)
    add_soft_objects(physics, world)
    reference.add_robot_visuals(root.addChild("display"), tree, poses, directory=LIGHT)
    reference.add_view(root)
    return root
