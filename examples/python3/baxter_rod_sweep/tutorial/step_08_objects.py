"""Step 8. Five free objects, and the contact with the table and the floor. They are dropped from 3 cm."""
import os

from baxter_model import GENERATED
from step_01_world import add_floor, start
from step_02_table import add_table
from step_03_joints import add_joints
from step_04_meshes import add_meshes
from step_05_rod import add_rod
from step_07_motion import add_motion
from table import LIGHT, ROD_GROUP, STATIC_GROUP, box_mesh

ROD_FRICTION = 0.25  # calibrated: the rod climbs over the cone (step 9)


def add_contact_pipeline(scene):
    node, friction = scene.physics, scene.world["friction"]
    node.addObject("CollisionPipeline")
    node.addObject("BruteForceBroadPhase")
    node.addObject("BVHNarrowPhase")
    # The alarm distance must exceed the motion in one step: 4 m/s x 5 ms = 20 mm at the end of a fall.
    node.addObject("LocalMinDistance", alarmDistance=0.022, contactDistance=0.0005)
    contact = "FrictionContactConstraint"
    node.addObject("RuleBasedContactManager", response=contact, responseParams=f"mu={friction}",
                   rules=f"{ROD_GROUP} {STATIC_GROUP} {contact}?mu={friction} "
                         f"{ROD_GROUP} * {contact}?mu={ROD_FRICTION}")


def add_collision_models(node, primitives, **options):
    for primitive in primitives:
        node.addObject(f"{primitive}CollisionModel", **options)


def add_static_collision(scene):
    """Models that do not move, all in one group: they are not tested against each other."""
    options = {"moving": False, "simulated": False, "group": STATIC_GROUP}
    for part in scene.world["statics"]:
        corners, triangles, _ = box_mesh(part["size"])
        points = [[p + c for p, c in zip(corner, part["pose"][:3])] for corner in corners]
        node = scene.physics.table.getChild(part["name"]).addChild("collision")
        node.addObject("MeshTopology", position=points, triangles=triangles)
        node.addObject("MechanicalObject", template="Vec3d", position=points)
        add_collision_models(node, ("Triangle", "Line", "Point"), **options)
    points = [[-3.0, -3.0, 0.0], [3.0, -3.0, 0.0], [3.0, 3.0, 0.0], [-3.0, 3.0, 0.0]]
    node = scene.physics.floor.addChild("collision")
    node.addObject("MeshTopology", position=points, triangles=[[0, 1, 2], [0, 2, 3]])
    node.addObject("MechanicalObject", template="Vec3d", position=points)
    add_collision_models(node, ("Triangle",), **options)


def add_objects(scene, height=0.0):
    scene.objects = {}
    parent = scene.physics.addChild("movables")
    for item in scene.world["objects"]:
        node = parent.addChild(item["name"])
        node.addObject("EulerImplicitIntegrationScheme", rayleighMass=0.0, rayleighStiffness=0.0)
        node.addObject("SparseLDLSolver", name="solver", template="CompressedRowSparseMatrixd")
        pose = [*item["pose"][:2], item["pose"][2] + height, *item["pose"][3:]]
        body = node.addObject("MechanicalObject", name="body", template="Rigid3d", position=[pose])
        node.addObject("RigidBodyMass", mass=[item["mass"]], inertia=[[*item["inertia"], 0.0, 0.0, 0.0]], stiffness=False)
        node.addObject("LinearSolverConstraintCorrection", linearSolver="@solver")

        collision = node.addChild("collision")
        folder = GENERATED if item["shape"] == "box" else LIGHT
        collision.addObject("MeshOBJLoader", name="loader", filename=os.path.join(folder, item["collision"]))
        collision.addObject("MeshTopology", src="@loader")
        collision.addObject("MechanicalObject", name="points", template="Vec3d")
        add_collision_models(collision, ("Triangle", "Line", "Point"))
        collision.addObject("RigidMapping")

        visual = node.addChild("visual")
        visual.addObject("MeshOBJLoader", name="loader", filename=os.path.join(GENERATED, item["visual"]))
        visual.addObject("OglModel", name="model", src="@loader", color=item["color"])
        visual.addObject("RigidMapping", input=body.getLinkPath(), output="@model")
        scene.objects[item["name"]] = body


def createScene(root):
    scene = start(root)
    add_contact_pipeline(scene)
    add_floor(scene)
    add_table(scene)
    add_static_collision(scene)
    add_joints(scene)
    add_meshes(scene)
    add_rod(scene)
    add_motion(scene)
    add_objects(scene, height=0.03)
    return root
