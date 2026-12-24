"""Step 9. The rod touches the objects: it sweeps four of them off the table and climbs over the cone."""
from step_01_world import add_floor, start
from step_02_table import add_table
from step_03_joints import add_joints
from step_04_meshes import add_meshes
from step_05_rod import ELEMENTS, add_rod
from step_07_motion import add_motion
from step_08_objects import add_collision_models, add_contact_pipeline, add_objects, add_static_collision
from table import ROD_GROUP


def add_rod_collision(scene):
    """A polyline through the nodes, thickened by the radius. Lines and points are both needed."""
    node = scene.physics.rod.addChild("collision")
    points = [list(pose[:3]) for pose in scene.rod.position.value]
    node.addObject("MeshTopology", position=points, edges=[[i, i + 1] for i in range(ELEMENTS)])
    node.addObject("MechanicalObject", name="points", template="Vec3d", position=[[0.0, 0.0, 0.0]] * len(points))
    add_collision_models(node, ("Line", "Point"), contactDistance=scene.world["rod"]["radius"], group=ROD_GROUP)
    node.addObject("RigidMapping", globalToLocalCoords=False, rigidIndexPerPoint=list(range(len(points))))


def add_everything(scene):
    """The whole physics, used by the next steps."""
    add_contact_pipeline(scene)
    add_floor(scene)
    add_table(scene)
    add_static_collision(scene)
    add_joints(scene)
    add_rod(scene)
    add_rod_collision(scene)
    add_motion(scene)
    add_objects(scene)


def createScene(root):
    scene = start(root)
    add_everything(scene)
    add_meshes(scene)
    return root
