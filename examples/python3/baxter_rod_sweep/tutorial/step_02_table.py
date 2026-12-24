"""Step 2. The table: five boxes that never move."""
from step_01_world import add_floor, start
from table import box_mesh


def add_table(scene):
    table = scene.physics.addChild("table")
    for part in scene.world["statics"]:
        corners, _, quads = box_mesh(part["size"])
        points = [[p + c for p, c in zip(corner, part["pose"][:3])] for corner in corners]
        node = table.addChild(part["name"])
        # Each face has its own vertices: with shared ones, the normals would be averaged and the edges look round.
        node.addObject("OglModel", name="model", color=part["color"], position=[points[i] for quad in quads for i in quad],
                       quads=[[4 * k + i for i in range(4)] for k in range(len(quads))])


def createScene(root):
    scene = start(root)
    add_floor(scene)
    add_table(scene)
    return root
