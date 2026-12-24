"""Step 4. The skin of the robot: one mesh per segment, carried by its frame."""
import os

from step_01_world import add_floor, start
from step_02_table import add_table
from step_03_joints import add_joints
from table import LIGHT


def add_meshes(scene, parent=None):
    parent = parent or scene.physics.robot.segments
    for k, visual in enumerate(scene.tree.visuals):
        if visual["color"][3] < 1.0:
            continue  # translucent markers of the hand sensors
        node = parent.addChild(f"visual_{k:02d}")
        node.addObject("MeshOBJLoader", name="loader", filename=os.path.join(LIGHT, visual["file"]))
        node.addObject("OglModel", name="model", src="@loader", color=visual["color"])
        node.addObject("RigidMapping", input=scene.segments.getLinkPath(), output="@model", index=visual["segment"],
                       globalToLocalCoords=False)


def createScene(root):
    scene = start(root)
    add_floor(scene)
    add_table(scene)
    add_joints(scene)
    add_meshes(scene)
    return root
