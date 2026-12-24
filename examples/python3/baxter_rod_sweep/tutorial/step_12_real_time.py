"""Step 12. Real time: several steps of physics per image, and systems solved in parallel."""
from types import SimpleNamespace

import step_01_world  # noqa: F401  (sets the paths)
from baxter_model import load
from baxter_rod_sweep import add_view
from baxter_rod_sweep_rt import add_physics_node
from step_04_meshes import add_meshes
from step_09_rod_contact import add_everything
from step_11_measure import add_measure


def createScene(root):
    physics = add_physics_node(root)  # 5 steps of 5 ms per image, in a child node with its own loop
    add_view(root)
    scene = SimpleNamespace(root=root, physics=physics, world=load("world.json"))
    add_everything(scene)
    add_meshes(scene, root.addChild("display"))  # outside the physics: updated once per image
    add_measure(scene)
    return root
