"""Step 10. The view of the reference animation: its camera, one directional light and its shadows."""
from baxter_rod_sweep import add_view
from step_01_world import start
from step_04_meshes import add_meshes
from step_09_rod_contact import add_everything


def set_view(root):
    root.addObject("VisualStyle", displayFlags="showVisualModels hideBehaviorModels hideCollisionModels")
    add_view(root)


def createScene(root):
    scene = start(root, set_view)  # instead of the plain camera of step 1
    add_everything(scene)
    add_meshes(scene)
    return root
