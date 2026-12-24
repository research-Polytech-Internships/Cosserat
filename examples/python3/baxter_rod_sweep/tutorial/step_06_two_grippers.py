"""Step 6. The rod held at both ends: it settles into its equilibrium, a U hanging between the hands."""
from step_01_world import add_floor, start
from step_02_table import add_table
from step_03_joints import add_joints
from step_04_meshes import add_meshes
from step_05_rod import ELEMENTS, add_rod


def createScene(root):
    scene = start(root)
    add_floor(scene)
    add_table(scene)
    add_joints(scene)
    add_meshes(scene)
    add_rod(scene, held=[0, ELEMENTS])
    return root
