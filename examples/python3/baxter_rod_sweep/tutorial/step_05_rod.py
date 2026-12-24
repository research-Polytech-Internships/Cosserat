"""Step 5. The rod: a Cosserat rod, held by the right gripper only. It falls and swings."""
import math

import numpy as np
from rod import add_rod_visual, damping_ratio, initial_guess, section_stiffness
from step_01_world import add_floor, start
from step_02_table import add_table
from step_03_joints import add_joints
from step_04_meshes import add_meshes

ELEMENTS = 60


def add_rod(scene, held=(0, ELEMENTS)):
    rod = scene.world["rod"]
    h = rod["length"] / ELEMENTS
    # Initial shape: a curve of the right length between the two grippers.
    frames = scene.tree.forward(np.array(scene.joints.position.value)[:, 0])
    base, tip = (frames[scene.tree.index[name]] for name in ("right_soft_object", "rod_tip_target"))
    shape = initial_guess(base, tip, rod["length"], ELEMENTS)

    node = scene.physics.addChild("rod")
    scene.rod_scheme = node.addObject("EulerImplicitIntegrationScheme", name="scheme", rayleighMass=0.0,
                                      rayleighStiffness=damping_ratio(rod))
    node.addObject("BTDLinearSolver", name="solver", template="BTDMatrix6d")
    # The unknowns are the poses (position and orientation) of the nodes...
    scene.rod = node.addObject("MechanicalObject", name="nodes", template="Rigid3d", position=shape.tolist())
    # ... and the elastic forces depend on the strains between two neighbours: bending, twist, stretch, shear.
    node.addObject("CosseratFramesForceField", name="elasticity", length=[h] * ELEMENTS, useInertiaParams=True,
                   restStrain=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]], **section_stiffness(rod))
    # Mass of a slice of rod, with the rotary inertia of a disc (per unit of mass).
    mass, axial = rod["density"] * math.pi * rod["radius"] ** 2 * h, rod["radius"] ** 2 / 2.0
    node.addObject("UniformMass", vertexMass=f"{mass} 1 {axial} 0 0 0 {axial / 2} 0 0 0 {axial / 2}")
    node.addObject("FixedProjectiveConstraint", name="grippers", indices=list(held))
    node.addObject("LinearSolverConstraintCorrection", linearSolver="@solver")  # for the contacts of step 9
    add_rod_visual(node, rod, scene.rod)


def createScene(root):
    scene = start(root)
    add_floor(scene)
    add_table(scene)
    add_joints(scene)
    add_meshes(scene)
    add_rod(scene, held=[0])
    return root
