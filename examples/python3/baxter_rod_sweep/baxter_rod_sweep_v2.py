"""Baxter sweeping a soft rod across a table, version 2: elasticity of the rod on its strains.

Same scene as baxter_rod_sweep.py, except for the rod: Frames2StrainCosseratMapping computes the strains of the
elements from the poses of the nodes, and BeamHookeLawForceField gives the stresses. Version 1 does both in one
force field (CosseratFramesForceField). The unknowns are the poses of the nodes in the two versions.

    runSofa -l SofaPython3,SofaImGui -g imgui baxter_rod_sweep_v2.py
"""
import functools
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import baxter_rod_sweep as version_1  # noqa: E402
from rod import add_rod_model, add_strain_elasticity  # noqa: E402


def createScene(root):
    version_1.add_rod_model = functools.partial(add_rod_model, add_elasticity=add_strain_elasticity)
    try:
        return version_1.createScene(root)
    finally:
        version_1.add_rod_model = add_rod_model  # both versions may be loaded by the same process
