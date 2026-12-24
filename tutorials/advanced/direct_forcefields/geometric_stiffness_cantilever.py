# -*- coding: utf-8 -*-
"""Newton iterations of a heavily loaded cantilever, with and without the geometric stiffness.

A transverse force P that keeps its direction bends two identical cantilevers up to P L^2 / (E I) = 10. Both use
Frames2StrainCosseratMapping and BeamHookeLawForceField, and differ only by `geometricStiffness` of the mapping.
The load grows by equal increments; each one is applied when the residual of the previous one has vanished.
One time step is one Newton iteration of the static equilibrium.

    runSofa geometric_stiffness_cantilever.py
    runSofa -g batch -n 400 geometric_stiffness_cantilever.py        prints the iterations and the tips

The equilibrium does not depend on the tangent: both tips must be the same, close to the inextensible elastica
(K. Mattiasson, 1981).

Environment variables: ROD_SECTIONS (32), ROD_INCREMENTS (10), ROD_SOLVER ("btd" or "ldl").
"""

import math
import os
import sys

import Sofa

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import comparison_common as common  # noqa: E402

INCREMENTS = int(os.environ.get("ROD_INCREMENTS", "10"))
SOLVER = os.environ.get("ROD_SOLVER", "btd")
MAX_ITERATIONS = 200  # per increment, before giving up
TOLERANCE = 1e-9  # on the norm of the residual, relative to the load
BENDING_STIFFNESS = common.YOUNG_MODULUS * math.pi * common.RADIUS**4 / 4.0
LOAD = 10.0 * BENDING_STIFFNESS / common.LENGTH**2
ELASTICA = (1.0 - 0.55500, 0.81061)  # tip (x / L, deflection / L) for P L^2 / (E I) = 10


class LoadSteps(Sofa.Core.Controller):
    """Raises the load of one rod each time its equilibrium is reached."""

    def __init__(self, frames, scheme, force, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.frames, self.scheme, self.force = frames, scheme, force
        self.iterations = []  # of each increment
        self.finished = False
        self.next_increment()

    def next_increment(self):
        self.iterations.append(0)
        load = LOAD * len(self.iterations) / INCREMENTS
        self.force.forces.value = [[0.0, -load, 0.0, 0.0, 0.0, 0.0]]

    def onAnimateEndEvent(self, _event):
        if self.finished:
            return
        self.iterations[-1] += 1
        residual = math.sqrt(self.scheme.currentResidual.value) / LOAD
        converged = residual < TOLERANCE
        if converged and len(self.iterations) < INCREMENTS:
            self.next_increment()
        elif converged or not residual < 1e12 or self.iterations[-1] >= MAX_ITERATIONS:
            self.finished = True
            tip = self.frames.position.array()[-1]
            print(f"ROD {self.name.value}: {'converged' if converged else 'NOT CONVERGED'}, "
                  f"{sum(self.iterations)} iterations {self.iterations}, residual {residual:.1e}, "
                  f"tip x/L = {tip[0] / common.LENGTH:.6f} deflection/L = {-tip[1] / common.LENGTH:.6f} "
                  f"(elastica {ELASTICA[0]:.5f} {ELASTICA[1]:.5f})", flush=True)


def add_rod(root, name, index, geometric_stiffness, colour):
    rest = common.poses(index)
    sections = [common.LENGTH / common.NB_SECTIONS] * common.NB_SECTIONS
    straight = [[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]] * common.NB_SECTIONS  # [kappa ; nu]
    with root.addChild(name) as node:
        scheme = node.addObject("StaticEquilibriumIntegrationScheme", maxNbIterationsNewton=1,
                                maxNbIterationsLineSearch=0, alwaysAdvanceNewton=True, residualThreshold=0.0)
        if SOLVER == "btd":
            node.addObject("BTDLinearSolver", template="BTDMatrix6d")
        else:
            node.addObject("SparseLDLSolver", template="CompressedRowSparseMatrixd")
        frames = node.addObject("MechanicalObject", name="frames", template="Rigid3d", position=rest)
        node.addObject("FixedProjectiveConstraint", indices=[0])
        force = node.addObject("ConstantForceField", name="load", indices=[common.NB_SECTIONS],
                               forces=[[0.0] * 6], showArrowSize=0.3)
        with node.addChild("strain") as strain_node:
            strain = strain_node.addObject("MechanicalObject", name="state", template="Vec6d", position=straight,
                                           rest_position=straight)
            strain_node.addObject("BeamHookeLawForceField", length=sections, **common.MATERIAL)
            strain_node.addObject("Frames2StrainCosseratMapping", input=frames.getLinkPath(),
                                  output=strain.getLinkPath(), curv_abs_input=common.abscissae(),
                                  curv_abs_output=common.abscissae(), radius=common.RADIUS,
                                  geometricStiffness=geometric_stiffness)
        common.add_tube(node, frames, rest, colour)
        node.addObject(LoadSteps(frames, scheme, force, name=name))


def createScene(root):
    common.create_root(root, [], extra_plugins=["Sofa.Component.MechanicalLoad"])
    root.gravity = [0.0, 0.0, 0.0]
    add_rod(root, "without", 0, False, [0.95, 0.5, 0.1, 1.0])
    add_rod(root, "with", 1, True, [0.2, 0.4, 0.9, 1.0])
    return root
