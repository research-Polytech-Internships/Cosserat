"""Static equilibrium of the rod between the grippers at the start pose, for several discretisations.

    sofa_batch 1501 tools/compute_rod_start.py

The rods start from a geometric guess and relax with a strong damping. The guess is known up to full turns of
twist, which lead to distinct stable equilibria: the one of lowest energy is kept, and its poses are written to
assets/generated/rod_start.json. They are compared with the start state published with the source
model (assets/urdf/start_state.txt), which is only used for this comparison.
"""
import json
import os
import sys

import numpy as np
import Sofa

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
from scipy.linalg import expm  # noqa: E402
from baxter_model import GENERATED, BaxterTree, JointTrajectory, load  # noqa: E402
from rod import SHEAR_PENALTY, add_rod_model, initial_guess, section_stiffness  # noqa: E402

PRODUCTION = 60
STEPS, DT = 1500, 0.01


def reference_shape(base):
    """Centre line of the published start state: integrates g' = g hat(xi) from its 201 strain samples."""
    samples = []
    with open(os.path.join(HERE, "assets", "urdf", "start_state.txt")) as f:
        for line in f:
            if line.startswith("rod"):
                break
        samples = np.array([[float(v) for v in line.split()] for line in f])
    length, g, points = load("world.json")["rod"]["length"], base.copy(), [base[:3, 3]]
    for a, b in zip(samples[:-1], samples[1:]):
        (kx, ky, kz, *nu), h = 0.5 * (a + b)[1:], (b[0] - a[0]) * length
        hat = np.array([[0, -kz, ky, nu[0]], [kz, 0, -kx, nu[1]], [-ky, kx, 0, nu[2]], [0, 0, 0, 0]])
        g = g @ expm(h * hat)
        points.append(g[:3, 3])
    return np.linspace(0.0, 1.0, len(points)), np.array(points), g


class Report(Sofa.Core.Controller):
    def __init__(self, rods, base, tip, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.rods, self.base, self.tip, self.step = rods, base, tip, 0

    @staticmethod
    def energy(x, strain, stiffness):
        """Elastic energy, with strains [kappa ; nu], plus the potential energy of the lumped weight."""
        rod, k = load("world.json")["rod"], stiffness
        h = rod["length"] / len(strain)
        weights = np.full(len(x), rod["density"] * np.pi * rod["radius"] ** 2 * h * 9.81)
        weights[[0, -1]] *= 0.5
        diagonal = [k["GI"], k["EIy"], k["EIz"], k["EA"], k["GA"], k["GA"]]
        return 0.5 * h * np.sum((strain - [0, 0, 0, 1, 0, 0]) ** 2 * diagonal) + weights @ x[:, 2]

    def onAnimateEndEvent(self, _event):
        self.step += 1
        if self.step != STEPS:
            return
        abscissa, reference, end = reference_shape(self.base)
        print(f"reference: tip closure error {np.linalg.norm(end[:3, 3] - self.tip[:3, 3]) * 1000:.3f} mm, "
              f"lowest point z = {reference[:, 2].min():.4f} m")
        best = {}
        for name, (nodes, elasticity, stiffness) in self.rods.items():
            x = nodes.position.array()[:, :3]
            s = np.linspace(0.0, 1.0, len(x))
            shape = np.column_stack([np.interp(abscissa, s, x[:, k]) for k in range(3)])
            gap = np.linalg.norm(shape - reference, axis=1).max()
            speed = np.abs(nodes.velocity.array()).max()
            energy = self.energy(x, elasticity.strain.array(), stiffness)
            print(f"{name:20s} energy {energy:.5f} J, speed {speed:.0e}, lowest point z = {x[:, 2].min():.4f} m, "
                  f"distance to the reference {gap * 1000:6.2f} mm")
            family = (len(x) - 1, "shear" in name)
            if family not in best or energy < best[family][0]:
                best[family] = (energy, name, gap, speed, nodes)
        for (elements, _), (_, name, gap, _, _) in best.items():
            print(f"lowest energy: {name}, distance to the reference {gap * 1000:.2f} mm")
        _, _, gap, speed, nodes = best[(PRODUCTION, False)]
        with open(os.path.join(GENERATED, "rod_start.json"), "w") as f:
            json.dump({"poses": nodes.position.array().tolist()}, f)
        print("CHECK rod start:", "PASS" if gap < 0.01 and speed < 1e-4 else "FAIL", flush=True)


def createScene(root):
    root.gravity, root.dt = [0.0, 0.0, -9.81], DT
    root.addObject("RequiredPlugin", pluginName=[
        "Cosserat", "Sofa.Component.AnimationLoop", "Sofa.Component.Constraint.Projective",
        "Sofa.Component.LinearSolver.Direct", "Sofa.Component.Mass", "Sofa.Component.IntegrationScheme.Backward",
        "Sofa.Component.StateContainer"])
    root.addObject("DefaultAnimationLoop")
    rod, tree = load("world.json")["rod"], BaxterTree()
    frames = tree.forward(JointTrajectory(tree.joints)(0.0))
    base, tip = frames[tree.index["right_soft_object"]], frames[tree.index["rod_tip_target"]]
    rods = {}  # turns of twist added to the guess: m = -1, z = 0, p = +1
    for name, elements, turns, penalty in [(f"rod_{n}_turn_{'mzp'[k + 1]}", n, k, SHEAR_PENALTY)
                                           for n in (30, PRODUCTION, 120) for k in (-1, 0, 1)] + \
                                          [(f"rod_{PRODUCTION}_turn_{'mzp'[k + 1]}_shear", PRODUCTION, k, 1.0)
                                           for k in (-1, 0, 1)]:
        stiffness = section_stiffness(rod, penalty)
        with root.addChild(name) as node:
            node.addObject("EulerImplicitIntegrationScheme", rayleighMass=3.0, rayleighStiffness=0.01)
            node.addObject("BTDLinearSolver", template="BTDMatrix6d")
            guess = initial_guess(base, tip, rod["length"], elements, turns)
            rods[name] = (add_rod_model(node, rod, guess, stiffness), node.elasticity, stiffness)
    root.addObject(Report(rods, base, tip, name="report"))
    return root
