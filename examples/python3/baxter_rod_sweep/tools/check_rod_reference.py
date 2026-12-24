#!/usr/bin/env python3
"""Equilibrium of the rod by energy minimisation on a Legendre strain basis, without SOFA.

    .venv-assets/bin/python tools/check_rod_reference.py <order>

Order 6 is the basis of the source model: the result is compared with its published start state and with the
SOFA rod (assets/generated/rod_start.json). A higher order tells which of the two is closer to the limit.
"""
import math
import os
import sys

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
from baxter_model import BaxterTree, JointTrajectory, load  # noqa: E402

CELLS = 240
order = int(sys.argv[1])
rod, tree = load("world.json")["rod"], BaxterTree()
frames = tree.forward(JointTrajectory(tree.joints)(0.0))
base, tip = frames[tree.index["right_soft_object"]], frames[tree.index["rod_tip_target"]]
L, area = rod["length"], math.pi * rod["radius"] ** 2
I = math.pi * rod["radius"] ** 4 / 4
E, G = rod["youngModulus"], rod["youngModulus"] / (2 * (1 + rod["poissonRatio"]))
K, weight = np.array([2 * G * I, E * I, E * I, E * area]), rod["density"] * area * 9.81
h, X = L / CELLS, (np.arange(CELLS) + 0.5) / CELLS
basis = np.polynomial.legendre.legvander(2 * X - 1, order)  # cells x (order + 1)


def shape(q):
    """Batch of coefficients (B, 4 (order + 1)) -> strains (B, cells, 4), centre lines, end frames."""
    strain = np.einsum("cn,bmn->bcm", basis, q.reshape(len(q), 4, -1))
    k, stretch = strain[..., :3] * h, (1 + strain[..., 3]) * h
    angle = np.linalg.norm(k, axis=-1) + 1e-14
    a, b, c = np.sin(angle) / angle, (1 - np.cos(angle)) / angle ** 2, (angle - np.sin(angle)) / angle ** 3
    hat = np.zeros((*k.shape[:2], 3, 3))
    hat[..., 2, 1], hat[..., 0, 2], hat[..., 1, 0] = k[..., 0], k[..., 1], k[..., 2]
    hat -= hat.swapaxes(-1, -2)
    square = hat @ hat
    R_step = np.eye(3) + a[..., None, None] * hat + b[..., None, None] * square
    p_step = stretch[..., None] * (np.eye(3) + b[..., None, None] * hat + c[..., None, None] * square)[..., 0]
    R, p = np.repeat(base[None, :3, :3], len(q), 0), np.repeat(base[None, :3, 3], len(q), 0)
    line = [p]
    for i in range(CELLS):
        p = p + np.einsum("bij,bj->bi", R, p_step[:, i])
        R = R @ R_step[:, i]
        line.append(p)
    return strain, np.stack(line, 1), R


def functions(q):
    strain, line, R = shape(q)
    middle = 0.5 * (line[:, 1:, 2] + line[:, :-1, 2])
    energy = 0.5 * h * np.einsum("bcm,m->b", strain ** 2, K) + weight * h * middle.sum(1)
    turn = Rotation.from_matrix(tip[:3, :3].T @ R).as_rotvec()
    return energy, np.hstack([line[:, -1] - tip[:3, 3], 0.1 * turn])


def gradient(q, which, eps=1e-6):
    steps = eps * np.eye(len(q))
    return ((functions(q + steps)[which] - functions(q - steps)[which]) / (2 * eps)).T


samples, inside = [], False
for text in open(os.path.join(HERE, "assets", "urdf", "start_state.txt")):
    if inside:
        samples.append([float(v) for v in text.split()])
    inside = inside or text.startswith("rod")
samples = np.array(samples)
published = np.column_stack([np.interp(X, samples[:, 0], samples[:, k]) for k in (1, 2, 3, 4)]) - [0, 0, 0, 1]
q0 = np.linalg.lstsq(basis, published, rcond=None)[0].T.ravel()
scale = 100.0
result = minimize(lambda q: scale * functions(q[None])[0][0], q0, jac=lambda q: scale * gradient(q, 0),
                  constraints={"type": "eq", "fun": lambda q: 100 * functions(q[None])[1][0],
                               "jac": lambda q: 100 * gradient(q, 1)},
                  method="SLSQP", options={"maxiter": 400, "ftol": 1e-11})
line = shape(result.x[None])[1][0]
source = shape(np.linalg.lstsq(basis, published, rcond=None)[0].T.ravel()[None])[1][0]
sofa = np.array(load("rod_start.json")["poses"])[:, :3]
s = np.linspace(0, 1, CELLS + 1)
sofa = np.column_stack([np.interp(s, np.linspace(0, 1, len(sofa)), sofa[:, k]) for k in range(3)])
gap = lambda a, b: np.linalg.norm(a - b, axis=1).max() * 1000  # noqa: E731
closure = np.abs(functions(result.x[None])[1]).max() * 1000
print(f"order {order:2d}: converged {result.success} ({result.nit} it.), closure {closure:.1e} mm, "
      f"energy {result.fun / scale:.6f} J | distance to the published state {gap(line, source):6.2f} mm, "
      f"to the SOFA rod {gap(line, sofa):6.2f} mm")
