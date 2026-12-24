#!/usr/bin/env python3
"""Compares the generated kinematic tree with yourdfpy, an independent URDF reader."""
import os
import sys

import numpy as np
import yourdfpy

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from baxter_model import GENERATED, BaxterTree, JointTrajectory, START_ANGLES, load, matrix  # noqa: E402

URDF = os.path.join(os.path.dirname(GENERATED), "urdf", "baxter_deformable.urdf")
BASE_HEIGHT = 0.925  # pose of the robot in baxter_deformable.world

tree = BaxterTree()
urdf = yourdfpy.URDF.load(URDF, load_meshes=False, build_scene_graph=True)
trajectory = JointTrajectory(tree.joints)
rng = np.random.default_rng(0)
limits = np.array([s["limits"] for s in tree.segments if s["type"] == "revolute"])
configurations = [trajectory(t) for t in np.linspace(0, trajectory.end_time, 40)]
outside = [j for q in configurations for j, v, (lo, hi) in zip(tree.joints, q, limits) if not lo <= v <= hi]
configurations += [rng.uniform(*limits.T) for _ in range(40)]
base = np.eye(4)
base[2, 3] = BASE_HEIGHT
worst = 0.0
for q in configurations:
    urdf.update_cfg(dict(zip(tree.joints, q)))
    for segment, T in zip(tree.segments, tree.forward(q)):
        if segment["name"] != "rod_tip_target":
            worst = max(worst, np.abs(base @ urdf.get_transform(segment["name"]) - T).max())
start = tree.forward([START_ANGLES[j] for j in tree.joints])
a, b = start[tree.index["right_soft_object"]], start[tree.index["rod_tip_target"]]
print(f"{len(configurations)} configurations, {len(tree.segments) - 1} segments: largest difference {worst:.2e}")
print("joints outside their limits along the trajectory:", sorted(set(outside)) or "none")
print("start: rod base", a[:3, 3].round(4), "rod tip", b[:3, 3].round(4),
      "distance", round(float(np.linalg.norm(a[:3, 3] - b[:3, 3])), 4))
missing = [v["file"] for v in tree.visuals if not os.path.getsize(os.path.join(GENERATED, v["file"]))]
print("visual meshes:", len(tree.visuals), "missing or empty:", missing or "none")
sys.exit(worst > 1e-6 or bool(missing))
