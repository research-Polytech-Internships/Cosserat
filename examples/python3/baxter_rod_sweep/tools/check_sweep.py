"""Whole animation: which objects leave the table, when, and where the others end.

    BAXTER_VISUALS=0 sofa_batch 4751 tools/check_sweep.py
    BAXTER_SCENE=baxter_rod_sweep_v2 BAXTER_VISUALS=0 sofa_batch 4751 tools/check_sweep.py

Expected from the GIF: sphere, block, cuboid and can fall over the far edge in this order, the cone stays on the table.
"""
import importlib
import json
import os
import sys

import numpy as np
import Sofa
from scipy.spatial.transform import Rotation

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from baxter_model import load  # noqa: E402
from rod import element_strains  # noqa: E402

scene = importlib.import_module(os.environ.get("BAXTER_SCENE", "baxter_rod_sweep"))

DURATION, EDGE, TABLE = 9.4, 0.85, 0.75
# Instants [s] read on the GIF at which the centre of the object drops below the table top. Image n of the GIF shows
# the instant n / 12 + 0.06 s (the offset that best superimposes the rod in all the fast phases).
EXPECTED = {"sphere": 5.2, "block": 5.65, "cuboid": 5.75, "can": 5.85, "cone": None}
TIME_TOLERANCE = 0.3


class SweepCheck(Sofa.Core.Controller):
    def __init__(self, root, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        # The physics of the real-time scene is in a child node.
        self.root, self.length = root, load("world.json")["rod"]["length"]
        self.history, self.moved, self.fallen = [], {}, {}
        self.stretch, self.speed, self.iterations, self.constraints, self.done = 0.0, 0.0, 0, 0, False

    def onAnimateBeginEvent(self, _event):
        t = self.root.time.value
        if self.done:
            return
        physics = self.root.getChild("physics") or self.root
        poses = {n: physics.movables[n].body.position.array()[0].copy() for n in EXPECTED}
        nodes = physics.rod.nodes
        strain = element_strains(nodes.position.array(), self.length)
        self.stretch = max(self.stretch, np.abs(strain[:, 3] - 1).max())
        self.speed = max(self.speed, np.linalg.norm(nodes.velocity.array()[:, :3], axis=1).max())
        self.iterations = max(self.iterations, physics.constraints.currentIterations.value)
        self.constraints = max(self.constraints, physics.constraints.currentNumConstraints.value)
        for name, pose in poses.items():
            start = self.history[0][1][name] if self.history else pose
            if name not in self.moved and np.linalg.norm(pose[:2] - start[:2]) > 0.002:
                self.moved[name] = t
            if name not in self.fallen and pose[2] < TABLE:
                self.fallen[name] = (t, pose[:2])
        if len(self.history) <= t * 60.0 + 1e-6:
            self.history.append((t, poses, nodes.position.array()[:, :3].copy()))
        if t > DURATION - 1e-6:
            self.done = True
            self.report(poses)

    def report(self, poses):
        valid = self.stretch < 0.06 and np.isfinite(self.speed) and self.speed < 5.0
        for name, expected in EXPECTED.items():
            pose, start = poses[name], self.history[0][1][name]
            up = Rotation.from_quat(pose[3:]).apply([0, 0, 1])[2]
            moved = f"touched at {self.moved[name]:.2f} s" if name in self.moved else "not touched"
            if name in self.fallen:
                t, (x, _) = self.fallen[name]
                good = expected is not None and abs(t - expected) < TIME_TOLERANCE and x > EDGE
                print(f"{name:7s} {moved}, falls at {t:.2f} s (GIF {expected}) at x = {x:.3f} m {'ok' if good else 'WRONG'}")
            else:
                good = expected is None and (name != "cone" or up > 0.99)
                print(f"{name:7s} {moved}, ends at {pose[:3].round(3)}, moved by "
                      f"{np.linalg.norm(pose[:2] - start[:2]) * 100:.1f} cm, axis up {up:.3f} {'ok' if good else 'WRONG'}")
            valid &= good
        order = sorted(self.fallen, key=lambda name: self.fallen[name][0])
        valid &= order == [name for name in EXPECTED if name in order]
        print("order of the falls:", ", ".join(order))
        print(f"rod: largest stretch {self.stretch:.4f}, largest speed {self.speed:.2f} m/s; solver: at most "
              f"{self.iterations} iterations, {self.constraints} constraints")
        if "BAXTER_HISTORY" in os.environ:
            with open(os.environ["BAXTER_HISTORY"], "w") as f:
                json.dump([{"t": t, "rod": rod.tolist(), "objects": {n: p.tolist() for n, p in objects.items()}}
                           for t, objects, rod in self.history], f)
        print("CHECK sweep:", "PASS" if valid else "FAIL", flush=True)


def createScene(root):
    root.addObject(SweepCheck(root, name="check"))
    scene.createScene(root)
    return root
