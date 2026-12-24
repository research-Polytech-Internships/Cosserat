"""The objects settle on the table and stay there, before the rod reaches them (first 2 s).

    BAXTER_VISUALS=0 sofa_batch 1001 tools/check_rest.py
"""
import os
import sys

import numpy as np
import Sofa
from scipy.spatial.transform import Rotation

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import baxter_rod_sweep as scene  # noqa: E402
from baxter_model import load  # noqa: E402

TABLE, SETTLED, END = 0.75, 0.3, 2.0


class RestCheck(Sofa.Core.Controller):
    def __init__(self, root, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.root, self.world, self.poses, self.lowest = root, load("world.json"), {}, {}

    def onAnimateBeginEvent(self, _event):
        t = self.root.time.value
        if t > END + 1e-9:
            return
        for item in self.world["objects"]:
            node = self.root.movables[item["name"]]
            points = node.collision.points.position.array()
            low = points[:, 2].min() - TABLE
            self.lowest[item["name"]] = min(self.lowest.get(item["name"], 1.0), low)
            self.poses.setdefault(item["name"], []).append((t, node.body.position.array()[0].copy()))
        if abs(t - END) < 1e-6:
            valid = True
            for item in self.world["objects"]:
                name, history = item["name"], self.poses[item["name"]]
                start = np.array(item["pose"])
                settled, end = next(p for s, p in history if s >= SETTLED - 1e-9), history[-1][1]
                drift = np.linalg.norm(end[:3] - settled[:3]) * 1000
                slide = np.linalg.norm(end[:2] - start[:2]) * 1000
                turn = np.degrees((Rotation.from_quat(end[3:]) * Rotation.from_quat(start[3:]).inv()).magnitude())
                valid &= drift < 1.0 and slide < 1.0 and turn < 0.5 and self.lowest[name] > -1e-3
                print(f"{name:7s} drift {drift:.4f} mm, horizontal displacement {slide:.4f} mm, rotation {turn:.4f} deg, "
                      f"lowest point {self.lowest[name] * 1000:+.3f} mm above the table")
            print("CHECK rest:", "PASS" if valid else "FAIL", flush=True)


def createScene(root):
    root.addObject(RestCheck(root, name="check"))
    scene.createScene(root)
    return root
