"""Follows the whole trajectory without contact: ends of the rod on the grippers, strains, no divergence.

    BAXTER_VISUALS=0 sofa_batch 4751 tools/check_rod_motion.py
"""
import os
import sys

import numpy as np
import Sofa
from scipy.spatial.transform import Rotation

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import baxter_rod_sweep as scene  # noqa: E402
from baxter_model import BaxterTree, load  # noqa: E402
from rod import element_strains  # noqa: E402

DURATION = 9.5


class RodMotionCheck(Sofa.Core.Controller):
    def __init__(self, root, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        tree = BaxterTree()
        self.ends = [(0, tree.index["right_soft_object"]), (-1, tree.index["rod_tip_target"])]
        self.root, self.length = root, load("world.json")["rod"]["length"]
        self.step, self.gap, self.angle, self.stretch, self.shear, self.speed = 0, 0.0, 0.0, 0.0, 0.0, 0.0

    def onAnimateBeginEvent(self, _event):
        t = self.root.time.value
        if t < DURATION + 1e-9:
            nodes, segments = self.root.rod.nodes, self.root.robot.segments.poses.position.array()
            x = nodes.position.array()
            strain = element_strains(x, self.length)
            for node, segment in self.ends:
                self.gap = max(self.gap, np.linalg.norm(x[node, :3] - segments[segment, :3]))
                turn = Rotation.from_quat(x[node, 3:]).inv() * Rotation.from_quat(segments[segment, 3:])
                self.angle = max(self.angle, turn.magnitude())
            speed = np.linalg.norm(nodes.velocity.array()[:, :3], axis=1).max()
            self.speed = max(self.speed, speed)
            self.stretch = max(self.stretch, np.abs(strain[:, 3] - 1.0).max())
            self.shear = max(self.shear, np.abs(strain[:, 4:]).max())
            if self.step % 250 == 0:
                middle, low = x[len(x) // 2, :3], x[:, 2].argmin()
                print(f"t = {t:.2f} s: hands {np.linalg.norm(x[0, :3] - x[-1, :3]):.3f} m apart, middle {middle.round(3)}, "
                      f"lowest {x[low, 2]:.3f} m, largest speed {speed:.2f} m/s")
        if abs(t - DURATION) < 1e-6:
            print(f"ends of the rod on the grippers: {self.gap:.1e} m, {self.angle:.1e} rad; largest stretch "
                  f"{self.stretch:.4f}, shear {self.shear:.4f}; largest speed {self.speed:.2f} m/s")
            # The hands are up to 1.241 m apart for a rod of 1.2 m: the trajectory imposes a stretch of 3.4 %.
            damping = self.root.rod.scheme.rayleighStiffness.value
            print(f"stiffness-proportional damping: {damping} s (source: eta / G = 0.03 s)")
            valid = abs(damping - 0.03) < 1e-9 and self.gap < 1e-4 and self.angle < 1e-3 and self.stretch < 0.05 and self.speed < 10.0
            print("CHECK rod motion:", "PASS" if valid else "FAIL", flush=True)
        self.step += 1


def createScene(root):
    root.addObject(RodMotionCheck(root, name="check"))
    scene.createScene(root)
    return root
