"""Runs the whole joint trajectory and compares the segment poses with the URDF kinematics.

    sofa_batch 4751 tools/check_robot.py
"""
import os
import sys

import numpy as np
import Sofa

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import baxter_rod_sweep as scene  # noqa: E402
from baxter_model import BaxterTree, JointTrajectory, matrix  # noqa: E402

TOLERANCE = 1e-6


class RobotCheck(Sofa.Core.Controller):
    def __init__(self, root, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.root, self.tree = root, BaxterTree()
        self.trajectory = JointTrajectory(self.tree.joints)
        self.step, self.errors, self.last = 0, np.zeros(2), None

    def compare(self, t):
        poses = self.root.robot.segments.poses.position.array()
        for pose, T in zip(poses, self.tree.forward(self.trajectory(t))):
            M = matrix(pose)
            self.errors = np.maximum(self.errors, [np.abs(M[:3, 3] - T[:3, 3]).max(),
                                                   np.abs(M[:3, :3] - T[:3, :3]).max()])

    def onAnimateBeginEvent(self, _event):
        if self.last is None:  # not in the constructor: the scene sets dt after it
            self.last = int(round((self.trajectory.end_time + 0.3) / self.root.dt.value))
        # The state at the beginning of a step is the one at the end of the previous one.
        if self.step % 20 == 0 and self.step <= self.last:
            self.compare(self.root.time.value)
        if self.step == self.last:
            print(f"t = {self.root.time.value:.3f} s, {self.step} steps: largest error "
                  f"{self.errors[0]:.2e} m, rotation matrix {self.errors[1]:.2e}")
            print("CHECK robot:", "PASS" if self.errors.max() < TOLERANCE else "FAIL", flush=True)
        self.step += 1


def createScene(root):
    # Added before the scene, so that it reads the state before the joint controller changes it.
    root.addObject(RobotCheck(root, name="check"))
    scene.createScene(root)
    return root
