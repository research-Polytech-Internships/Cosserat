"""Kinematics of the Baxter tree and joint trajectory of the sweep (numpy/scipy only, no SOFA).

The tree follows the conventions of KinematicChainMapping: the axis, the pivot and the rest pose of a
segment are given in the frame of its parent, and T = Trans(p) R(axis, q) Trans(-p) T_rest.
"""
import json
import os

import numpy as np
from scipy.spatial.transform import Rotation

GENERATED = os.path.join(os.path.dirname(os.path.abspath(__file__)), "assets", "generated")

# Joint angles at the start [rad] (baxter_deformable of SoRoSim++, BSD-3).
START_ANGLES = {
    "head_pan": 0.0,
    "right_s0": 0.1645, "right_s1": -1.0606, "right_e0": 0.5154, "right_e1": 1.9954,
    "right_w0": -0.0494, "right_w1": -0.7790, "right_w2": -0.1136,
    "left_s0": -0.5109, "left_s1": -1.1314, "left_e0": -0.0424, "left_e1": 2.0173,
    "left_w0": 0.2738, "left_w1": -0.8437, "left_w2": -0.1746,
}

# Trajectory "sweep_far": (duration [s], offsets from START_ANGLES [rad], passes without stopping).
# A name without side applies to both arms; a full name overrides it.
START_TIME = 0.5
SWEEP_FAR = [
    (1.5, {"s1": -0.3, "e1": 0.55, "left_s0": 0.4, "right_s0": -0.4}, False),  # high, back over the objects
    (1.0, {"s1": 0.65, "e1": 0.55, "left_s1": 0.5, "left_s0": 1.0, "right_s0": -1.0}, False),  # near edge, spread
    (0.8, {"s1": 0.84, "e1": -0.04, "left_s1": 0.72, "left_s0": 0.45, "right_s0": -0.4}, True),
    (0.8, {"s1": 1.025, "e1": -0.625, "left_s1": 0.95, "left_s0": 0.2, "right_s0": -0.1}, True),
    (0.8, {"s1": 1.21, "e1": -1.21, "left_s1": 1.17, "left_s0": 0.05, "right_s0": 0.1}, True),
    (0.8, {"s1": 1.4, "e1": -1.8, "right_s0": 0.2, "left_s0": 0.1}, False),  # far edge
    (0.5, {"s1": 1.4, "e1": -1.8, "right_s0": 0.2, "left_s0": 0.1}, False),  # hold
    (1.0, {"s1": 1.1, "e1": -1.8, "right_s0": 0.2, "left_s0": 0.1}, False),  # lift
    (1.5, {}, False),  # back to the start
]


def load(name):
    with open(os.path.join(GENERATED, name)) as f:
        return json.load(f)


def matrix(pose):
    T = np.eye(4)
    T[:3, :3] = Rotation.from_quat(pose[3:]).as_matrix()
    T[:3, 3] = pose[:3]
    return T


class BaxterTree:
    def __init__(self, description=None):
        description = description or load("robot.json")
        self.segments = description["segments"]
        self.visuals = description["visuals"]
        self.joints = [s["joint"] for s in self.segments if s["type"] == "revolute"]
        self.index = {s["name"]: i for i, s in enumerate(self.segments)}
        # Pose of a segment in its parent: A + sin(q) B + cos(q) C, by the formula of Rodrigues.
        self._terms = np.zeros((3, len(self.segments), 4, 4))
        self._angle = np.full(len(self.segments), -1)  # index in q
        for i, segment in enumerate(self.segments):
            rest = matrix(segment["restPose"])
            if segment["type"] != "revolute":
                self._terms[0, i] = rest
                continue
            self._angle[i] = np.sum(self._angle >= 0)
            axis, pivot = np.array(segment["axis"]), np.array(segment["pivot"])
            along = np.outer(axis, axis)
            for term, R in zip(self._terms, (along, np.cross(axis, np.eye(3)).T, np.eye(3) - along)):
                T = np.zeros((4, 4))
                T[:3, :3], T[:3, 3] = R, -R @ pivot
                term[i] = T @ rest
            self._terms[0, i, :3, 3] += pivot
            self._terms[0, i, 3, 3] = 1.0

    def forward(self, q):
        """World pose (4x4) of every segment for the joint angles q, in the order of self.joints."""
        q = np.append(q, 0.0)[self._angle, None, None]  # 0 for the fixed segments
        poses = self._terms[0] + np.sin(q) * self._terms[1] + np.cos(q) * self._terms[2]
        for i, segment in enumerate(self.segments):
            if segment["parent"] >= 0:
                poses[i] = poses[segment["parent"]] @ poses[i]
        return poses


class JointTrajectory:
    """Quintic Hermite segments with zero acceleration at the waypoints.

    The velocity is zero at a waypoint, except at those passed without stopping, where it is the mean
    slope (q[k+1] - q[k-1]) / (t[k+1] - t[k-1]).
    """

    def __init__(self, joints, legs=SWEEP_FAR, start_time=START_TIME):
        start = np.array([START_ANGLES[j] for j in joints])
        times, points, through = [start_time], [start], [False]
        for duration, offsets, passes in legs:
            delta = [offsets.get(j, offsets.get(j.split("_", 1)[1], 0.0) if j != "head_pan" else 0.0)
                     for j in joints]
            times.append(times[-1] + duration)
            points.append(start + np.array(delta))
            through.append(passes)
        self.times, self.points = np.array(times), np.array(points)
        self.slopes = np.zeros_like(self.points)
        for k, passes in enumerate(through):
            if passes:
                self.slopes[k] = (points[k + 1] - points[k - 1]) / (times[k + 1] - times[k - 1])

    @property
    def end_time(self):
        return float(self.times[-1])

    def __call__(self, t):
        if t <= self.times[0]:
            return self.points[0].copy()
        if t >= self.times[-1]:
            return self.points[-1].copy()
        k = int(np.searchsorted(self.times, t, side="right")) - 1
        h = self.times[k + 1] - self.times[k]
        s = (t - self.times[k]) / h
        blend = s ** 3 * (10 - 15 * s + 6 * s ** 2)
        leave = s - 6 * s ** 3 + 8 * s ** 4 - 3 * s ** 5
        arrive = -4 * s ** 3 + 7 * s ** 4 - 3 * s ** 5
        return (self.points[k] + blend * (self.points[k + 1] - self.points[k])
                + h * (leave * self.slopes[k] + arrive * self.slopes[k + 1]))
