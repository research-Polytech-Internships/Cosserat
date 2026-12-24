"""Scenes with deformable solids: deformation, inverted elements, stretch of the rod, and duration.

    BAXTER_SCENE=baxter_soft_objects BAXTER_VISUALS=0 sofa_batch 378 tools/check_soft.py
"""
import importlib
import os
import sys
import time

import numpy as np
import Sofa.Core

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from baxter_model import load  # noqa: E402
from rod import element_strains  # noqa: E402
from soft_bodies import volumes  # noqa: E402

scene = importlib.import_module(os.environ.get("BAXTER_SCENE", "baxter_soft_objects"))
DURATION = float(os.environ.get("DURATION", "9.3"))


class SoftCheck(Sofa.Core.Controller):
    def __init__(self, root, bodies, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.root, self.done, self.clock, self.wall = root, False, [], time.perf_counter()
        self.length, self.stretch, self.constraints = load("world.json")["rod"]["length"], 0.0, 0
        self.bodies = {}
        for node in bodies:
            x, tetrahedra = node.body.position.array().copy(), np.array(node.mesh.tetrahedra.value)
            edges = np.unique(np.sort(np.vstack([tetrahedra[:, p] for p in ([0, 1], [0, 2], [0, 3], [1, 2], [1, 3],
                                                                         [2, 3])]), axis=1), axis=0)
            self.bodies[node.name.value] = {"body": node.body, "start": x, "tetrahedra": tetrahedra, "edges": edges,
                                            "volume": volumes(x, tetrahedra), "strain": 0.0, "smallest": 1.0,
                                            "length": np.linalg.norm(x[edges[:, 0]] - x[edges[:, 1]], axis=1)}

    def onAnimateEndEvent(self, _event):
        if self.done:
            return
        t, physics = self.root.time.value, self.root.physics
        self.clock.append((t, time.perf_counter()))
        self.stretch = max(self.stretch, np.abs(element_strains(physics.rod.nodes.position.array(), self.length)[:, 3]
                                                - 1.0).max())
        self.constraints = max(self.constraints, physics.constraints.currentNumConstraints.value)
        for b in self.bodies.values():
            x = b["body"].position.array()
            edge = np.linalg.norm(x[b["edges"][:, 0]] - x[b["edges"][:, 1]], axis=1) / b["length"] - 1.0
            b["strain"] = max(b["strain"], np.abs(edge).max())
            b["smallest"] = min(b["smallest"], (volumes(x, b["tetrahedra"]) / b["volume"]).min())
        if t > DURATION:
            self.done = True
            self.report()

    def report(self):
        valid = np.isfinite(self.stretch) and self.stretch < 0.1
        for name, b in self.bodies.items():
            x = b["body"].position.array()
            good = bool(np.isfinite(x).all()) and b["smallest"] > 0.0 and x[:, 2].min() > -0.01
            valid &= good
            print(f"{name:8s} {len(x):4d} nodes, largest strain {100 * b['strain']:.0f} %, smallest volume ratio "
                  f"{b['smallest']:.2f}, centre {x.mean(axis=0).round(3)} (moved "
                  f"{100 * np.linalg.norm(x.mean(axis=0) - b['start'].mean(axis=0)):.1f} cm) {'ok' if good else 'WRONG'}")
        t, wall = np.array(self.clock).T
        speed = [(wall[j] - wall[i]) / (t[j] - t[i]) for i, j in
                 ((np.searchsorted(t, a), min(np.searchsorted(t, a + 1.0), len(t) - 1)) for a in np.arange(0, t[-1] - 0.5))]
        print(f"rod: largest stretch {self.stretch:.3f}; at most {self.constraints} constraints")
        print("computation / simulated time, for each second:", " ".join(f"{s:.2f}" for s in speed))
        print("CHECK soft:", "PASS" if valid else "FAIL", flush=True)


def createScene(root):
    scene.createScene(root)
    physics = root.physics
    bodies = [n for n in (physics.movables.children if physics.getChild("movables") else [physics.organ])]
    root.addObject(SoftCheck(root, bodies, name="check"))
    return root
