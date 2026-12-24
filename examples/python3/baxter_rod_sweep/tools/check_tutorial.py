"""Runs one step of the tutorial and checks what it is meant to show.

    for k in 01 02 ... 12: TUTORIAL_STEP=$k BAXTER_PACED=0 sofa_batch 1400 tools/check_tutorial.py
"""
import glob
import importlib
import os
import sys

import numpy as np
import Sofa.Core

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(HERE, "tutorial"), HERE]
STEP = os.environ["TUTORIAL_STEP"]
MODULE = os.path.basename(glob.glob(os.path.join(HERE, "tutorial", f"step_{STEP}_*.py"))[0])[:-3]
scene = importlib.import_module(MODULE)
DURATION = {"05": 3.0, "06": 0.45, "07": 6.8, "08": 1.5}.get(STEP, 6.8 if STEP >= "09" else 0.1)


class Check(Sofa.Core.Controller):
    def __init__(self, root, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.root, self.physics, self.done = root, root.getChild("physics") or root, False
        self.start = self.state()

    def state(self):
        p, found = self.physics, {}
        if p.getChild("rod"):
            found["rod"] = p.rod.nodes.position.array().copy()
        if p.getChild("movables"):
            found.update({n.name.value: n.body.position.array()[0].copy() for n in p.movables.children})
        return found

    def onAnimateEndEvent(self, _event):
        if self.done or self.root.time.value < DURATION:
            return
        self.done, now, good, notes = True, self.state(), True, []
        if "rod" in now:
            rod = now["rod"][:, :3]
            length = np.linalg.norm(np.diff(rod, axis=0), axis=1).sum()
            good &= bool(np.isfinite(rod).all()) and abs(length - 1.2) < 0.05
            notes.append(f"rod length {length:.3f} m, tip at {rod[-1].round(2)}")
            if STEP == "05":
                good &= rod[-1, 2] < self.start["rod"][-1, 2] - 0.5
            elif STEP != "06":
                frames = self.physics.robot.segments.poses.position.array()
                good &= np.linalg.norm(rod[-1] - frames[-1, :3]) < 1e-3
        if "cone" in now:
            on_table = sorted(n for n in now if n != "rod" and now[n][2] > 0.75)
            expected = ["cone"] if STEP >= "09" else ["block", "can", "cone", "cuboid", "sphere"]
            good &= on_table == expected
            notes.append(f"on the table: {', '.join(on_table)}")
        print(f"CHECK {MODULE}: {'PASS' if good else 'FAIL'} ({'; '.join(notes)})", flush=True)


def createScene(root):
    scene.createScene(root)
    root.addObject(Check(root, name="check"))
    return root
