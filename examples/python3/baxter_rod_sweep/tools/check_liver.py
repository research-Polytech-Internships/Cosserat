"""Suspension of the liver: is the mark hidden before, visible during the hold, and hidden again after?

    BAXTER_VISUALS=0 sofa_batch 500 tools/check_liver.py

The mark is seen from the camera of the scene. The model of the organ and of the rod is checked by check_soft.py.
"""
import os
import sys
from xml.etree import ElementTree

import numpy as np
import Sofa.Core

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]
import baxter_liver_retraction as scene  # noqa: E402
import check_soft  # noqa: E402

BAND_RADIUS = 0.01


def visible(eye, point, vertices, triangles, band):
    """True if neither a triangle nor the band lies between the eye and the point."""
    a, b, c = (vertices[triangles[:, k]] for k in range(3))
    ray, e1, e2, s = point - eye, b - a, c - a, eye - a
    h, k = np.cross(ray, e2), np.cross(s, e1)
    det = np.einsum("ij,ij->i", e1, h)
    det = np.where(np.abs(det) < 1e-14, 1e-14, det)
    u, v, t = np.einsum("ij,ij->i", s, h) / det, k @ ray / det, np.einsum("ij,ij->i", e2, k) / det
    if np.any((u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0) & (t < 1)):
        return False
    direction = ray / np.linalg.norm(ray)
    along = (band - eye) @ direction
    distance = np.linalg.norm(band - eye - np.outer(along, direction), axis=1)
    return not np.any((distance < BAND_RADIUS) & (along < np.linalg.norm(ray)))


class MarkCheck(Sofa.Core.Controller):
    def __init__(self, root, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.root, self.result = root, {}
        view = ElementTree.parse(scene.__file__ + ".view").getroot()
        self.eye = np.array([float(v) for v in view.find("position").get("value").split()])

    def onAnimateEndEvent(self, _event):
        t, physics = self.root.time.value, self.root.physics
        for name, instant in (("before", scene.BEFORE), ("held", scene.HELD), ("after", scene.AFTER)):
            if name in self.result or t < instant:
                continue
            vertices = physics.organ.collision.points.position.array()
            triangles = np.array(physics.organ.collision.getObject("MeshTopology").triangles.value)
            nodes = physics.rod.nodes.position.array()[:, :3]
            band = np.vstack([nodes[:-1] + f * np.diff(nodes, axis=0) for f in (0.0, 0.25, 0.5, 0.75)])
            disc = [np.array([scene.MARK[0] + r * scene.MARK_RADIUS * np.cos(a),
                              scene.MARK[1] + r * scene.MARK_RADIUS * np.sin(a), 0.7507])
                    for r in (0.3, 0.6, 1.0) for a in np.linspace(0.0, 2.0 * np.pi, 16, endpoint=False)]
            self.result[name] = np.mean([visible(self.eye, m, vertices, triangles, band) for m in disc])
            low = vertices[vertices[:, 0] < np.median(vertices[:, 0]), 2].min()
            print(f"{name:6s} (t = {t:4.1f} s): {100 * self.result[name]:3.0f} % of the mark visible, "
                  f"lowest point of the lobe {1000 * (low - 0.75):.0f} mm above the table", flush=True)
            if name == "after":
                good = [self.result[n] for n in ("before", "held", "after")] == [0.0, 1.0, 0.0]
                print("CHECK liver:", "PASS" if good else "FAIL", flush=True)


def createScene(root):
    check_soft.scene, check_soft.DURATION = scene, scene.AFTER
    check_soft.createScene(root)
    root.addObject(MarkCheck(root, name="mark"))
    return root
