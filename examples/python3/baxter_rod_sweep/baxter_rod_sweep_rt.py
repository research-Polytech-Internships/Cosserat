"""Baxter sweeping a soft rod across a table, faster than real time.

Same scene as baxter_rod_sweep.py. What changes, by decreasing gain (figures in PROGRESS.md):
  - the GUI draws one image per step of the root: the physics is in a child node, which advances by SUBSTEPS steps
    for each of them, and the meshes of the robot are updated once per image;
  - meshes of the robot with a tenth of the triangles;
  - light collision meshes for the round objects: fewer contacts, and the cost of the constraint solver grows as
    their square;
  - steps of 5 ms, tolerance of 1e-6, collision detection and free motion in parallel.

    runSofa -l SofaPython3,SofaImGui -g imgui baxter_rod_sweep_rt.py

The scene waits for the clock when it is ahead of it, except without the meshes of the robot (BAXTER_VISUALS=0), when
images are recorded (BAXTER_RECORD) or with BAXTER_PACED=0.

tools/lighten_meshes.py writes the light meshes.
"""
import os
import sys
import time

import Sofa.Core
import Sofa.Simulation
import SofaRuntime

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import baxter_rod_sweep as reference  # noqa: E402
from baxter_model import load  # noqa: E402
from table import LIGHT, add_objects, add_static_world  # noqa: E402

TIME_STEP, SUBSTEPS = 0.005, 5  # 40 images per second of simulation
PACED = reference.WITH_VISUALS and "BAXTER_RECORD" not in os.environ and os.environ.get("BAXTER_PACED", "1") != "0"
TOLERANCE = 1e-6  # the objects at rest creep by about 0.2 mm/s
ALARM_DISTANCE = 0.022  # a falling object reaches 4 m/s, i.e. 20 mm per step


class Substeps(Sofa.Core.Controller):
    """Advances the physics by several steps per step of the root.

    The physics is hidden from the animation loop of the root, which would integrate it a second time, and shown
    again before the visual models are updated and drawn.
    """

    def __init__(self, physics, count, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.physics, self.count = physics, count

    def onAnimateBeginEvent(self, event):
        for _ in range(self.count):
            Sofa.Simulation.animate(self.physics, event["dt"] / self.count)
        self.physics.activated = False

    def onAnimateEndEvent(self, _event):
        self.physics.activated = True


class Clock(Sofa.Core.Controller):
    """Waits at the end of a step when the simulation is ahead of real time. A long delay (a pause) is forgotten."""

    def __init__(self, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.next = 0.0

    def onAnimateEndEvent(self, event):
        now = time.perf_counter()
        self.next = max(self.next + event["dt"], now - 0.2)
        if self.next > now:
            time.sleep(min(self.next - now, event["dt"]))


def add_constraint_solver(node, tolerance):
    """The solver of the plugin ContactSolvers, which skips the zeros of the compliance matrix, or that of SOFA without
    this plugin. Both give the same forces."""
    has_plugin = bool(SofaRuntime.findPlugin("ContactSolvers"))
    if has_plugin:
        node.addObject("RequiredPlugin", pluginName=["ContactSolvers"])
    node.addObject("SparseGaussSeidelConstraintSolver" if has_plugin else "BlockGaussSeidelConstraintSolver",
                   name="constraints", maxIterations=1000, tolerance=tolerance)


def add_physics_node(root, time_step=TIME_STEP, substeps=SUBSTEPS, tolerance=TOLERANCE):
    """Root loop, and child node with the loop and the solver of the constraints."""
    root.gravity = [0.0, 0.0, -9.81]
    root.dt = time_step * substeps
    root.addObject("RequiredPlugin", pluginName=reference.PLUGINS)
    root.addObject("VisualStyle", displayFlags="showVisualModels hideBehaviorModels hideCollisionModels")
    root.addObject("DefaultAnimationLoop", computeBoundingBox=False)
    physics = root.addChild("physics")
    root.addObject(Substeps(physics, substeps, name="substeps"))
    if PACED:
        root.addObject(Clock(name="clock"))
    physics.addObject("FreeMotionAnimationLoop", parallelCollisionDetectionAndFreeMotion=True,
                      parallelODESolving=True, computeBoundingBox=False)
    add_constraint_solver(physics, tolerance)
    return physics


def createScene(root):
    world = load("world.json")
    physics = add_physics_node(root)
    reference.add_contact(physics, world["friction"], ALARM_DISTANCE)
    tree, joints, poses = reference.add_robot(physics)
    rod_nodes, scheme = reference.add_rod(physics)
    physics.addObject(reference.JointMotion(tree, joints, rod_nodes, scheme.rayleighStiffness.value, name="motion"))
    add_static_world(physics, world)
    add_objects(physics, world, light=("can", "sphere", "cone"))
    reference.add_robot_visuals(root.addChild("display"), tree, poses, directory=LIGHT)
    reference.add_view(root)
    return root
