"""TRIAL: baxter_rod_sweep_rt.py with the physics and the display in two threads.

The physics is a graph of its own, which the GUI does not see, advanced in the background while the GUI updates and
draws the display graph. Between two images, when the physics is stopped, the poses are copied from the former to the
latter: the display is one image late (25 ms).

    python3 threads/build.py        (once: compiles threads/background.cpp)
    runSofa -l SofaPython3,SofaImGui -g imgui baxter_rod_sweep_threads.py

Limits: the panels do not show the physics, and their reset button does not act on it.
"""
import os
import sys

import Sofa.Core
import Sofa.Simulation

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "threads")]

import background  # noqa: E402

import baxter_rod_sweep as reference  # noqa: E402
from baxter_model import load  # noqa: E402
from baxter_rod_sweep_rt import ALARM_DISTANCE, PACED, SUBSTEPS, TIME_STEP, TOLERANCE, Clock  # noqa: E402
from rod import add_rod_visual  # noqa: E402
from table import LIGHT, add_objects, add_static_world  # noqa: E402


class Exchange(Sofa.Core.Controller):
    """At the beginning of an image: waits for the physics, copies its state, and starts the steps of the next one."""

    def __init__(self, physics, pairs, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.physics, self.pairs = physics, pairs
        self.durations = []  # of the physics, per image [s]

    def onAnimateBeginEvent(self, event):
        self.durations.append(background.wait())
        for source, target in self.pairs:
            with target.position.writeable() as position:
                position[:] = source.position.array()
            with target.velocity.writeable() as velocity:
                velocity[:] = source.velocity.array()
        background.start(self.physics, event["dt"] / SUBSTEPS, SUBSTEPS)


def add_physics(world):
    physics = Sofa.Core.Node("physics")
    physics.gravity = [0.0, 0.0, -9.81]
    physics.dt = TIME_STEP
    physics.addObject("RequiredPlugin", pluginName=reference.PLUGINS)
    physics.addObject("FreeMotionAnimationLoop", parallelCollisionDetectionAndFreeMotion=True,
                      parallelODESolving=True, computeBoundingBox=False)
    physics.addObject("BlockGaussSeidelConstraintSolver", name="constraints", maxIterations=1000,
                      tolerance=TOLERANCE)
    reference.add_contact(physics, world["friction"], ALARM_DISTANCE)
    tree, joints, poses = reference.add_robot(physics)
    nodes, scheme = reference.add_rod(physics)
    physics.addObject(reference.JointMotion(tree, joints, nodes, scheme.rayleighStiffness.value, name="motion"))
    add_static_world(physics, world)
    bodies = add_objects(physics, world, light=("can", "sphere", "cone"))
    return physics, tree, poses, nodes, bodies


def add_copy(node, name, state):
    return node.addObject("MechanicalObject", name=name, template="Rigid3d", position=state.position.array().tolist())


def add_display(root, world, tree, poses, nodes, bodies):
    """Meshes, and copies of the states that move them. Returns the pairs (state, copy)."""
    display = root.addChild("display")
    robot = add_copy(display.addChild("robot"), "poses", poses)
    reference.add_robot_visuals(display.robot, tree, robot, directory=LIGHT)
    rod = add_copy(display.addChild("rod"), "nodes", nodes)
    add_rod_visual(display.rod, world["rod"], rod)
    add_static_world(display, world)
    copies = add_objects(display, world, light=("can", "sphere", "cone"))
    for node in display.movables.children:  # only their pose and their mesh are used
        for item in [o for o in node.objects if o.name.value != "body"]:
            node.removeObject(item)
        node.removeChild(node.collision)
    return [(poses, robot), (nodes, rod)] + [(bodies[name], copies[name]) for name in bodies]


def observed(root):
    """Where the checks read the states."""
    return root.display


def createScene(root):
    background.open(root)  # before any other use of the task scheduler of SOFA
    world = load("world.json")
    root.gravity = [0.0, 0.0, 0.0]
    root.dt = TIME_STEP * SUBSTEPS
    root.addObject("RequiredPlugin", pluginName=reference.PLUGINS)
    root.addObject("VisualStyle", displayFlags="showVisualModels hideBehaviorModels hideCollisionModels")
    root.addObject("DefaultAnimationLoop", computeBoundingBox=False)
    physics, *states = add_physics(world)
    Sofa.Simulation.initRoot(physics)
    pairs = add_display(root, world, *states)
    root.addObject(Exchange(physics, pairs, name="exchange"))
    if PACED:
        root.addObject(Clock(name="clock"))
    reference.add_view(root)
    return root
