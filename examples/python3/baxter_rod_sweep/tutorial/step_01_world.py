"""Step 1. An empty world: gravity, time step, animation loop, camera and floor."""
import os
import sys
from types import SimpleNamespace

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.dirname(HERE)]

from baxter_model import load  # noqa: E402

PLUGINS = [
    "Cosserat", "Sofa.Component.AnimationLoop", "Sofa.Component.Collision.Detection.Algorithm",
    "Sofa.Component.Collision.Detection.Intersection", "Sofa.Component.Collision.Geometry",
    "Sofa.Component.Collision.Response.Contact", "Sofa.Component.Constraint.Lagrangian.Correction",
    "Sofa.Component.Constraint.Lagrangian.Solver", "Sofa.Component.Constraint.Projective",
    "Sofa.Component.IntegrationScheme.Backward", "Sofa.Component.IO.Mesh", "Sofa.Component.LinearSolver.Direct",
    "Sofa.Component.Mapping.NonLinear", "Sofa.Component.Mass", "Sofa.Component.Setting",
    "Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Constant", "Sofa.Component.Visual",
    "Sofa.GL.Component.Rendering3D", "Sofa.GL.Component.Shader",
]


def add_loop(node):
    """Free motion, collision detection, then correction by the constraints (used from step 8 on)."""
    node.addObject("FreeMotionAnimationLoop")
    node.addObject("BlockGaussSeidelConstraintSolver", name="constraints", maxIterations=1000, tolerance=1e-6)


def add_camera(root):
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels")
    root.addObject("BackgroundSetting", color=[1.0, 1.0, 1.0, 1.0])
    root.addObject("InteractiveCamera", name="camera", position=[2.92027917, -1.56234783, 1.95795268],
                   orientation=[0.51408857, 0.28496394, 0.39221922, 0.70758221], distance=3.1, fieldOfView=34,
                   computeZClip=False, zNear=0.1, zFar=30.0)
    root.bbox = [[-0.5, -0.5, -0.1], [1.0, 0.5, 1.7]]  # the GUI centres the camera on it when it starts


def add_floor(scene):
    a = 3.0
    points = [[-a, -a, 0.0], [a, -a, 0.0], [a, a, 0.0], [-a, a, 0.0]]
    floor = scene.physics.addChild("floor")
    floor.addObject("OglModel", name="model", position=points, quads=[[0, 1, 2, 3]], color=[0.75, 0.77, 0.81, 1.0])


def start(root, add_view=add_camera):
    """The common beginning of all the steps. The physics may later live in a node of its own (step 12)."""
    root.gravity = [0.0, 0.0, -9.81]  # metres, kilograms, seconds; z points up
    root.dt = 0.005
    root.addObject("RequiredPlugin", pluginName=PLUGINS)
    add_loop(root)
    add_view(root)
    return SimpleNamespace(root=root, physics=root, world=load("world.json"))


def createScene(root):
    scene = start(root)
    add_floor(scene)
    return root
