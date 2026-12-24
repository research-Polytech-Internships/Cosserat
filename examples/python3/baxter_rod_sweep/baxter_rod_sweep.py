"""Baxter sweeping a soft rod across a table.

SOFA version of the animation of the home page of SoRoSim++ (https://github.com/GVSRobotics/sorosimpp).
The arms follow a prescribed joint trajectory (KinematicChainMapping). The rod is a Cosserat rod whose
unknowns are the poses of its nodes (CosseratFramesForceField); its end nodes follow the grippers. The rod
pushes free rigid bodies lying on a table (Lagrangian contact with Coulomb friction).

    runSofa -l SofaPython3,SofaGLFW -g glfw baxter_rod_sweep.py      (the view alone)
    runSofa -l SofaPython3,SofaImGui -g imgui baxter_rod_sweep.py    (with the panels)

Environment variables: BAXTER_VISUALS=0 leaves the meshes of the robot out (faster checks);
BAXTER_RECORD=<directory> saves 12 frames per second of simulation (needs a GUI, see recorder.py).
The data of assets/generated are written by tools/urdf_to_sofa.py and tools/compute_rod_start.py.
"""

import os
import sys
from xml.etree import ElementTree

import numpy as np
import Sofa
import Sofa.Core
import Sofa.Gui
from scipy.spatial.transform import Rotation

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from baxter_model import GENERATED, BaxterTree, JointTrajectory, load  # noqa: E402
from panel_view import PanelViewShadows  # noqa: E402
from recorder import FrameRecorder  # noqa: E402
from rod import add_rod_collision, add_rod_model, add_rod_visual, damping_ratio  # noqa: E402
from table import ROD_GROUP, STATIC_GROUP, add_objects, add_static_world  # noqa: E402

WITH_VISUALS = os.environ.get("BAXTER_VISUALS", "1") != "0"

PLUGINS = [
    "Cosserat",
    "Sofa.Component.AnimationLoop",
    "Sofa.Component.Collision.Detection.Algorithm",
    "Sofa.Component.Collision.Detection.Intersection",
    "Sofa.Component.Collision.Geometry",
    "Sofa.Component.Collision.Response.Contact",
    "Sofa.Component.Constraint.Lagrangian.Correction",
    "Sofa.Component.Constraint.Lagrangian.Solver",
    "Sofa.Component.Constraint.Projective",
    "Sofa.Component.IO.Mesh",
    "Sofa.Component.IntegrationScheme.Backward",
    "Sofa.Component.LinearSolver.Direct",
    "Sofa.Component.Mapping.NonLinear",
    "Sofa.Component.Mass",
    "Sofa.Component.Setting",
    "Sofa.Component.StateContainer",
    "Sofa.Component.Topology.Container.Constant",
    "Sofa.Component.Visual",
    "Sofa.GL.Component.Rendering3D",
    "Sofa.GL.Component.Shader",
]

# Contact constraints are created below ALARM_DISTANCE and keep the surfaces CONTACT_DISTANCE apart [m].
# The former must exceed the motion in one step: a falling object reaches 4 m/s, i.e. 8 mm.
ALARM_DISTANCE, CONTACT_DISTANCE = 0.012, 0.0005

# Friction between the rod and the objects. This value is CALIBRATED on the reference animation, the published
# coefficient is 0.5 for every contact. The rod must climb over the cone and leave it on the table: this happens from
# 0.2 (where the block nearly stays on the table) to 0.3; from 0.35 on, the rod pushes the cone off the table.
ROD_OBJECT_FRICTION = 0.25

# View and light of the animation. The direction of the light is measured on the shadow of the table.
VIEW = os.path.join(HERE, "baxter_rod_sweep.py.view")
LIGHT_DIRECTION = [-0.835, 0.52, -1.0]


class JointMotion(Sofa.Core.Controller):
    """Prescribes the joint angles and the end nodes of the rod.

    The step from t to t + dt ends at the angles of t + dt, and the end nodes of the rod are on the grippers of
    t + dt from its beginning. FreeMotionAnimationLoop cancels the velocity of the fixed nodes once the system is
    solved, so that they stay there; their velocity only acts through the right-hand side, (dt + r) K v with r the
    stiffness-proportional damping. The part dt K v is already in the elastic force, as these nodes have moved:
    r K v is left, hence the factor r / (dt + r).
    """

    def __init__(self, tree, joints, rod_nodes, rayleigh_stiffness, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.tree, self.joints, self.rod_nodes, self.damping = (
            tree,
            joints,
            rod_nodes,
            rayleigh_stiffness,
        )
        self.ends = [
            (0, tree.index["right_soft_object"]),
            (-1, tree.index["rod_tip_target"]),
        ]
        self.trajectory = JointTrajectory(tree.joints)

    def onAnimateBeginEvent(self, event):
        dt = event["dt"]
        target = self.trajectory(self.getContext().time.value + dt)
        current = self.joints.position.array()[:, 0]
        with self.joints.velocity.writeable() as velocity:
            velocity[:, 0] = (target - current) / dt
        with self.joints.position.writeable() as position:
            position[:, 0] = target
        frames = self.tree.forward(target)
        factor = self.damping / (dt + self.damping) / dt
        with (
            self.rod_nodes.position.writeable() as nodes,
            self.rod_nodes.velocity.writeable() as velocity,
        ):
            for node, segment in self.ends:
                orientation = Rotation.from_matrix(frames[segment][:3, :3])
                turn = orientation * Rotation.from_quat(nodes[node, 3:]).inv()
                velocity[node, :3] = factor * (frames[segment][:3, 3] - nodes[node, :3])
                velocity[node, 3:] = factor * turn.as_rotvec()
                nodes[node, :3], nodes[node, 3:] = (
                    frames[segment][:3, 3],
                    orientation.as_quat(),
                )


def add_robot(root):
    """Kinematic tree with one Rigid3 frame per segment."""
    tree = BaxterTree()
    segments = tree.segments
    start = JointTrajectory(tree.joints)(0.0)
    with root.addChild("robot") as robot:
        joints = robot.addObject(
            "MechanicalObject",
            name="joints",
            template="Vec1d",
            position=[[angle] for angle in start],
        )
        with robot.addChild("segments") as frames:
            poses = frames.addObject(
                "MechanicalObject",
                name="poses",
                template="Rigid3d",
                position=[[0, 0, 0, 0, 0, 0, 1]] * len(segments),
            )
            frames.addObject(
                "KinematicChainMapping",
                name="mapping",
                template="Vec1d,Rigid3d,Rigid3d",
                input1=joints.getLinkPath(),
                output=poses.getLinkPath(),
                jointTypes=[s["type"] for s in segments],
                axes=[s["axis"] for s in segments],
                pivots=[s["pivot"] for s in segments],
                restPoses=[s["restPose"] for s in segments],
                parents=[s["parent"] for s in segments],
            )
    return tree, joints, poses


def add_robot_visuals(parent, tree, poses, directory=GENERATED):
    """Meshes of the segments. Those of the torso, which never moves, are placed once and not mapped."""
    torso = tree.forward(np.zeros(len(tree.joints)))[0]
    for k, visual in enumerate(tree.visuals if WITH_VISUALS else []):
        if visual["color"][3] < 1.0:
            continue  # translucent markers of the hand sensors, hardly visible in the animation
        with parent.addChild(f"visual_{k:02d}") as node:
            node.addObject(
                "MeshOBJLoader",
                name="loader",
                filename=os.path.join(directory, visual["file"]),
            )
            model = node.addObject(
                "OglModel", name="model", src="@loader", color=visual["color"]
            )
            if visual["segment"] == 0:
                model.translation = torso[:3, 3].tolist()
                model.rotation = (
                    Rotation.from_matrix(torso[:3, :3])
                    .as_euler("xyz", degrees=True)
                    .tolist()
                )
                continue
            node.addObject(
                "RigidMapping",
                input=poses.getLinkPath(),
                output="@model",
                index=visual["segment"],
                globalToLocalCoords=False,
            )


def add_rod(root):
    rod = load("world.json")["rod"]
    with root.addChild("rod") as node:
        scheme = node.addObject(
            "EulerImplicitIntegrationScheme",
            name="scheme",
            rayleighMass=0.0,
            rayleighStiffness=damping_ratio(rod),
        )
        node.addObject("BTDLinearSolver", name="solver", template="BTDMatrix6d")
        nodes = add_rod_model(node, rod, load("rod_start.json")["poses"])
        node.addObject("LinearSolverConstraintCorrection", linearSolver="@solver")
        add_rod_collision(node, rod, nodes, ROD_GROUP)
        add_rod_visual(node, rod, nodes)
    return nodes, scheme


class ShaderFiles(Sofa.Core.Controller):
    """Gives our files to the OglShadowShader that follows in the node.

    LightManager sets the files of SOFA when it is initialised, and OglShadowShader reads them when it is
    initialised: this object must stand between them.
    """

    def init(self):
        shader = self.getContext().shadowShader
        for data, name in (
            (shader.fileVertexShaders, "lighting.vert"),
            (shader.fileFragmentShaders, "lighting.frag"),
        ):
            data.value = str(
                [os.path.join(HERE, "shaders", name)] * 2
            )  # without and with shadows


def add_view(root):
    panels = "imgui" in Sofa.Gui.GUIManager.ListSupportedGUI()
    root.addObject("ViewerSetting", resolution=[1500, 950] if panels else [720, 450])
    root.addObject("BackgroundSetting", color=[1.0, 1.0, 1.0, 1.0])
    # The GUI centres the camera on the scene when it starts, then reads its position again in the same file.
    view = {item.tag: item.get("value") for item in ElementTree.parse(VIEW).getroot()}
    root.addObject("InteractiveCamera", name="camera", computeZClip=False, **view)
    # The shadow map covers a cube as wide as the diagonal of this box, and starts at half its height.
    root.bbox = [[-0.5, -0.5, -1.7], [0.5, 0.5, 1.7]]
    root.addObject("LightManager", shadows=True, ambient=[1.65, 1.65, 1.65, 1.0])
    root.addObject(
        "DirectionalLight",
        name="key",
        direction=LIGHT_DIRECTION,
        color=[0.93, 0.93, 0.93, 1.0],
        shadowTextureSize=4096,
    )
    root.addObject(ShaderFiles(name="shaderFiles"))
    root.addObject("OglShadowShader", name="shadowShader")
    root.addObject(PanelViewShadows(name="panelViewShadows"))
    if "BAXTER_RECORD" in os.environ:
        root.addObject(FrameRecorder(os.environ["BAXTER_RECORD"], name="recorder"))


def add_contact(root, friction, alarm_distance=ALARM_DISTANCE, angle_cone=0.0):
    root.addObject("CollisionPipeline")
    root.addObject("BruteForceBroadPhase")
    root.addObject("BVHNarrowPhase")
    root.addObject(
        "LocalMinDistance",
        name="proximity",
        alarmDistance=alarm_distance,
        contactDistance=CONTACT_DISTANCE,
        angleCone=angle_cone,
    )
    # The first rule that matches applies; the objects have no group.
    contact = "FrictionContactConstraint"
    root.addObject(
        "RuleBasedContactManager",
        name="response",
        response=contact,
        responseParams=f"mu={friction}",
        rules=f"{ROD_GROUP} {STATIC_GROUP} {contact}?mu={friction} "
        f"{ROD_GROUP} * {contact}?mu={ROD_OBJECT_FRICTION}",
    )


def createScene(root):
    world = load("world.json")
    root.gravity = [0.0, 0.0, -9.81]
    root.dt = world["dt"]
    root.addObject("RequiredPlugin", pluginName=PLUGINS)
    root.addObject(
        "VisualStyle",
        displayFlags="showVisualModels hideBehaviorModels hideCollisionModels",
    )
    root.addObject("FreeMotionAnimationLoop")
    # With a tolerance of 1e-6, the objects at rest creep on the table by about 0.5 mm/s.
    root.addObject(
        "BlockGaussSeidelConstraintSolver",
        name="constraints",
        maxIterations=1000,
        tolerance=1e-8,
    )
    add_contact(root, world["friction"])
    tree, joints, poses = add_robot(root)
    add_robot_visuals(root.robot.segments, tree, poses)
    rod_nodes, scheme = add_rod(root)
    root.addObject(
        JointMotion(
            tree, joints, rod_nodes, scheme.rayleighStiffness.value, name="motion"
        )
    )
    add_static_world(root, world)
    add_objects(root, world)
    add_view(root)
    return root
