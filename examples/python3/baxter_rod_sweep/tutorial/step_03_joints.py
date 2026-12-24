"""Step 3. The skeleton of the robot: joint angles, mapped to one frame per segment."""
from baxter_model import BaxterTree, JointTrajectory
from step_01_world import add_floor, start
from step_02_table import add_table


def add_joints(scene, show_frames=False):
    scene.tree = BaxterTree()  # reads robot.json, converted from the URDF file
    segments = scene.tree.segments
    angles = JointTrajectory(scene.tree.joints)(0.0)
    robot = scene.physics.addChild("robot")
    scene.joints = robot.addObject("MechanicalObject", name="joints", template="Vec1d", position=[[a] for a in angles])
    frames = robot.addChild("segments")
    scene.segments = frames.addObject("MechanicalObject", name="poses", template="Rigid3d",
                                      position=[[0, 0, 0, 0, 0, 0, 1]] * len(segments),
                                      showObject=show_frames, showObjectScale=0.12)
    frames.addObject("KinematicChainMapping", template="Vec1d,Rigid3d,Rigid3d", input1=scene.joints.getLinkPath(),
                     output=scene.segments.getLinkPath(), jointTypes=[s["type"] for s in segments],
                     axes=[s["axis"] for s in segments], pivots=[s["pivot"] for s in segments],
                     restPoses=[s["restPose"] for s in segments], parents=[s["parent"] for s in segments])


def createScene(root):
    scene = start(root)
    add_floor(scene)
    add_table(scene)
    add_joints(scene, show_frames=True)
    return root
