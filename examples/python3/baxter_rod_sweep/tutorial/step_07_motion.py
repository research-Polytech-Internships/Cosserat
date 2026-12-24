"""Step 7. The motion: a controller moves the joints, and the ends of the rod with the grippers."""
import Sofa.Core
from baxter_model import JointTrajectory
from scipy.spatial.transform import Rotation
from step_01_world import add_floor, start
from step_02_table import add_table
from step_03_joints import add_joints
from step_04_meshes import add_meshes
from step_05_rod import add_rod


class Motion(Sofa.Core.Controller):
    def __init__(self, scene, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.scene, self.trajectory = scene, JointTrajectory(scene.tree.joints)

    def onAnimateBeginEvent(self, event):
        scene, dt = self.scene, event["dt"]
        angles = self.trajectory(self.getContext().time.value + dt)  # where the step must end
        with scene.joints.position.writeable() as q, scene.joints.velocity.writeable() as rate:
            rate[:, 0] = (angles - q[:, 0]) / dt
            q[:, 0] = angles
        frames = scene.tree.forward(angles)
        # The held nodes are moved at once, hence their neighbours feel the elastic force of the new position. Their
        # velocity only brings the damping force r K v; the scheme multiplies it by (dt + r), which is undone here.
        r = scene.rod_scheme.rayleighStiffness.value
        factor = r / (dt + r) / dt
        with scene.rod.position.writeable() as x, scene.rod.velocity.writeable() as v:
            for node, name in ((0, "right_soft_object"), (-1, "rod_tip_target")):
                target = frames[scene.tree.index[name]]
                turn = Rotation.from_matrix(target[:3, :3])
                v[node, :3] = factor * (target[:3, 3] - x[node, :3])
                v[node, 3:] = factor * (turn * Rotation.from_quat(x[node, 3:]).inv()).as_rotvec()
                x[node, :3], x[node, 3:] = target[:3, 3], turn.as_quat()


def add_motion(scene):
    scene.physics.addObject(Motion(scene, name="motion"))


def createScene(root):
    scene = start(root)
    add_floor(scene)
    add_table(scene)
    add_joints(scene)
    add_meshes(scene)
    add_rod(scene)
    add_motion(scene)
    return root
