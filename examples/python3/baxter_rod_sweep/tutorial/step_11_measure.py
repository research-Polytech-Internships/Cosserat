"""Step 11. Measuring instead of looking: which object leaves the table, and when."""
import Sofa.Core
from step_01_world import start
from step_04_meshes import add_meshes
from step_09_rod_contact import add_everything
from step_10_shadows import set_view

TABLE_TOP = 0.75


class Falls(Sofa.Core.Controller):
    def __init__(self, scene, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.scene, self.times = scene, {}

    def onAnimateEndEvent(self, _event):
        time = self.getContext().getRootContext().time.value
        for name, body in self.scene.objects.items():
            if name not in self.times and body.position.array()[0, 2] < TABLE_TOP:
                self.times[name] = time
                print(f"{name} falls at {time:.2f} s", flush=True)


def add_measure(scene):
    scene.falls = scene.root.addObject(Falls(scene, name="falls"))


def createScene(root):
    scene = start(root, set_view)
    add_everything(scene)
    add_meshes(scene)
    add_measure(scene)
    return root
