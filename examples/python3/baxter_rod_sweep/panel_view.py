"""Works around two defects of the lights of SOFA that make the shadows, or the whole 3D view, disappear."""
import ctypes
import ctypes.util

import Sofa.Core
import Sofa.Simulation

GL_MODELVIEW_MATRIX = 0x0BA6
GL_VIEWPORT, GL_TEXTURE_2D, GL_TEXTURE_BINDING_2D = 0x0BA2, 0x0DE1, 0x8069
GL_TEXTURE_WIDTH, GL_TEXTURE_HEIGHT = 0x1000, 0x1001
GL_FRAMEBUFFER, GL_FRAMEBUFFER_BINDING, GL_COLOR_ATTACHMENT0 = 0x8D40, 0x8CA6, 0x8CE0
GL_ATTACHMENT_OBJECT_TYPE, GL_ATTACHMENT_OBJECT_NAME, GL_TEXTURE = 0x8CD0, 0x8CD1, 0x1702
MAX_FRAMEBUFFER = 256


class PanelViewShadows(Sofa.Core.Controller):
    """Cleans the matrix of the light, and initialises the lights again once the 3D view of the panels exists.

    Matrix: DirectionalLight never sets the last row of its model view matrix, which must be 0 0 0 1. It holds what
    was in the memory: in about one run out of five, the shadow map stayed empty. shaders/lighting.vert ignores this
    row too.

    3D view: the panels (runSofa -g imgui) show the scene through a framebuffer created at the first image. A light of SOFA draws its shadow
    map in a framebuffer of its own, then goes back to the one that was bound when the light was initialised: the
    window. The rest of the image is then drawn behind the panels, and the 3D view stays empty.
    With the simple window (-g glfw) there is no such framebuffer and nothing is done.
    """

    def __init__(self, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.gl = ctypes.CDLL(ctypes.util.find_library("OpenGL") or ctypes.util.find_library("GL"))
        self.gl.glIsFramebuffer.restype = ctypes.c_ubyte
        self.done = False

    def integers(self, name, count=1):
        values = (ctypes.c_int * count)()
        self.gl.glGetIntegerv(name, values)
        return list(values)

    def view_framebuffer(self):
        """The framebuffer whose colour texture has the size of the 3D view, or None."""
        size = self.integers(GL_VIEWPORT, 4)[2:]
        bound, texture = self.integers(GL_FRAMEBUFFER_BINDING)[0], self.integers(GL_TEXTURE_BINDING_2D)[0]
        found, value = None, ctypes.c_int()

        def attachment(parameter):
            self.gl.glGetFramebufferAttachmentParameteriv(
                GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, parameter, ctypes.byref(value))
            return value.value

        def level(parameter):
            self.gl.glGetTexLevelParameteriv(GL_TEXTURE_2D, 0, parameter, ctypes.byref(value))
            return value.value

        for candidate in range(1, MAX_FRAMEBUFFER):
            if not self.gl.glIsFramebuffer(candidate):
                continue
            self.gl.glBindFramebuffer(GL_FRAMEBUFFER, candidate)
            if attachment(GL_ATTACHMENT_OBJECT_TYPE) != GL_TEXTURE:
                continue
            self.gl.glBindTexture(GL_TEXTURE_2D, attachment(GL_ATTACHMENT_OBJECT_NAME))
            if [level(GL_TEXTURE_WIDTH), level(GL_TEXTURE_HEIGHT)] == size:
                found = candidate
        self.gl.glBindTexture(GL_TEXTURE_2D, texture)
        self.gl.glBindFramebuffer(GL_FRAMEBUFFER, bound)
        return found

    def clean_matrix(self):
        """This object is drawn before the meshes, in the shadow map too. The row is zero for any camera."""
        matrix = (ctypes.c_float * 16)()
        self.gl.glGetFloatv(GL_MODELVIEW_MATRIX, matrix)
        if any(matrix[i] != 0.0 for i in (3, 7, 11)):  # true for nan, which has then spread to the other rows
            rows = list(self.getContext().key.modelViewMatrix.value)[:12] + [0.0, 0.0, 0.0, 1.0]
            self.gl.glLoadMatrixf((ctypes.c_float * 16)(*(rows[4 * j + i] for i in range(4) for j in range(4))))

    def draw(self, _params):
        self.clean_matrix()
        bound = self.integers(GL_FRAMEBUFFER_BINDING)[0]
        if self.done or bound != 0:  # another framebuffer is bound while a shadow map is drawn
            return
        self.done = True
        view = self.view_framebuffer()
        if view is None:
            return
        self.gl.glBindFramebuffer(GL_FRAMEBUFFER, view)
        Sofa.Simulation.initTextures(self.getContext().getRootContext())
        self.gl.glBindFramebuffer(GL_FRAMEBUFFER, view)
