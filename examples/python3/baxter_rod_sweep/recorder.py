"""Saves the frames drawn by the GUI as PNG files (runSofa -g glfw, with or without --offscreen)."""
import ctypes
import ctypes.util
import os
import struct
import zlib

import numpy as np
import Sofa.Core

GL_VIEWPORT, GL_RGB, GL_UNSIGNED_BYTE, GL_PACK_ALIGNMENT, GL_FRONT = 0x0BA2, 0x1907, 0x1401, 0x0D05, 0x0404


def write_png(path, image):
    height, width, _ = image.shape
    rows = np.hstack([np.zeros((height, 1), np.uint8), image.reshape(height, -1)]).tobytes()

    def chunk(tag, data):
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data))

    with open(path, "wb") as f:
        f.write(b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0))
                + chunk(b"IDAT", zlib.compress(rows, 4)) + chunk(b"IEND", b""))


class FrameRecorder(Sofa.Core.Controller):
    """At the beginning of a step, the front buffer shows the state reached by the previous one.

    Image n shows the instant n / fps + 0.06 s, like the reference animation.
    """

    def __init__(self, directory, fps=12.0, offset=0.06, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        os.makedirs(directory, exist_ok=True)
        self.directory, self.period, self.offset, self.count = directory, 1.0 / fps, offset, 0
        self.gl = ctypes.CDLL(ctypes.util.find_library("OpenGL") or ctypes.util.find_library("GL"))

    def onAnimateBeginEvent(self, _event):
        time = self.getContext().getRootContext().time.value
        if time + 1e-9 < self.count * self.period + self.offset:
            return
        viewport = (ctypes.c_int * 4)()
        self.gl.glGetIntegerv(GL_VIEWPORT, viewport)
        width, height = viewport[2], viewport[3]
        pixels = np.empty((height, width, 3), np.uint8)
        self.gl.glPixelStorei(GL_PACK_ALIGNMENT, 1)
        self.gl.glReadBuffer(GL_FRONT)
        self.gl.glReadPixels(0, 0, width, height, GL_RGB, GL_UNSIGNED_BYTE, pixels.ctypes.data_as(ctypes.c_void_p))
        write_png(os.path.join(self.directory, f"frame_{self.count:04d}.png"), pixels[::-1])
        self.count += 1
