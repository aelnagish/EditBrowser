"""GPU batches of axis-aligned rectangles for the dense alignment picture.

Qt's RHI picks the platform backend (Metal on macOS, D3D11 on Windows, Vulkan or
OpenGL on Linux). Rectangles are uploaded once per tile and drawn instanced; the
readback is a QImage the existing painter blits, so labels, guides and editing stay
where they are. When no GPU can be created (offscreen tests, a failed device) the
caller keeps the QPainter path.

Rebuild the shaders after editing them (from the repo root):

    .venv/.../PySide6/qsb --qt6 -o genomebrowser/ui/shaders/rect.vert.qsb genomebrowser/ui/shaders/rect.vert
    .venv/.../PySide6/qsb --qt6 -o genomebrowser/ui/shaders/rect.frag.qsb genomebrowser/ui/shaders/rect.frag
"""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
from PySide6.QtCore import QByteArray, QSize, Qt
from PySide6.QtGui import (
    QColor,
    QImage,
    QRhiBuffer,
    QRhiDepthStencilClearValue,
    QRhiGraphicsPipeline,
    QRhiShaderResourceBinding,
    QRhiShaderStage,
    QRhiVertexInputAttribute,
    QRhiVertexInputBinding,
    QRhiVertexInputLayout,
    QRhiViewport,
    QShader,
)
from PySide6.QtWidgets import QApplication, QRhiWidget

# Below this, building a QImage on the GPU costs more than QPainter.drawRects.
# Kept low so dense BAM tiles (and height-settle rebuilds) hit the instanced path.
MIN_RECTS = 200
_MAX_PIXELS = 16_000_000
_MAX_RECTS = 2_000_000

_SHADER_DIR = Path(__file__).resolve().parent / "shaders"
_renderer: "_RectWidget | None" = None
_unavailable = False
# parentless QRhiWidget.show() keeps isVisible() true (even with WA_DontShowOnScreen),
# so macOS leaves the dock icon lit after the browser closes — always hide after use.


def _load_shader(name: str) -> QShader:
    data = (_SHADER_DIR / name).read_bytes()
    shader = QShader.fromSerialized(data)
    if not shader.isValid():
        raise RuntimeError(f"invalid shader {name}")
    return shader


def _upload(update, buf, offset: int, data, keep: list) -> None:
    """Upload bytes into a dynamic RHI buffer (PySide6 overload differs by version).

    ``keep`` must outlive the frame so the pointer passed to Qt stays valid.
    """
    arr = np.ascontiguousarray(data)
    keep.append(arr)
    try:
        # PySide ≥ 6.8: (buf, offset, QByteArray / bytes)
        update.updateDynamicBuffer(buf, offset, QByteArray(arr.tobytes()))
        return
    except TypeError:
        pass
    # PySide 6.7: only (buf, offset, size, void*). A plain int overflows on
    # 64-bit addresses, so pass a VoidPtr.
    from shiboken6 import VoidPtr

    update.updateDynamicBuffer(buf, offset, int(arr.nbytes), VoidPtr(int(arr.ctypes.data)))


class _RectWidget(QRhiWidget):
    """Hidden widget whose framebuffer is a rectangle rasterizer."""

    def __init__(self) -> None:
        super().__init__()
        self.setAttribute(Qt.WidgetAttribute.WA_DontShowOnScreen, True)
        self.setAttribute(Qt.WidgetAttribute.WA_QuitOnClose, False)
        self.instances = np.zeros((0, 8), np.float32)
        self.works = False
        self._built = False
        self._size = QSize()
        self.vbuf = None
        self.vcap = 0
        self.ubuf = None
        self.srb = None
        self.pipe = None

    def initialize(self, cb) -> None:  # noqa: ARG002
        self._built = False
        self.vbuf = None
        self.vcap = 0
        self.pipe = None
        rhi = self.rhi()
        if rhi is None:
            self.works = False
            return
        try:
            self.ubuf = rhi.newBuffer(QRhiBuffer.Type.Dynamic,
                                      QRhiBuffer.UsageFlag.UniformBuffer, 16)
            if not self.ubuf.create():
                return
            self.srb = rhi.newShaderResourceBindings()
            self.srb.setBindings([
                QRhiShaderResourceBinding.uniformBuffer(
                    0, QRhiShaderResourceBinding.StageFlag.VertexStage, self.ubuf),
            ])
            if not self.srb.create():
                return
            self._built = True
            self.works = True
        except Exception:
            self.works = False

    def _pipeline(self):
        if self.pipe is not None:
            return self.pipe
        rhi = self.rhi()
        rt = self.renderTarget()
        if rhi is None or rt is None or self.srb is None:
            return None
        layout = QRhiVertexInputLayout()
        layout.setBindings([
            QRhiVertexInputBinding(32, QRhiVertexInputBinding.Classification.PerInstance),
        ])
        layout.setAttributes([
            QRhiVertexInputAttribute(0, 0, QRhiVertexInputAttribute.Format.Float4, 0),
            QRhiVertexInputAttribute(0, 1, QRhiVertexInputAttribute.Format.Float4, 16),
        ])
        ps = rhi.newGraphicsPipeline()
        ps.setShaderStages([
            QRhiShaderStage(QRhiShaderStage.Type.Vertex, _load_shader("rect.vert.qsb")),
            QRhiShaderStage(QRhiShaderStage.Type.Fragment, _load_shader("rect.frag.qsb")),
        ])
        ps.setVertexInputLayout(layout)
        ps.setShaderResourceBindings(self.srb)
        ps.setRenderPassDescriptor(rt.renderPassDescriptor())
        ps.setTopology(QRhiGraphicsPipeline.Topology.Triangles)
        blend = QRhiGraphicsPipeline.TargetBlend()
        blend.enable = True
        blend.srcColor = QRhiGraphicsPipeline.BlendFactor.SrcAlpha
        blend.dstColor = QRhiGraphicsPipeline.BlendFactor.OneMinusSrcAlpha
        blend.srcAlpha = QRhiGraphicsPipeline.BlendFactor.One
        blend.dstAlpha = QRhiGraphicsPipeline.BlendFactor.OneMinusSrcAlpha
        ps.setTargetBlends([blend])
        if not ps.create():
            return None
        self.pipe = ps
        return ps

    def _ensure_vbuf(self, n: int) -> bool:
        """Grow the instance buffer by doubling, like a game's dynamic VB.

        Exact-fit reallocations stall the next frame; a larger buffer is reused
        across tiles until the view needs more rectangles than it holds.
        """
        if self.vbuf is not None and n <= self.vcap:
            return True
        rhi = self.rhi()
        if rhi is None:
            return False
        cap = max(self.vcap, 4096)
        while cap < n:
            cap *= 2
        self.vcap = cap
        self.vbuf = rhi.newBuffer(QRhiBuffer.Type.Dynamic,
                                  QRhiBuffer.UsageFlag.VertexBuffer, self.vcap * 32)
        return bool(self.vbuf.create())

    def render(self, cb) -> None:
        global _unavailable
        if not self._built:
            return
        try:
            tex = self.colorTexture()
            pipe = self._pipeline()
            if tex is None or pipe is None:
                return
            w = tex.pixelSize().width()
            h = tex.pixelSize().height()
            n = len(self.instances)
            if n and not self._ensure_vbuf(n):
                return
            update = self.rhi().nextResourceUpdateBatch()
            keep: list = []
            _upload(update, self.ubuf, 0, np.array([w, h, 0, 0], np.float32), keep)
            if n:
                _upload(update, self.vbuf, 0, self.instances, keep)
            self._frame_keep = keep          # alive until the next render
            cb.beginPass(self.renderTarget(), QColor(0, 0, 0, 0),
                         QRhiDepthStencilClearValue(), update)
            if n:
                cb.setGraphicsPipeline(pipe)
                cb.setShaderResources()
                cb.setViewport(QRhiViewport(0, 0, float(w), float(h)))
                cb.setVertexInput(0, [(self.vbuf, 0)])
                cb.draw(6, n)
            cb.endPass()
        except Exception:
            # never break the window: fall back to QPainter next time
            self.works = False
            _unavailable = True

    def raster(self, width: int, height: int, instances: np.ndarray) -> QImage | None:
        if not QApplication.instance() or width < 1 or height < 1:
            return None
        if len(instances) > _MAX_RECTS:
            instances = instances[:_MAX_RECTS]
        self.instances = np.ascontiguousarray(instances, dtype=np.float32)
        size = QSize(int(width), int(height))
        if self._size != size:
            self.setFixedColorBufferSize(size)
            self._size = size
            self.pipe = None          # the render-pass changed with the texture
        # Never parent this onto the browser (reparenting mid-paint quit the app).
        # Keep it shown with WA_DontShowOnScreen so Metal stays warm — show/hide
        # on every dense BAM tile (coverage → reads jumps) crashed on macOS.
        if not self.isVisible():
            self.show()
        image = self.grabFramebuffer()
        if image.isNull() or self.rhi() is None:
            self.works = False
            return None
        # The blend writes premultiplied pixels; grabFramebuffer labels them straight.
        image.reinterpretAsFormat(QImage.Format.Format_RGBA8888_Premultiplied)
        self.works = True
        return image


def _widget() -> "_RectWidget | None":
    global _renderer, _unavailable
    if _unavailable:
        return None
    if _renderer is None:
        if QApplication.instance() is None:
            return None
        try:
            _renderer = _RectWidget()
            _renderer.resize(4, 4)
        except Exception:
            _unavailable = True
            _renderer = None
            return None
    return _renderer


def shutdown() -> None:
    """Drop the offscreen GPU widget so it cannot keep the process alive in the dock."""
    global _renderer
    w = _renderer
    _renderer = None
    if w is None:
        return
    try:
        w.hide()
        w.deleteLater()
    except Exception:
        pass


def warmup() -> bool:
    """Create the GPU rasterizer once the application exists. Safe to call again.
    False when this process has no GPU (offscreen tests, software GL). A failure
    never raises: the browser keeps the QPainter path."""
    global _unavailable
    # Off unless asked for: on a Mac (Metal, Retina) each GPU batch waits for the GPU
    # and copies the picture back, which made a tile slower than plain QPainter
    # (timed Nov 2026). GENOMEBROWSER_GPU_RECTS=1 turns it back on.
    if (os.environ.get("GENOMEBROWSER_GPU_RECTS") or os.environ.get("GENOMEFLOW_GPU_RECTS", "0")) != "1":
        _unavailable = True
        return False
    app = QApplication.instance()
    # A failed QRhi on the offscreen platform breaks later QPainter draws.
    if app is None or app.platformName() == "offscreen":
        _unavailable = True
        return False
    try:
        widget = _widget()
        if widget is None:
            return False
        if widget.rhi() is not None:
            return widget.works
        image = widget.raster(4, 4, np.zeros((0, 8), np.float32))
        if widget.rhi() is None or image is None:
            _unavailable = True
            return False
        return True
    except Exception:
        _unavailable = True
        return False


def _painter_bounds(painter) -> tuple[QRectF, float] | tuple[None, float]:
    """The paint target's rectangle in the painter's world coordinates, and its DPR.

    Tile painters translate the world (``translate(-x, -top)``) and often have no
    clip; ``clipBoundingRect()`` is then empty or a zero-size point, and falling
    back to ``device.rect()`` mixes device pixels with logical coords — that
    stretched BAM reads into tall vertical streaks when the track was resized.
    """
    from PySide6.QtCore import QPointF, QRectF

    device = painter.device()
    if device is None:
        return None, 1.0
    dpr = float(device.devicePixelRatioF()) or 1.0
    # logical size of the paint device (pixmaps store device pixels)
    lw = float(device.width()) / dpr
    lh = float(device.height()) / dpr
    if lw < 1 or lh < 1:
        return None, dpr
    inv, ok = painter.transform().inverted()
    origin = inv.map(QPointF(0, 0)) if ok else QPointF(0, 0)
    bounds = QRectF(origin.x(), origin.y(), lw, lh)
    clip = painter.clipBoundingRect() if painter.hasClipping() else QRectF()
    if not clip.isEmpty():
        bounds = bounds.intersected(clip)
    if bounds.isEmpty():
        return None, dpr
    return bounds, dpr


def wanted(n: int) -> bool:
    """Whether ``n`` rectangles would be drawn on the GPU here, so callers can skip
    building the GPU's list when they will be drawn with QPainter anyway."""
    import threading

    if n < MIN_RECTS or _unavailable:
        return False
    if threading.current_thread() is not threading.main_thread():
        return False
    return warmup()


def paint_colored_rects(painter, items: list[tuple]) -> bool:
    """Draw ``(x, y, w, h, r, g, b, a)`` rectangles. True when the GPU did it.

    Coordinates are the painter's logical pixels. ``r, g, b, a`` are 0..1,
    straight alpha, later rectangles over earlier ones.
    """
    import threading

    global _unavailable
    n = len(items)
    # QRhi lives on the GUI thread; background tile bakes use QPainter instead.
    if threading.current_thread() is not threading.main_thread():
        return False
    if n < MIN_RECTS or _unavailable or not warmup():
        return False
    widget = _widget()
    if widget is None or widget.rhi() is None:
        return False
    bounds, dpr = _painter_bounds(painter)
    if bounds is None:
        return False
    pw = max(1, int(round(bounds.width() * dpr)))
    ph = max(1, int(round(bounds.height() * dpr)))
    if pw * ph > _MAX_PIXELS:
        return False
    arr = np.asarray(items, dtype=np.float32)
    if arr.ndim != 2 or arr.shape[1] != 8:
        return False
    arr = arr.copy()
    arr[:, 0] = (arr[:, 0] - bounds.left()) * dpr
    arr[:, 1] = (arr[:, 1] - bounds.top()) * dpr
    arr[:, 2] *= dpr
    arr[:, 3] *= dpr
    try:
        image = widget.raster(pw, ph, arr)
    except Exception:
        _unavailable = True
        return False
    if image is None:
        return False
    image.setDevicePixelRatio(dpr)
    painter.drawImage(bounds.topLeft(), image)
    return True


def paint_solid_rects(painter, rects: list[tuple], color: QColor) -> bool:
    """``rects`` is ``(x, y, w, h)`` in logical pixels, all of ``color``."""
    if len(rects) < MIN_RECTS:
        return False
    r, g, b, a = color.redF(), color.greenF(), color.blueF(), color.alphaF()
    return paint_colored_rects(painter, [(x, y, w, h, r, g, b, a) for x, y, w, h in rects])
