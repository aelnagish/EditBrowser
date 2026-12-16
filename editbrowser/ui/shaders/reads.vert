#version 440
// One instance = one rectangle (or pointed read end, or clip mark) of a read chunk.
// x is in bases from the chunk's first base, y in logical pixels under the rows' top,
// so panning and zooming only change the uniforms: the geometry stays on the GPU.
layout(location = 0) in vec4 geo;     // x_bp, w_bp, y_px, h_px
layout(location = 1) in vec4 extra;   // min_w_px, x_off_px, shape, read_len_bp
layout(location = 2) in vec4 color;   // straight alpha
layout(location = 0) out vec4 v_color;
layout(location = 1) out vec2 v_px;          // pixel inside the rectangle
layout(location = 2) out vec4 v_shape;       // shape, w_px, h_px, tip_px (same at every corner)
layout(std140, binding = 0) uniform buf {
    mat4 corr;      // QRhi clip-space correction
    vec4 view;      // viewport w, h (logical px), ppb, clip mark width
    vec4 org;       // x of the chunk's first base, y of the rows' top (logical px), mism, -
};
void main() {
    const vec2 corners[6] = vec2[](
        vec2(0.0, 0.0), vec2(1.0, 0.0), vec2(0.0, 1.0),
        vec2(0.0, 1.0), vec2(1.0, 0.0), vec2(1.0, 1.0)
    );
    vec2 c = corners[gl_VertexIndex];
    float ppb = view.z;
    float shape = extra.z;
    float x0;
    float w;
    if (shape > 4.5 && shape < 5.5) {   // 5: absolute logical pixels (a job's background)
        x0 = geo.x;
        w = geo.y;
    } else if (shape > 5.5 && shape < 6.5) {   // 6: a mark of fixed pixel width centred
        w = extra.x;                          // on its base edge (insertion tick)
        x0 = org.x + geo.x * ppb - w * 0.5;
    } else if (shape > 3.5 && shape < 4.5) {   // 4: soft-clip mark, a line on its base
        w = view.w;
        x0 = org.x + geo.x * ppb - w * 0.5;
    } else {
        x0 = org.x + geo.x * ppb + extra.y;
        w = max(geo.y * ppb, extra.x);
    }
    float y0 = (shape > 4.5 && shape < 5.5) ? geo.z : org.y + geo.z;
    float h = geo.w;
    // pointed read end: only when the read is long enough on screen (as on the CPU)
    float tip = 0.0;
    if ((shape > 0.5 && shape < 2.5) && ppb * extra.w > 10.0 && w > 3.0)
        tip = min(max(3.0, h * 0.5), w * 0.5);
    // mismatch boxes (shape 3) only past the zoom where they are drawn
    if (shape > 2.5 && shape < 3.5 && org.z < 0.5)
        w = 0.0;
    // 7: a short deletion cut open in its read's bar, only once it is a pixel wide
    if (shape > 6.5 && shape < 7.5 && geo.y * ppb < 1.0)
        w = 0.0;
    // 8: the thin line across such a cut (same rule)
    if (shape > 7.5 && shape < 8.5 && geo.y * ppb < 1.0)
        w = 0.0;
    // keep huge quads inside the view: a long thin quad cut by the clipper can lose
    // the one pixel row of a line (seen in ggv)
    float xa = clamp(x0, -16.0, view.x + 16.0);
    float xb = clamp(x0 + w, -16.0, view.x + 16.0);
    if (w > 0.0 && shape < 0.5) {
        x0 = xa;
        w = xb - xa;
    }
    vec2 p = vec2(x0, y0) + c * vec2(w, h);
    v_px = c * vec2(w, h);
    v_shape = vec4(shape, w, h, tip);
    v_color = color;
    float x = p.x / view.x * 2.0 - 1.0;
    float y = 1.0 - p.y / view.y * 2.0;
    gl_Position = corr * vec4(x, y, 0.0, 1.0);
}
