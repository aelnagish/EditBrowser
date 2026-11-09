#version 440
layout(location = 0) in vec4 rect;
layout(location = 1) in vec4 color;
layout(location = 0) out vec4 v_color;
layout(std140, binding = 0) uniform ubuf {
    vec4 viewport;
};
void main() {
    const vec2 corners[6] = vec2[](
        vec2(0.0, 0.0), vec2(1.0, 0.0), vec2(0.0, 1.0),
        vec2(0.0, 1.0), vec2(1.0, 0.0), vec2(1.0, 1.0)
    );
    vec2 c = corners[gl_VertexIndex];
    vec2 p = rect.xy + c * rect.zw;
    float x = p.x / viewport.x * 2.0 - 1.0;
    float y = 1.0 - p.y / viewport.y * 2.0;
    gl_Position = vec4(x, y, 0.0, 1.0);
    v_color = color;
}
