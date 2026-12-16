#version 440
layout(location = 0) in vec4 v_color;
layout(location = 1) in vec2 v_px;
layout(location = 2) in vec4 v_shape;
layout(location = 0) out vec4 fragColor;
void main() {
    float shape = v_shape.x;
    float tip = v_shape.w;
    if (tip > 0.0) {
        float w = v_shape.y;
        float h = v_shape.z;
        float mid = h * 0.5;
        float dy = abs(v_px.y - mid) / max(mid, 1e-3);
        if (shape < 1.5) {             // 1: forward read, point at the right end
            float lx = v_px.x - (w - tip);
            if (lx > 0.0 && dy > 1.0 - lx / tip)
                discard;
        } else {                       // 2: reverse read, point at the left end
            if (v_px.x < tip && dy > v_px.x / tip)
                discard;
        }
    }
    fragColor = vec4(v_color.rgb * v_color.a, v_color.a);
}
