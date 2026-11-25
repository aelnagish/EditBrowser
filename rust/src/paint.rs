//! Filling many rectangles into a 32-bit premultiplied ARGB image, the way Qt's raster
//! engine does it for an aliased painter with no pen (the same rounding steps as
//! QRasterizer::rasterizeLine), colours premultiplied and blended source-over with Qt's
//! own integer arithmetic. GenomeBrowser draws read bars, mismatches and insertion ticks with
//! this (tens of thousands per tile), then puts the layer on the tile in one call.

/// Qt's qPremultiply.
#[inline]
pub fn premultiply(x: u32) -> u32 {
    let a = x >> 24;
    let mut t = (x & 0xff00ff) * a;
    t = (t + ((t >> 8) & 0xff00ff) + 0x800080) >> 8;
    t &= 0xff00ff;
    let mut y = ((x >> 8) & 0xff) * a;
    y = y + ((y >> 8) & 0xff) + 0x80;
    y &= 0xff00;
    y | t | (a << 24)
}

/// Qt's BYTE_MUL.
#[inline]
fn byte_mul(x: u32, a: u32) -> u32 {
    let mut t = (x & 0xff00ff) * a;
    t = (t + ((t >> 8) & 0xff00ff) + 0x800080) >> 8;
    t &= 0xff00ff;
    let mut y = ((x >> 8) & 0xff00ff) * a;
    y = y + ((y >> 8) & 0xff00ff) + 0x800080;
    y &= 0xff00ff00;
    y | t
}

#[inline]
fn map(v: f64, scale: f64, offset: f64) -> f64 {
    // QTransform::map (m11 * x + dx); clang fuses it on Apple silicon
    if cfg!(target_arch = "aarch64") { scale.mul_add(v, offset) } else { scale * v + offset }
}

#[inline]
fn fixed_eq(p1: f64, p2: f64) -> bool {
    ((p2 - p1) * 64.0) as i64 == 0          // q26Dot6Compare
}

/// qClipLine of qrasterizer.cpp: false keeps the (clipped) line.
fn clip_line(p1: &mut (f64, f64), p2: &mut (f64, f64), xmin: f64, xmax: f64, ymin: f64,
             ymax: f64) -> bool {
    let (x1, y1) = (&mut p1.0, &mut p1.1);
    let (x2, y2) = (&mut p2.0, &mut p2.1);
    if !(x1.is_finite() && y1.is_finite() && x2.is_finite() && y2.is_finite()) {
        return true;
    }
    if *x1 < xmin {
        if *x2 <= xmin { return true; }
        *y1 += (*y2 - *y1) / (*x2 - *x1) * (xmin - *x1);
        *x1 = xmin;
    } else if *x1 > xmax {
        if *x2 >= xmax { return true; }
        *y1 += (*y2 - *y1) / (*x2 - *x1) * (xmax - *x1);
        *x1 = xmax;
    }
    if *x2 < xmin {
        *y2 += (*y2 - *y1) / (*x2 - *x1) * (xmin - *x2);
        *x2 = xmin;
    } else if *x2 > xmax {
        *y2 += (*y2 - *y1) / (*x2 - *x1) * (xmax - *x2);
        *x2 = xmax;
    }
    if *y1 < ymin {
        if *y2 <= ymin { return true; }
        *x1 += (*x2 - *x1) / (*y2 - *y1) * (ymin - *y1);
        *y1 = ymin;
    } else if *y1 > ymax {
        if *y2 >= ymax { return true; }
        *x1 += (*x2 - *x1) / (*y2 - *y1) * (ymax - *y1);
        *y1 = ymax;
    }
    if *y2 < ymin {
        *x2 += (*x2 - *x1) / (*y2 - *y1) * (ymin - *y2);
        *y2 = ymin;
    } else if *y2 > ymax {
        *x2 += (*x2 - *x1) / (*y2 - *y1) * (ymax - *y2);
        *y2 = ymax;
    }
    false
}

/// The pixels Qt's raster engine fills for ``drawRects`` of one rectangle with an
/// aliased painter whose transform only scales and moves: Qt draws each as a thick
/// line through the middles of its short sides (QRasterizer::rasterizeLine), so the
/// rounding is done the same way here. ``clip`` = (left, top, right, bottom) device
/// pixels, inclusive. Returns (left, width, top, bottom inclusive).
#[allow(clippy::too_many_arguments)]
fn qt_rect(x: f64, y: f64, w: f64, h: f64, sx: f64, sy: f64, dx: f64, dy: f64,
           clip: (i64, i64, i64, i64)) -> Option<(i64, i64, i64, i64)> {
    let (mut x, mut y, mut w, mut h) = (x, y, w, h);
    if w < 0.0 { x += w; w = -w; }                      // QRectF::normalized
    if h < 0.0 { y += h; h = -h; }
    if !(w > 0.0 && h > 0.0) {
        return None;                                  // isEmpty
    }
    let right = x + w;
    let mid_y = (y + (y + h)) * 0.5;
    let a = (map((x + x) * 0.5, sx, dx), map(mid_y, sy, dy));
    let b = (map((right + right) * 0.5, sx, dx), map(mid_y, sy, dy));
    let mut width = h / w;
    if a == b || !(width > 0.0) {
        return None;
    }
    let (cl, ct, cr, cb) = clip;
    let offs = ((b.1 - a.1).abs() * width * 0.5, (b.0 - a.0).abs() * width * 0.5);
    let (tlx, tly) = (cl as f64 - offs.0, ct as f64 - offs.1);
    let (brx, bry) = ((cr + 1) as f64 + offs.0, (cb + 1) as f64 + offs.1);
    let (xmin, ymin) = (tlx, tly);
    let (xmax, ymax) = (tlx + (brx - tlx), tly + (bry - tly));
    let (mut pa, mut pb) = (a, b);
    if clip_line(&mut pa, &mut pb, xmin, xmax, ymin, ymax) {
        return None;
    }
    {
        let d0 = (a.0 - b.0, a.1 - b.1);
        let w0 = d0.0 * d0.0 + d0.1 * d0.1;
        let d = (pa.0 - pb.0, pa.1 - pb.1);
        let ww = d.0 * d.0 + d.1 * d.1;
        if ww == 0.0 {
            return None;
        }
        width *= (w0 / ww).sqrt();
    }
    if fixed_eq(pa.1, pb.1) {
        let xm = (pa.0 + pb.0) * 0.5;
        let dxh = (pb.0 - pa.0).abs() * 0.5;
        let ym = pa.1;
        let dyh = width * dxh;
        pa = (xm, ym - dyh);
        pb = (xm, ym + dyh);
        width = 1.0 / width;
    }
    if !fixed_eq(pa.0, pb.0) {
        return None;                                   // not a rectangle any more
    }
    if pa.1 > pb.1 {
        std::mem::swap(&mut pa, &mut pb);
    }
    let dyl = pb.1 - pa.1;
    let half = 0.5 * width * dyl;
    let (lo_x, hi_x) = (cl as f64, (cr + 1) as f64);
    let (lo_y, hi_y) = (ct as f64, (cb + 1) as f64);
    let left = (pa.0 - half).clamp(lo_x, hi_x);
    let right = (pa.0 + half).clamp(lo_x, hi_x);
    let top = pa.1.clamp(lo_y, hi_y);
    let bottom = pb.1.clamp(lo_y, hi_y);
    if fixed_eq(left, right) || fixed_eq(top, bottom) {
        return None;
    }
    let i_top = (top + 0.5) as i64;
    let i_bottom = if bottom < 0.5 { -1 } else { (bottom - 0.5) as i64 };
    let i_left = (left + 0.5) as i64;
    let i_right = if right < 0.5 { -1 } else { (right - 0.5) as i64 };
    let n = i_right - i_left + 1;
    if n <= 0 || i_bottom < i_top {
        return None;
    }
    Some((i_left, n, i_top, i_bottom))
}

/// Fill rectangles (logical x, y, w, h; the painter's device transform scale ``sx``,
/// ``sy`` and offset ``dx``, ``dy``) with colours (unpremultiplied 0xAARRGGBB) as Qt
/// would on a device whose drawable part is ``clip`` (left, top, right, bottom,
/// inclusive), into ``buf``: a layer of ``height`` rows of ``stride`` pixels
/// (``width`` used) whose top left is device pixel (``ox``, ``oy``). In order.
#[allow(clippy::too_many_arguments)]
pub fn fill_rects(buf: &mut [u32], width: usize, height: usize, stride: usize,
                  ox: i64, oy: i64, clip: (i64, i64, i64, i64),
                  sx: f64, sy: f64, dx: f64, dy: f64,
                  x: &[f64], y: &[f64], w: &[f64], h: &[f64], color: &[u32]) {
    let n = x.len().min(y.len()).min(w.len()).min(h.len()).min(color.len());
    let (wi, hi) = (width as i64, height as i64);
    let mut last = (u32::MAX, 0u32);
    for i in 0..n {
        let Some((l, len, t, b)) = qt_rect(x[i], y[i], w[i], h[i], sx, sy, dx, dy, clip)
        else { continue };
        let ax = (l - ox).max(0);
        let bx = (l + len - ox).min(wi);
        let ay = (t - oy).max(0);
        let by = (b + 1 - oy).min(hi);
        if ax >= bx || ay >= by {
            continue;
        }
        let c = color[i];
        if c != last.0 {
            last = (c, premultiply(c));
        }
        let src = last.1;
        let alpha = src >> 24;
        if alpha == 0 {
            continue;
        }
        let (ax, bx) = (ax as usize, bx as usize);
        for row in ay as usize..by as usize {
            let line = &mut buf[row * stride + ax..row * stride + bx];
            if alpha == 255 {
                line.fill(src);
            } else {
                let ia = 255 - alpha;
                for d in line.iter_mut() {
                    *d = src.wrapping_add(byte_mul(*d, ia));
                }
            }
        }
    }
}

/// Insertion marks sorted by row (``y``) then ``x``: which to keep so that two marks
/// that would touch on screen (within ``pad`` px) show as the longer one alone.
/// Same walk as GenomeBrowser's Python ``_collapse_overlapping_ins``.
pub fn collapse_ins(x: &[f64], y: &[f64], len: &[i64], w: &[f64], pad: f64) -> Vec<bool> {
    let n = x.len().min(y.len()).min(len.len()).min(w.len());
    let mut keep = vec![true; n];
    let max_w = w[..n].iter().cloned().fold(0.0_f64, f64::max);
    for i in 0..n {
        if !keep[i] {
            continue;
        }
        for j in i + 1..n {
            if y[j] != y[i] {
                break;
            }
            if !keep[j] {
                continue;
            }
            if (x[j] - x[i]).abs() < 0.5 * (w[i] + w[j]) + pad {
                if len[j] > len[i] {
                    keep[i] = false;
                    break;
                }
                keep[j] = false;
            } else if x[j] - x[i] >= 0.5 * (w[i] + max_w) + pad {
                break;
            }
        }
    }
    keep
}
