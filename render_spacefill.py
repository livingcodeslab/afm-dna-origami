#!/usr/bin/env python3
"""Space-filling (van der Waals / CPK-style solid surface) renders of oxDNA.

One opaque sphere per nucleotide at the base site (pos + 0.4*a1, the same
convention as talos_analyze.py), radius 0.55 nm by default: the duplex reads
as a solid ~2 nm tube while the major/minor grooves stay visible.  Spheres are
rasterised into a z-buffer in orthographic projection, so the depth order is
exact (no painter's-algorithm glitches) and every sphere gets a per-pixel
normal: diffuse + specular highlight, rim light, and depth cueing.
Scaffold = warm red, staples = blue, same palette as render_vis.py.

Usage:
  render_spacefill.py CONF TOP OUT.png [options]

Options:
  --pairs FILE       designed-pairs text file (used to unwrap PBC)
  --views LIST       comma list from iso,iso2,front,side,top,top_dn
                     or az,el pairs like 35,25
  --width N          per-panel width  (default 1300)
  --height N         per-panel height (default 900)
  --radius NM        sphere radius in nm (default 0.55)
  --zoom SPEC        x,y,z,r in nm (center + half-width) to show a sub-volume
  --title TEXT       figure title (default basename of conf)
  --color MODE       strand (default): scaffold red, staples blue
                     chain: color every strand with a distinct hue
  --no-unwrap        skip PBC unwrapping
  --ss N             supersampling factor (default 2)
"""
import argparse
import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

from render_vis import (
    VIEWS,
    draw_label,
    read_conf,
    read_top,
    strand_colors,
    unwrap,
    view_basis,
)

BASE_OFFSET = 0.4  # base site = pos + 0.4 * a1 (oxDNA units, a1 unit-length)


def label_font(size, bold=True):
    face = "DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf"
    try:
        return ImageFont.truetype(f"/usr/share/fonts/truetype/dejavu/{face}", size)
    except Exception:
        return ImageFont.load_default()


def render_panel(site, strand, cols, az, el, width, height, radius_nm,
                 zoom=None, ss=2, bg=(252, 252, 250)):
    """Rasterise the sphere cloud into an image (z-buffered orthographic)."""
    v, right, up = view_basis(az, el)
    sx = site @ right
    sy = -(site @ up)
    depth = site @ v

    if zoom is not None:
        rad = zoom[1]
        c = np.asarray(zoom[0], float)
        cx = float(c @ right)
        cy = float(-(c @ up))
        x0, x1 = cx - rad - radius_nm, cx + rad + radius_nm
        y0, y1 = cy - rad - radius_nm, cy + rad + radius_nm
    else:
        span0 = max(sx.max() - sx.min(), sy.max() - sy.min())
        pad = 0.04 * span0 + radius_nm
        x0, x1 = sx.min() - pad, sx.max() + pad
        y0, y1 = sy.min() - pad, sy.max() + pad
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2

    W, H = int(width * ss), int(height * ss)
    span = max(x1 - x0, y1 - y0)
    s = min(W, H) / span
    if zoom is not None:
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2

    px = W / 2 + (sx - cx) * s
    py = H / 2 + (sy - cy) * s
    r_px = radius_nm * s

    keep = np.ones(len(site), bool)
    if zoom is not None:
        p0 = site - np.asarray(zoom[0])
        keep = np.abs(p0 @ right) < zoom[1] + radius_nm
        keep &= np.abs(p0 @ up) < zoom[1] + radius_nm
        keep &= np.abs(p0 @ v) < zoom[1] * 2.0 + radius_nm
    keep &= (px + r_px > 0) & (px - r_px < W)
    keep &= (py + r_px > 0) & (py - r_px < H)
    idx = np.where(keep)[0]
    if len(idx) == 0:
        return Image.new("RGB", (width, height), bg)
    idx = idx[np.argsort(-depth[idx])]  # nearest first: far spheres fail early

    dmin, dmax = depth[idx].min(), depth[idx].max()
    if dmax <= dmin:
        dmax = dmin + 1.0
    dz = dmax - dmin

    # per-pixel sphere shading tables (identical for every sphere)
    R = int(math.ceil(r_px))
    off = np.arange(-R, R + 1, dtype=np.float32)
    gy, gx = np.meshgrid(off, off, indexing="ij")
    d2 = (gx * gx + gy * gy) / np.float32(r_px * r_px)
    inside = d2 < 1.0
    nz = np.sqrt(np.clip(1.0 - d2, 0.0, 1.0)).astype(np.float32)
    zoff = (np.float32(r_px) * nz).astype(np.float32)
    nx = (gx / np.float32(r_px)).astype(np.float32)
    ny = (gy / np.float32(r_px)).astype(np.float32)

    light = np.array([-0.42, -0.62, 0.66], np.float32)
    light /= np.linalg.norm(light)
    half = light + np.array([0.0, 0.0, 1.0], np.float32)
    half /= np.linalg.norm(half)
    diffuse = np.clip(nx * light[0] + ny * light[1] + nz * light[2], 0.0, 1.0)
    spec = np.clip(nx * half[0] + ny * half[1] + nz * half[2], 0.0, 1.0) ** 40
    rim = (1.0 - nz) ** 2.2
    A = (0.30 + 0.80 * diffuse + 0.26 * rim).astype(np.float32)
    S = (0.85 * spec).astype(np.float32)

    zbuf = np.full((H, W), -1e9, np.float32)
    cbuf = np.empty((H, W, 3), np.float32)
    cbuf[:, :] = np.asarray(bg, np.float32)

    for i in idx:
        y0 = int(round(float(py[i]))) - R
        x0 = int(round(float(px[i]))) - R
        ys0, ys1 = max(0, y0), min(H, y0 + 2 * R + 1)
        xs0, xs1 = max(0, x0), min(W, x0 + 2 * R + 1)
        if ys1 <= ys0 or xs1 <= xs0:
            continue
        gys = slice(ys0 - y0, ys1 - y0)
        gxs = slice(xs0 - x0, xs1 - x0)
        z = np.float32(depth[i] * s) + zoff[gys, gxs]
        win = zbuf[ys0:ys1, xs0:xs1]
        m = inside[gys, gxs] & (z > win)
        if not m.any():
            continue
        win[m] = z[m]
        t = np.float32((depth[i] - dmin) / dz)
        fog = 0.58 + 0.42 * t
        a = A[gys, gxs][m] * fog
        sp = S[gys, gxs][m] * (0.55 + 0.45 * fog) * 255.0
        col = cols.get(int(strand[i]), (128, 128, 128))
        cwin = cbuf[ys0:ys1, xs0:xs1]
        for ch in range(3):
            cwin[..., ch][m] = np.clip(col[ch] * a + sp, 0.0, 255.0)

    img = Image.fromarray(cbuf.astype(np.uint8), "RGB")
    return img.resize((width, height), Image.LANCZOS)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("conf")
    ap.add_argument("top")
    ap.add_argument("out")
    ap.add_argument("--pairs", default=None)
    ap.add_argument("--views", default="iso,front,top,side")
    ap.add_argument("--width", type=int, default=1300)
    ap.add_argument("--height", type=int, default=900)
    ap.add_argument("--radius", type=float, default=0.55)
    ap.add_argument("--zoom", default=None)
    ap.add_argument("--title", default=None)
    ap.add_argument("--color", default="strand")
    ap.add_argument("--no-unwrap", action="store_true")
    ap.add_argument("--ss", type=int, default=2)
    args = ap.parse_args()

    strand, bases, n3, n5 = read_top(args.top)
    pos, a1, n = read_conf(args.conf)
    site = pos + BASE_OFFSET * a1
    box = None
    for l in open(args.conf).read().splitlines()[:3]:
        if l.startswith("b ="):
            box = float(l.split()[2])
    if box and not args.no_unwrap:
        site = unwrap(site, strand, n5, n3, box, args.pairs)
    site = site - site.mean(0)
    cols = strand_colors(strand, args.color)
    zoom = None
    if args.zoom:
        parts = [float(x) for x in args.zoom.split(",")]
        zoom = (np.array(parts[:3]), parts[3])

    vlist = []
    for name in args.views.split(","):
        name = name.strip()
        if not name:
            continue
        if name in VIEWS:
            az, el = VIEWS[name]
            vlist.append((name, az, el))
        elif "," in name:
            az, el = [float(x) for x in name.split(",")]
            vlist.append((f"az{az:.0f} el{el:.0f}", az, el))
    if not vlist:
        vlist = [("iso", 38, 28)]

    panels = []
    for name, az, el in vlist:
        img = render_panel(site, strand, cols, az, el, args.width, args.height,
                           args.radius, zoom=zoom, ss=args.ss)
        draw_label(img, name)
        panels.append(img)

    ncol = 2 if len(panels) > 1 else 1
    nrow = (len(panels) + ncol - 1) // ncol
    head = 64
    W = ncol * args.width
    H = nrow * args.height + head
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    for k, img in enumerate(panels):
        r, c = divmod(k, ncol)
        canvas.paste(img, (c * args.width, head + r * args.height))
    title = args.title or Path(args.conf).name
    draw = ImageDraw.Draw(canvas)
    size = 30
    while size > 18 and draw.textlength(title, font=label_font(size)) > W - 340:
        size -= 4
    draw_label(canvas, title, (18, 14), size=size)
    dr = ImageDraw.Draw(canvas)
    font = label_font(22, bold=False)
    lx = W - 300
    for lab, col in [("scaffold", cols[int(strand.min())]),
                     ("staples", cols[2] if 2 in cols else (31, 119, 180))]:
        dr.ellipse([lx, 26, lx + 22, 48], fill=col)
        dr.text((lx + 30, 24), lab, fill=(30, 30, 30), font=font)
        lx += 150

    canvas.save(args.out)
    print(f"wrote {args.out} ({canvas.width}x{canvas.height}, {n} spheres "
          f"r={args.radius} nm, {len(panels)} views)")


if __name__ == "__main__":
    main()
