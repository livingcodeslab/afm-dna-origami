#!/usr/bin/env python3
"""Readable ball-and-stick renders of oxDNA configurations.

A small software renderer (numpy projection + PIL painter) with depth cueing,
shaded atoms, thick bonds, orthographic multi-view panels, scale bars, and an
optional zoom window. Designed so the picture can be interpreted directly:
scaffold = warm red, staples = blue.

Usage:
  render_vis.py CONF TOP OUT.png [options]

Options:
  --pairs FILE       designed-pairs text file (used to unwrap PBC)
  --views LIST       comma list from iso,iso2,front,side,top,top_dn
                     or az,el pairs like 35,25
  --width N          per-panel width  (default 1300)
  --height N         per-panel height (default 1300)
  --atom PX          atom radius in px (default 6)
  --bond PX          bond width in px  (default 3.5)
  --zoom SPEC        x,y,z,r in nm (center + half-width) to show a sub-volume
  --title TEXT       figure title (default basename of conf)
  --color MODE       strand (default): scaffold red, staples blue
                     chain: color every strand with a distinct hue
  --min-size         keep full structure bounding box in view (default auto)
  --no-unwrap        skip PBC unwrapping
  --dpi-scale        supersampling factor (default 2)
"""
import argparse
import colorsys
import math
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

NM = 0.85
COMP3 = {"A": "ADE", "T": "THY", "C": "CYT", "G": "GUA"}


def read_top(path):
    """Return (strand_ids 0-based, bases, n3, n5)."""
    strand, bases, n3, n5 = [], [], [], []
    with open(path) as fh:
        fh.readline()
        for line in fh:
            f = line.split()
            strand.append(int(f[0]))
            bases.append(f[1])
            n3.append(int(f[2]))
            n5.append(int(f[3]))
    s = np.array(strand)
    return s, bases, np.array(n3), np.array(n5)


def read_conf(path):
    lines = open(path).read().splitlines()
    hdr = 2
    if lines[2].startswith("E ="):
        hdr = 3
    n = sum(1 for l in lines[hdr:] if l.strip() and not l.startswith("t ="))
    pos = np.empty((n, 3))
    a1 = np.empty((n, 3))
    k = 0
    for l in lines[hdr:]:
        if not l.strip() or l.startswith("t ="):
            continue
        f = l.split()
        pos[k] = [float(x) for x in f[0:3]]
        a1[k] = [float(x) for x in f[3:6]]
        k += 1
    return pos[:k] * NM, a1[:k], k


def unwrap(pos, strand, n5, n3, box, pairs_file=None):
    """PBC-unwrap by walking the backbone/pair graph (BFS)."""
    n = len(pos)
    adj = {}
    for i in range(n):
        if n5[i] >= 0:
            adj.setdefault(i, []).append(n5[i])
            adj.setdefault(n5[i], []).append(i)
        if n3[i] >= 0:
            adj.setdefault(i, []).append(n3[i])
            adj.setdefault(n3[i], []).append(i)
    if pairs_file and Path(pairs_file).exists():
        prs = np.loadtxt(pairs_file, dtype=int)
        if prs.ndim == 1:
            prs = prs[None, :]
        for a, b in prs - 1:
            adj.setdefault(a, []).append(b)
            adj.setdefault(b, []).append(a)
    up = pos.copy()
    visited = np.zeros(n, bool)
    starts = list(range(n))
    # prefer the scaffold (strand 1) as the anchor
    scaf = np.where(strand == strand.min())[0]
    if len(scaf):
        starts = [int(scaf[0])] + [i for i in range(n) if i != scaf[0]]
    from collections import deque
    for st in starts:
        if visited[st]:
            continue
        visited[st] = True
        q = deque([st])
        while q:
            i = q.popleft()
            for j in adj.get(i, []):
                if not visited[j]:
                    d = pos[j] - pos[i]
                    d -= box * np.round(d / box)
                    up[j] = up[i] + d
                    visited[j] = True
                    q.append(j)
    return up


def backbone_bonds(strand, n5, n3):
    bonds = []
    n = len(strand)
    for i in range(n):
        for j in (n5[i], n3[i]):
            if j >= 0 and i < j:
                bonds.append((i, j))
    return np.array(bonds, dtype=int)


def view_basis(az, el):
    az, el = math.radians(az), math.radians(el)
    v = np.array([math.cos(el) * math.cos(az), math.cos(el) * math.sin(az), math.sin(el)])
    right = np.array([-math.sin(az), math.cos(az), 0.0])
    if np.linalg.norm(right) < 1e-9:
        right = np.array([1.0, 0.0, 0.0])
    right /= np.linalg.norm(right)
    up = np.cross(v, right)
    return v, right, up


VIEWS = {
    "iso": (38, 28),
    "iso2": (128, 28),
    "iso3": (218, -18),
    "front": (0, 0),
    "side": (90, 0),
    "top": (0, 89.9),
    "top_dn": (0, -89.9),
    "back": (180, 0),
}


def shade(col, f):
    r, g, b = col
    return (max(0, min(255, int(r * f))), max(0, min(255, int(g * f))), max(0, min(255, int(b * f))))


def strand_colors(strand, mode):
    n_str = int(strand.max())
    scaf_id = int(strand.min())
    cols = {}
    if mode == "strand":
        cols[scaf_id] = (214, 39, 40)
        for s in range(int(strand.min()), n_str + 1):
            if s != scaf_id:
                cols[s] = (31, 119, 180)
    else:
        for s in range(int(strand.min()), n_str + 1):
            if s == scaf_id:
                cols[s] = (214, 39, 40)
                continue
            h = (s * 0.61803398875) % 1.0
            r, g, b = colorsys.hsv_to_rgb(h, 0.62, 0.86)
            cols[s] = (int(r * 255), int(g * 255), int(b * 255))
    return cols


def render_panel(pos, bonds, strand, cols, az, el, width, height, atom_px, bond_px,
                 zoom=None, ss=2, bg=(252, 252, 250)):
    v, right, up = view_basis(az, el)
    sx = pos @ right
    sy = -(pos @ up)
    depth = pos @ v

    if zoom is not None:
        rad = zoom[1]
        c = np.asarray(zoom[0], float)
        cx = float(c @ right)
        cy = float(-(c @ up))
        x0, x1 = cx - rad, cx + rad
        y0, y1 = cy - rad, cy + rad
    else:
        pad = 0.04 * max(sx.max() - sx.min(), sy.max() - sy.min())
        x0, x1 = sx.min() - pad, sx.max() + pad
        y0, y1 = sy.min() - pad, sy.max() + pad
    W, H = width * ss, height * ss
    span = max(x1 - x0, y1 - y0)
    if zoom is None:
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    s = min(W, H) / span

    def to_px(x, y):
        return (W / 2 + (x - cx) * s, H / 2 + (y - cy) * s)

    keep = np.ones(len(pos), bool)
    if zoom is not None:
        p0 = pos - np.asarray(zoom[0])
        keep = np.abs(p0 @ right) < zoom[1]
        keep &= np.abs(p0 @ up) < zoom[1]
        keep &= np.abs(p0 @ v) < zoom[1] * 2.0
    vis_idx = np.where(keep)[0]

    prims = []
    dmin = depth[keep].min() if keep.any() else 0.0
    dmax = depth[keep].max() if keep.any() else 1.0
    if dmax <= dmin:
        dmax = dmin + 1.0

    def fog(d):
        t = (d - dmin) / (dmax - dmin)
        return 0.50 + 0.50 * t

    atom_r = atom_px * ss
    bond_w = max(1, int(round(bond_px * ss)))
    for i in vis_idx:
        x, y = to_px(sx[i], sy[i])
        prims.append((depth[i], 1, x, y, atom_r, cols.get(int(strand[i]), (128, 128, 128)), fog(depth[i])))
    for a, b in bonds:
        if not (keep[a] and keep[b]):
            continue
        xa, ya = to_px(sx[a], sy[a])
        xb, yb = to_px(sx[b], sy[b])
        col = cols.get(int(strand[a]), (128, 128, 128))
        dm = 0.5 * (depth[a] + depth[b])
        prims.append((dm, 0, xa, ya, xb, yb, bond_w, col, fog(dm)))
    prims.sort(key=lambda t: t[0])

    img = Image.new("RGB", (W, H), bg)
    dr = ImageDraw.Draw(img)
    for pr in prims:
        if pr[1] == 0:
            _, _, xa, ya, xb, yb, w, col, ff = pr
            c = shade(col, ff * 0.82)
            dr.line([(xa, ya), (xb, yb)], fill=c, width=w)
            rr = w / 2
            dr.ellipse([xa - rr, ya - rr, xa + rr, ya + rr], fill=c)
            dr.ellipse([xb - rr, yb - rr, xb + rr, yb + rr], fill=c)
        else:
            _, _, x, y, r, col, ff = pr
            c = shade(col, ff)
            dr.ellipse([x - r, y - r, x + r, y + r], fill=c, outline=shade(col, ff * 0.55))
            hl = shade(col, min(1.0, ff * 1.35 + 0.15))
            rr = r * 0.42
            dr.ellipse([x - r * 0.42 - rr, y - r * 0.42 - rr, x - r * 0.42 + rr, y - r * 0.42 + rr], fill=hl)
    img = img.resize((width, height), Image.LANCZOS)
    return img, s, (cx, cy)


def draw_label(img, text, xy=(18, 14), size=26):
    dr = ImageDraw.Draw(img)
    try:
        font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", size)
    except Exception:
        font = ImageFont.load_default()
    bbox = dr.textbbox((0, 0), text, font=font)
    pad = 6
    dr.rectangle([xy[0] - pad, xy[1] - pad, xy[0] + bbox[2] + pad, xy[1] + bbox[3] + pad], fill=(255, 255, 255))
    dr.text(xy, text, fill=(20, 20, 20), font=font)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("conf")
    ap.add_argument("top")
    ap.add_argument("out")
    ap.add_argument("--pairs", default=None)
    ap.add_argument("--views", default="iso,front,top,side")
    ap.add_argument("--width", type=int, default=1300)
    ap.add_argument("--height", type=int, default=1300)
    ap.add_argument("--atom", type=float, default=6.0)
    ap.add_argument("--bond", type=float, default=3.5)
    ap.add_argument("--zoom", default=None)
    ap.add_argument("--title", default=None)
    ap.add_argument("--color", default="strand")
    ap.add_argument("--no-unwrap", action="store_true")
    ap.add_argument("--ss", type=int, default=2)
    args = ap.parse_args()

    strand, bases, n3, n5 = read_top(args.top)
    pos, a1, n = read_conf(args.conf)
    box = None
    for l in open(args.conf).read().splitlines()[:3]:
        if l.startswith("b ="):
            box = float(l.split()[2])
    if box and not args.no_unwrap:
        pos = unwrap(pos, strand, n5, n3, box, args.pairs)
    pos = pos - pos.mean(0)
    bonds = backbone_bonds(strand, n5, n3)
    cols = strand_colors(strand, args.color)
    zoom = None
    if args.zoom:
        parts = [float(x) for x in args.zoom.split(",")]
        zoom = (np.array(parts[:3]), parts[3])

    vlist = []
    for v in args.views.split(","):
        v = v.strip()
        if not v:
            continue
        if v in VIEWS:
            az, el = VIEWS[v]
            vlist.append((v, az, el))
        elif "," in v:
            az, el = [float(x) for x in v.split(",")]
            vlist.append((f"az{az:.0f} el{el:.0f}", az, el))
    if not vlist:
        vlist = [("iso", 38, 28)]

    panels = []
    for name, az, el in vlist:
        img, s, _ = render_panel(pos, bonds, strand, cols, az, el,
                                 args.width, args.height, args.atom, args.bond,
                                 zoom=zoom, ss=args.ss)
        draw_label(img, name)
        panels.append(img)

    ncol = 2 if len(panels) > 1 else 1
    nrow = (len(panels) + ncol - 1) // ncol
    head = 64 if args.title or True else 0
    W = ncol * args.width
    H = nrow * args.height + head
    canvas = Image.new("RGB", (W, H), (255, 255, 255))
    for k, img in enumerate(panels):
        r, c = divmod(k, ncol)
        canvas.paste(img, (c * args.width, head + r * args.height))
    title = args.title or Path(args.conf).name
    draw_label(canvas, title, (18, 14), size=30)
    # legend
    dr = ImageDraw.Draw(canvas)
    try:
        font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 22)
    except Exception:
        font = ImageFont.load_default()
    lx = W - 640
    for j, (lab, col) in enumerate([("scaffold", cols[int(strand.min())]),
                                    ("staples", cols[2] if 2 in cols else (31, 119, 180))]):
        yy = 16 + j * 28
        dr.ellipse([lx, yy, lx + 20, yy + 20], fill=col)
        dr.text((lx + 28, yy - 1), lab, fill=(30, 30, 30), font=font)
    # close-up inset: zoom on a corner of the structure (10 nm box)
    if args.zoom is None:
        # pick an extremity as the corner: extreme in +x+y+z
        idx = int(np.argmax(pos[:, 0] + pos[:, 1] + pos[:, 2]))
        c0 = pos[idx]
        zimg, _, _ = render_panel(pos, bonds, strand, cols, 38, 28,
                                  args.width, args.height, args.atom * 2.2, args.bond * 2.0,
                                  zoom=(c0, 9.0), ss=args.ss)
        draw_label(zimg, "corner close-up (18 nm box)")
        # paste into bottom-right of first panel
        w2, h2 = zimg.width // 2, zimg.height // 2
        zimg = zimg.resize((w2, h2), Image.LANCZOS)
        canvas.paste(zimg, (W - w2 - 10, H - h2 - 10))

    canvas.save(args.out)
    print(f"wrote {args.out} ({canvas.width}x{canvas.height}, {n} atoms, {len(bonds)} bonds)")


if __name__ == "__main__":
    main()
