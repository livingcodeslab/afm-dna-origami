#!/usr/bin/env python3
"""Generate a TALOS-compatible PLY for an arbitrary polycube (voxel) shape.

A polycube is a face-connected set of unit cubes on a cubic lattice.  The
script emits the boundary surface mesh, subdivided into unit squares; its
1-skeleton is the cube-edge wireframe that TALOS routes with 6-helix-bundle
edges.

Inputs (choose one):
  --preset NAME             L3, corner4, T4, stair4, L5, slab6, ring8
  --voxels "x,y,z;x,y,z;..."  voxel coordinates (integers)
  --file PATH               .json: {"voxels": [[x,y,z], ...]}
                            .txt: one "x y z" per line (# comments allowed)

Usage:
  mesh_polycube.py OUT.ply --preset corner4
  mesh_polycube.py OUT.ply --voxels "0,0,0;1,0,0;0,1,0"
"""
import argparse
import json
from collections import Counter, deque
from itertools import product
from pathlib import Path

import numpy as np

# Unit face corner offsets, ordered so the right-hand normal points outward.
FACE_DIRS = {
    (1, 0, 0): [(1, 0, 0), (1, 1, 0), (1, 1, 1), (1, 0, 1)],
    (-1, 0, 0): [(0, 0, 0), (0, 0, 1), (0, 1, 1), (0, 1, 0)],
    (0, 1, 0): [(0, 1, 0), (0, 1, 1), (1, 1, 1), (1, 1, 0)],
    (0, -1, 0): [(0, 0, 0), (1, 0, 0), (1, 0, 1), (0, 0, 1)],
    (0, 0, 1): [(0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)],
    (0, 0, -1): [(0, 0, 0), (0, 1, 0), (1, 1, 0), (1, 0, 0)],
}

PRESETS = {
    # planar L: three cubes in a 2x2 minus one corner
    "L3": [(0, 0, 0), (1, 0, 0), (0, 1, 0)],
    # 3D corner: central cube plus one cube on +x, +y, +z
    "corner4": [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)],
    # planar T: three in a row plus one on the middle
    "T4": [(0, 0, 0), (1, 0, 0), (2, 0, 0), (1, 1, 0)],
    # staircase: 4 cubes stepping up in x/z
    "stair4": [(0, 0, 0), (1, 0, 0), (1, 0, 1), (2, 0, 1)],
    # 5 cubes: 3D corner plus an extension on +x
    "L5": [(0, 0, 0), (1, 0, 0), (2, 0, 0), (0, 1, 0), (0, 0, 1)],
    # 6-cube solid 3x2 slab
    "slab6": [(x, y, 0) for x in range(3) for y in range(2)],
    # 8-cube planar ring (3x3 minus center): genus 1
    "ring8": [(x, y, 0) for x in range(3) for y in range(3) if not (x == 1 and y == 1)],
}


def check_connected(voxels):
    vset = set(voxels)
    start = next(iter(vset))
    seen = {start}
    q = deque([start])
    while q:
        x, y, z = q.popleft()
        for dx, dy, dz in FACE_DIRS:
            n = (x + dx, y + dy, z + dz)
            if n in vset and n not in seen:
                seen.add(n)
                q.append(n)
    return len(seen) == len(vset)


def boundary_faces(voxels):
    vset = set(voxels)
    faces = []
    for x, y, z in voxels:
        for d, corners in FACE_DIRS.items():
            nb = (x + d[0], y + d[1], z + d[2])
            if nb in vset:
                continue
            faces.append([ (x + c[0], y + c[1], z + c[2]) for c in corners ])
    return faces


def check_manifold(faces):
    ec = Counter()
    for f in faces:
        for i in range(4):
            a, b = f[i], f[(i + 1) % 4]
            ec[tuple(sorted((a, b)))] += 1
    bad_edges = {e: n for e, n in ec.items() if n != 2}
    verts = sorted({v for f in faces for v in f})
    e = len(ec)
    f = len(faces)
    v = len(verts)
    euler = v - e + f
    return bad_edges, {"V": v, "E": e, "F": f, "euler": euler}


def write_ply(voxels, path):
    vset = set(voxels)
    if not check_connected(vset):
        raise SystemExit("voxel set is not face-connected")
    faces = boundary_faces(vset)
    bad, stats = check_manifold(faces)
    if bad:
        raise SystemExit(f"non-manifold boundary ({len(bad)} edges, e.g. {list(bad)[:3]})")
    verts = sorted({v for f in faces for v in f})
    idx = {v: i for i, v in enumerate(verts)}
    # center the coordinates at 0 and scale to roughly unit edge (TALOS rescales)
    arr = np.array(verts, float)
    arr = arr - arr.mean(0)
    with open(path, "w") as fh:
        fh.write("ply\nformat ascii 1.0\n")
        fh.write(f"element vertex {len(verts)}\n")
        fh.write("property float32 x\nproperty float32 y\nproperty float32 z\n")
        fh.write(f"element face {len(faces)}\n")
        fh.write("property list uint8 int32 vertex_indices\nend_header\n")
        for p in arr:
            fh.write(f"{p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")
        for f in faces:
            fh.write("4 " + " ".join(str(idx[v]) for v in f) + "\n")
    est = int(round(stats['E'] * 260))
    if est <= 7249:
        scaf_hint = "fits M13"
    elif est <= 8064:
        scaf_hint = "fits p8064"
    else:
        scaf_hint = "needs >8.1 kb scaffold"
    print(f"{path}: {len(vset)} cubes, V={stats['V']}, E={stats['E']}, "
          f"F={stats['F']}, Euler={stats['euler']}; "
          f"rough TALOS scaffold estimate ~{est} nt ({scaf_hint})")
    return stats


def parse_voxels(spec):
    out = []
    for part in spec.replace(";", " ").split():
        x, y, z = (int(v) for v in part.split(","))
        out.append((x, y, z))
    return out


def load_file(path):
    p = Path(path)
    text = p.read_text()
    if p.suffix.lower() == ".json":
        data = json.loads(text)
        return [tuple(v) for v in data["voxels"]]
    vox = []
    for line in text.splitlines():
        line = line.split("#")[0].strip()
        if not line:
            continue
        x, y, z = (int(v) for v in line.replace(",", " ").split())
        vox.append((x, y, z))
    return vox


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--preset", choices=sorted(PRESETS))
    ap.add_argument("--voxels", default=None)
    ap.add_argument("--file", default=None)
    args = ap.parse_args()
    if args.preset:
        vox = PRESETS[args.preset]
    elif args.voxels:
        vox = parse_voxels(args.voxels)
    elif args.file:
        vox = load_file(args.file)
    else:
        ap.error("give --preset, --voxels, or --file")
    write_ply(vox, args.out)


if __name__ == "__main__":
    main()
