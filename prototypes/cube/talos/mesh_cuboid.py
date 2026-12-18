#!/usr/bin/env python3
"""Generate a TALOS-compatible PLY for a cuboid subdivided into unit cubes.

A cuboid a x b x c (in edge units) built as a hollow surface wireframe: the
surface is subdivided into unit squares (a*b on top/bottom, a*c front/back,
b*c left/right).  Its 1-skeleton is exactly the edge network of a a*b*c
lattice of cubes sharing faces; the outer surface grid is what TALOS routes.

Usage: mesh_cuboid.py A B C out.ply

Examples:
  1 1 1 -> 8 vertices, 12 edges, 6 faces  (single cube, same graph as TALOS's)
  2 1 1 -> 12 vertices, 20 edges, 10 faces (two cubes sharing a face; ~4.8 kb scaffold)
  2 2 1 -> 18 vertices, 32 edges, 16 faces (four cubes; ~7.7 kb scaffold)
  2 2 2 -> 26 vertices, 48 edges, 24 faces (eight cubes; ~11.6 kb scaffold)
"""
import sys
from itertools import product


def make_ply(a, b, c, path):
    verts = []
    for i, j, k in product(range(a + 1), range(b + 1), range(c + 1)):
        interior = (0 < i < a) and (0 < j < b) and (0 < k < c)
        if not interior:
            verts.append((i, j, k))
    idx = {v: n for n, v in enumerate(verts)}
    center = (a / 2, b / 2, c / 2)

    quads = []
    # z faces
    for i in range(a):
        for j in range(b):
            quads.append([(i, j, 0), (i + 1, j, 0), (i + 1, j + 1, 0), (i, j + 1, 0)])
            quads.append([(i, j, c), (i, j + 1, c), (i + 1, j + 1, c), (i + 1, j, c)])
    # y faces
    for i in range(a):
        for k in range(c):
            quads.append([(i, 0, k), (i, 0, k + 1), (i + 1, 0, k + 1), (i + 1, 0, k)])
            quads.append([(i, b, k), (i + 1, b, k), (i + 1, b, k + 1), (i, b, k + 1)])
    # x faces
    for j in range(b):
        for k in range(c):
            quads.append([(0, j, k), (0, j + 1, k), (0, j + 1, k + 1), (0, j, k + 1)])
            quads.append([(a, j, k), (a, j, k + 1), (a, j + 1, k + 1), (a, j + 1, k)])

    # orient every quad outward
    import numpy as np
    oriented = []
    for q in quads:
        p0, p1, p2 = np.array(q[0], float), np.array(q[1], float), np.array(q[2], float)
        n = np.cross(p1 - p0, p2 - p0)
        cen = np.mean(np.array(q, float), axis=0) - np.array(center)
        if np.dot(n, cen) < 0:
            q = q[::-1]
        oriented.append(q)

    # deduplicate faces (should not happen) and check every edge shared by 2 faces
    from collections import Counter
    ec = Counter()
    for q in oriented:
        for n in range(4):
            e = (*q[n], *q[(n + 1) % 4])
            # normalize edge direction
            e = tuple(sorted((e[:3], e[3:])))
            ec[e] += 1
    bad = [e for e, cnt in ec.items() if cnt != 2]
    if bad:
        raise SystemExit(f"non-manifold edges: {len(bad)} e.g. {bad[:3]}")

    scale = 1.0 / max(a, b, c)
    with open(path, "w") as fh:
        fh.write("ply\nformat ascii 1.0\n")
        fh.write(f"element vertex {len(verts)}\n")
        fh.write("property float32 x\nproperty float32 y\nproperty float32 z\n")
        fh.write(f"element face {len(oriented)}\n")
        fh.write("property list uint8 int32 vertex_indices\nend_header\n")
        for v in verts:
            fh.write(f"{v[0]*scale:.6f} {v[1]*scale:.6f} {v[2]*scale:.6f}\n")
        for q in oriented:
            fh.write(f"4 {idx[q[0]]} {idx[q[1]]} {idx[q[2]]} {idx[q[3]]}\n")
    print(f"{path}: {len(verts)} vertices, {len(oriented)} faces, {len(ec)} edges")


if __name__ == "__main__":
    a, b, c = (int(x) for x in sys.argv[1:4])
    make_ply(a, b, c, sys.argv[4])
