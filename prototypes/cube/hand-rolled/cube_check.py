#!/usr/bin/env python3
"""Numerically verify an exported cube against its design.

For each edge and each vertex, map the design's scaffold domains to
oxDNA base indices, measure the edge axes and vertex positions in a
folded configuration, and compare with the intended cube geometry.
Also report designed-pair hydrogen-bond occupancy.

Usage: .venv/bin/python cube_check.py <cube_dir> <cube.sc> <conf>
"""
import sys
from pathlib import Path

import numpy as np
import scadnano as sc

NM = 0.85
EDGES = [
    (0, 1), (0, 2), (0, 4),
    (7, 6), (7, 5), (7, 3),
    (1, 3), (1, 5),
    (2, 3), (2, 6),
    (4, 5), (4, 6),
]
VERT = np.array([((i & 4) >> 2, (i & 2) >> 1, i & 1) for i in range(8)], dtype=float)


def load(conf):
    d = None
    simdir, conf = Path(sys.argv[1]), sys.argv[3]
    d = sc.Design.from_scadnano_file(sys.argv[2])
    scaf = next(s for s in d.strands if s.is_scaffold)
    top = (simdir / f"{Path(sys.argv[2]).stem}.top").read_text().splitlines()
    n = int(top[0].split()[0])
    lines = (simdir / conf).read_text().splitlines()
    hdr = 3 if lines[2].startswith("E =") else 2
    pos = np.array([[float(x) for x in l.split()[0:3]] for l in lines[hdr:hdr + n]])
    # scaffold base indices: domains are in top order
    base0 = {}
    o = 1
    for st in d.strands:
        for dm in st.domains:
            if isinstance(dm, sc.Domain):
                base0[id(dm)] = o
                o += dm.end - dm.start - len(dm.deletions)
            else:
                o += dm.length
    return d, scaf, pos, base0, n


def domain_indices(dm, base0, bases, at_end):
    """top-file indices of the terminal `bases` bases at one edge end."""
    start = base0[id(dm)] - 1
    length = dm.end - dm.start - len(dm.deletions)
    offs = list(range(length - bases, length)) if at_end else list(range(0, bases))
    idx = []
    for o in offs:
        idx.append(start + (o if dm.forward else length - 1 - o))
    return idx


def main():
    d, scaf, pos, base0, n = load(Path(sys.argv[3]))
    scaf_domains = [dm for st in d.strands if st.is_scaffold for dm in st.domains]
    size_guess = None
    # size from mean edge length in the design
    lens = []
    for e, (a, b) in enumerate(EDGES):
        lens.append(abs(VERT[b][2] - VERT[a][2]) + abs(VERT[b][1] - VERT[a][1])
                     + abs(VERT[b][0] - VERT[a][0]))
    # all edges same length in this design; infer from .sc composition
    bpe = None
    for dm in scaf.domains:
        bpe = dm.end - dm.start
        break
    L = bpe * 0.34
    print(f"edge length from design: {L:.1f} nm ({bpe} bases)")

    # intended vertex coordinates
    V = VERT * L

    # measured edge axes: average scaffold bases near each end per edge
    measured_v = {v: [] for v in range(8)}
    for e, (va, vb) in enumerate(EDGES):
        for v, side in ((va, 0), (vb, 1)):
            pts = []
            for dm in scaf_domains:
                if dm.helix // 6 != e:
                    continue
                idx = domain_indices(dm, base0, 3, at_end=(side == 1))
                pts.extend(pos[idx] * NM)
            c = np.mean(pts, axis=0)
            measured_v[v].append(c)
    errs = []
    measured_pts = []
    for v in range(8):
        measured_v[v] = np.mean(measured_v[v], axis=0)
        measured_pts.append(measured_v[v])
    measured_pts = np.array(measured_pts)
    P = measured_pts - measured_pts.mean(0)
    Q = V - V.mean(0)
    H = P.T @ Q
    U_, S_, Vt_ = np.linalg.svd(H)
    d_ = np.sign(np.linalg.det(Vt_.T @ U_.T))
    R_ = Vt_.T @ np.diag([1, 1, d_]) @ U_.T
    aligned = measured_pts @ R_.T + (V.mean(0) - measured_pts.mean(0) @ R_.T)
    for v in range(8):
        err = np.linalg.norm(aligned[v] - V[v])
        errs.append(err)
        print(f"vertex {v}: measured {np.round(aligned[v],1)} intended {np.round(V[v],1)} "
              f"error {err:.1f} nm")
    print(f"mean vertex error (rigid-aligned): {np.mean(errs):.2f} nm, "
          f"max {np.max(errs):.2f} nm")

    # occupancy
    pairs = np.loadtxt(Path(sys.argv[1]) / "designed_pairs.txt", dtype=int) - 1
    # positions may be Multi-particle with 3 header lines only; a1 needed
    lines = (Path(sys.argv[1]) / sys.argv[3]).read_text().splitlines()
    hdr = 3 if lines[2].startswith("E =") else 2
    a1 = np.array([[float(x) for x in l.split()[3:6]] for l in lines[hdr:hdr + n]])
    bs = pos + 0.4 * a1
    d = np.linalg.norm(bs[pairs[:, 0]] - bs[pairs[:, 1]], axis=1)
    occ = ((d > 0.277) & (d < 0.784)).mean()
    print(f"designed-pair occupancy: {100*occ:.1f}% ({int(occ*len(pairs))}/{len(pairs)})")


if __name__ == "__main__":
    main()
