#!/usr/bin/env python3
"""Export an oxDNA configuration to PDB (one CA pseudo-atom per nucleotide,
one chain per strand) for interactive viewing in ChimeraX/PyMOL/oxView, and
render 3D scatter views with matplotlib.

Usage: .venv/bin/python render3d.py <conf.dat> <top.top> <out_prefix>
"""
import sys
from pathlib import Path

import numpy as np

NM = 0.85
COMP3 = {"A": "ADE", "T": "THY", "C": "CYT", "G": "GUA"}


def read_top(path):
    strand = []
    bases = []
    with open(path) as fh:
        fh.readline()
        for line in fh:
            f = line.split()
            strand.append(int(f[0]))
            bases.append(f[1])
    return np.array(strand), bases


def read_conf(path):
    lines = open(path).read().splitlines()
    hdr = 2
    if lines[2].startswith("E ="):
        hdr = 3
    n = len(lines) - hdr
    pos = np.empty((n, 3))
    a1 = np.empty((n, 3))
    for i, l in enumerate(lines[hdr:hdr + n]):
        f = l.split()
        pos[i] = [float(x) for x in f[0:3]]
        a1[i] = [float(x) for x in f[3:6]]
    return pos * NM, a1, n


def to_pdb(top, conf, out):
    strand, bases = read_top(top)
    pos, a1, n = read_conf(conf)
    with open(out, "w") as fh:
        k = 0
        for i in range(n):
            if i > 0 and strand[i] != strand[i - 1]:
                k += 1
            x, y, z = pos[i]
            fh.write(f"ATOM  {i+1:5d}  CA  {COMP3.get(bases[i], 'UNK')} A{k+1:4d}    "
                     f"{x*10:8.3f}{y*10:8.3f}{z*10:8.3f}  1.00  0.00           C\n")
        fh.write("TER\nEND\n")
    print(f"wrote {out} ({n} atoms, {k+1} chains)")


def render(path, conf, out_png, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    strand, _ = read_top(path)
    pos, a1, n = read_conf(conf)
    # unwrap across PBC via backbone + designed-pair chaining if pairs file exists
    pairs_file = Path(conf).parent / "designed_pairs.txt"
    box = None
    for l in open(conf).read().splitlines()[:3]:
        if l.startswith("b ="):
            box = float(l.split()[2])
    if box:
        from collections import deque
        adj = {}
        for i in range(n - 1):
            if strand[i] == strand[i + 1]:
                adj.setdefault(i, []).append(i + 1)
                adj.setdefault(i + 1, []).append(i)
        if strand[n - 1] == strand[0]:
            adj.setdefault(n - 1, []).append(0)
            adj.setdefault(0, []).append(n - 1)
        if pairs_file.exists():
            prs = np.loadtxt(pairs_file, dtype=int) - 1
            for a, b in prs:
                adj.setdefault(a, []).append(b)
                adj.setdefault(b, []).append(a)
        up = pos.copy()
        visited = np.zeros(n, bool)
        q = deque([0]); visited[0] = True
        while q:
            i = q.popleft()
            for j in adj.get(i, []):
                if not visited[j]:
                    up[j] = up[i] + (pos[j] - pos[i]) - box * np.round((pos[j] - pos[i]) / box)
                    visited[j] = True
                    q.append(j)
        pos = up
    pos = pos - pos.mean(0)
    fig = plt.figure(figsize=(10, 8), constrained_layout=True)
    ax = fig.add_subplot(111, projection="3d")
    m = strand == min(strand)  # scaffold is strand 1 in oxDNA top
    ax.scatter(pos[m, 0], pos[m, 1], pos[m, 2], s=1, c="#d62728", lw=0, label="scaffold")
    ax.scatter(pos[~m, 0], pos[~m, 1], pos[~m, 2], s=1, c="#1f77b4", lw=0, label="staples")
    ax.set_box_aspect((1, 1, 1))
    ax.set_xlabel("nm"); ax.set_ylabel("nm"); ax.set_zlabel("nm")
    ax.set_title(title)
    ax.legend(markerscale=8)
    fig.savefig(out_png, dpi=130)
    print(f"wrote {out_png}")


if __name__ == "__main__":
    conf, top, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
    to_pdb(top, conf, prefix + ".pdb")
    render(top, conf, prefix + "_3d.png", Path(conf).name)
