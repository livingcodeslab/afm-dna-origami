#!/usr/bin/env python3
"""Analyze the simulated folding of the sharp triangle (oxDNA output).

Checks how many of the 7,152 designed scaffold-staple base pairs are intact
using the oxDNA hydrogen-bond geometry criterion: base site = pos + 0.4*a1,
pair intact when the base-site distance is in (HYDR_RCLOW, HYDR_RCHIGH) =
(0.277, 0.784) oxDNA units (1 unit = 0.85 nm), and renders the projected
outline (PCA plane) for comparison with the expected ~127-nm triangle.

Usage:
  .venv/bin/python analyze_folding.py [conf_or_trajectory] [--out NAME]
"""
import sys
from pathlib import Path

import numpy as np

SIMDIR = Path(__file__).parent / "simulations" / "triangle"
OXDNA_UNIT_NM = 0.85
POS_BASE = 0.4
HYDR_RCLOW, HYDR_RCHIGH = 0.276908, 0.783775
SCAFFOLD_NT = 7249


def read_pairs(path=SIMDIR / "designed_pairs.txt"):
    return np.loadtxt(path, dtype=int) - 1


def read_top(path=SIMDIR / "sharp_triangle.top"):
    strand = []
    with open(path) as fh:
        fh.readline()
        for line in fh:
            strand.append(int(line.split()[0]))
    return np.array(strand)


def read_confs(path):
    """Yield (step, pos Nx3, a1 Nx3) per configuration."""
    step, pos, a1 = None, [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith("t ="):
                if step is not None and pos:
                    yield step, np.array(pos), np.array(a1)
                step = line.split("=")[1].strip()
                pos, a1 = [], []
            else:
                f = line.split()
                if len(f) >= 6:
                    pos.append([float(x) for x in f[0:3]])
                    a1.append([float(x) for x in f[3:6]])
    if pos:
        yield step, np.array(pos), np.array(a1)


def intact_mask(pos, a1, pairs):
    bs = pos + POS_BASE * a1
    d = np.linalg.norm(bs[pairs[:, 0]] - bs[pairs[:, 1]], axis=1)
    return (d > HYDR_RCLOW) & (d < HYDR_RCHIGH)


def outline_plot(pos, strand, out_png):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    p = pos - pos.mean(axis=0)
    _, _, Vt = np.linalg.svd(p, full_matrices=False)
    xy = p @ Vt[:2].T * OXDNA_UNIT_NM
    fig, ax = plt.subplots(figsize=(7, 7), constrained_layout=True)
    m = strand == 1
    ax.scatter(xy[m, 0], xy[m, 1], s=0.7, c="#d62728", lw=0, label="scaffold (M13)")
    ax.scatter(xy[~m, 0], xy[~m, 1], s=0.7, c="#1f77b4", lw=0, label="staples")
    ax.set_aspect("equal")
    ax.set_xlabel("nm")
    ax.set_ylabel("nm")
    w, h = xy.max(0) - xy.min(0)
    ax.set_title(f"simulated folding: projected outline ({w:.0f} x {h:.0f} nm)")
    ax.legend(markerscale=8, loc="upper right")
    fig.savefig(out_png, dpi=150)
    return w, h


def main():
    conf = sys.argv[1] if len(sys.argv) > 1 else str(SIMDIR / "last_conf.dat")
    pairs = read_pairs()
    strand = read_top()
    fracs, steps = [], []
    last = None
    for step, pos, a1 in read_confs(conf):
        fracs.append(intact_mask(pos, a1, pairs).mean())
        steps.append(step)
        last = (step, pos, a1)
    if last is None:
        sys.exit(f"no configurations found in {conf}")
    step, pos, a1 = last
    mask = intact_mask(pos, a1, pairs)
    png = str(SIMDIR / "folding_outline.png")
    w, h = outline_plot(pos, strand, png)
    print(f"conf: {conf}; frames: {len(fracs)}; last step: {step}")
    print(f"designed pairs intact (last frame): {mask.sum()}/{len(pairs)} ({100*mask.mean():.1f}%)")
    if len(fracs) > 1:
        print(f"occupancy over trajectory: min {min(fracs)*100:.1f}% mean {np.mean(fracs)*100:.1f}% max {max(fracs)*100:.1f}%")
    print(f"projected outline: {w:.0f} x {h:.0f} nm")
    print(f"outline image: simulations/triangle/folding_outline.png")
    # per-staple summary: fraction of each staple's pairs intact
    stap_of = {}
    off = SCAFFOLD_NT
    counts = np.zeros(208)
    totals = np.zeros(208)
    # staple id for pair index t (0-based base id >= SCAFFOLD_NT)
    # recompute boundaries from strand array
    strand = read_top()
    bounds = []
    cur = strand[SCAFFOLD_NT]
    start = SCAFFOLD_NT
    for i in range(SCAFFOLD_NT, len(strand)):
        if strand[i] != cur:
            bounds.append((cur, start, i))
            cur = strand[i]
            start = i
    bounds.append((cur, start, len(strand)))
    for s, t in pairs:
        if t >= SCAFFOLD_NT:
            sid = strand[t]
            totals[sid - 2] += 1
            counts[sid - 2] += mask[np.where((pairs[:, 0] == s) & (pairs[:, 1] == t))[0][0]] if False else 0
    # simpler: map each pair index to staple id
    sid_of_pair = []
    for s, t in pairs:
        sid_of_pair.append(strand[t] - 2 if t >= SCAFFOLD_NT else -1)
    sid_of_pair = np.array(sid_of_pair)
    for sid in range(207):
        m = sid_of_pair == sid
        if m.sum():
            totals[sid] = m.sum()
            counts[sid] = mask[m].sum()
    worst = np.argsort(counts / np.maximum(totals, 1))[:5]
    print("least-bound staples (id: bound/total):",
          [f"2DST-{i+1:03d}: {int(counts[i])}/{int(totals[i])}" for i in worst if totals[i] > 0])


if __name__ == "__main__":
    main()
