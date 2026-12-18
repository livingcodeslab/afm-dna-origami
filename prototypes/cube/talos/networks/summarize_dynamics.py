#!/usr/bin/env python3
"""Plot 100k-step shape-fidelity comparison for cube/truss iterations.

Reads each design's dynamics_100k.csv (t, occupancy, rmsd_mean, rmsd_max,
ext_x, ext_y, ext_z, rg) and writes dynamics_compare.png.

Usage: ./summarize_dynamics.py
"""
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
# label, csv, color, design (min) mean extent in nm
SPECS = [
    ("D1 cube (12 edges)", ROOT / "D1" / "dynamics_100k.csv", "#555555", 25.61),
    ("domino211 flat (20)", HERE / "domino211" / "dynamics_100k.csv", "#1f77b4", 32.86),
    ("domino211m mitered", HERE / "domino211m" / "dynamics_100k.csv", "#2ca02c", 35.94),
    ("tetra42 (6 edges)", HERE / "tetra42" / "dynamics_100k.csv", "#ff7f0e", 22.14),
    ("tetra42m mitered", HERE / "tetra42m" / "dynamics_100k.csv", "#ffbb78", 30.03),
    ("octa42 (12 edges)", HERE / "octa42" / "dynamics_100k.csv", "#9467bd", 29.86),
    ("octa42m mitered", HERE / "octa42m" / "dynamics_100k.csv", "#c5b0d5", 42.04),
    ("tricube42 braced (18)", HERE / "tricube42" / "dynamics_100k.csv", "#d62728", 26.47),
    ("tricube42m mitered", HERE / "tricube42m" / "dynamics_100k.csv", "#ff9896", 36.05),
    ("cube111m mitered", HERE / "cube111m" / "dynamics_100k.csv", "#8c564b", 28.28),
]


def load(csv):
    d = np.genfromtxt(csv, delimiter=",", names=True)
    return d


def main():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axs = plt.subplots(1, 2, figsize=(12, 5), constrained_layout=True)
    for label, csv, col, ext0 in SPECS:
        if not csv.exists():
            continue
        d = load(csv)
        t = d["t"] / 1e6
        axs[0].plot(t, d["rmsd_mean_nm"], "o-", color=col, label=label)
        ext = (d["ext_x"] + d["ext_y"] + d["ext_z"]) / (3.0 * ext0)
        axs[1].plot(t, ext, "o-", color=col, label=label)
    axs[0].set_xlabel("steps (millions)")
    axs[0].set_ylabel("rigid dNode RMSD (nm, mean)")
    axs[0].set_title("shape error vs design")
    axs[0].grid(alpha=0.3)
    axs[0].legend(fontsize=8)
    axs[1].axhline(1.0, color="k", lw=0.8, ls="--")
    axs[1].set_xlabel("steps (millions)")
    axs[1].set_ylabel("mean extent / design extent")
    axs[1].set_title("box growth (relative)")
    axs[1].grid(alpha=0.3)
    fig.suptitle("300 K oxDNA1 dynamics of TALOS wireframes (first 100k steps)")
    out = HERE / "dynamics_compare.png"
    fig.savefig(out, dpi=140)
    print("wrote", out)


if __name__ == "__main__":
    main()
