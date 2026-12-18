#!/usr/bin/env python3
"""Per-frame metrics for a TALOS network oxDNA trajectory.

For every frame reports:
  - Watson-Crick occupancy of all CNDO-designed pairs
  - rigid-aligned CNDO dNode centroid RMSD (mean / max, nm)
  - structure extent (nm) and radius of gyration (nm)

Usage:
  talos_trajectory.py <cndo_base> <top> <trajectory> <out_prefix>
Writes <out_prefix>.csv and <out_prefix>.png (metrics vs time).
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import talos_analyze as TA

NM = 0.85


def prepare(base, top_path):
    top, dnode, idnt, chains = TA.read_cndo(base)
    rows = TA.read_csv(base + "_17_sequence.csv")
    bases, tx_chains = TA.read_tacox_top(top_path)
    tlines = Path(top_path).read_text().splitlines()[1:]
    n3 = np.array([int(l.split()[2]) for l in tlines if l.strip()])
    n5 = np.array([int(l.split()[3]) for l in tlines if l.strip()])
    seq_to_row = {r[6]: i for i, r in enumerate(rows)}
    tx_chain_row = []
    tx_chain_rev = []
    for ch in tx_chains:
        s = "".join(bases[i] for i in ch)
        rev = False
        if s not in seq_to_row:
            s = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            rev = True
        assert s in seq_to_row
        tx_chain_row.append(seq_to_row[s])
        tx_chain_rev.append(rev)
    tid_for_tx = {}
    for tx_ci, ch in enumerate(tx_chains):
        cndo_chain = chains[tx_chain_row[tx_ci]]
        if tx_chain_rev[tx_ci]:
            cndo_chain = list(reversed(cndo_chain))
        for j, tx_idx in enumerate(ch):
            tid_for_tx[tx_idx] = cndo_chain[j]
    tx_for_tid = {v: k for k, v in tid_for_tx.items()}
    pairs = []
    for tid, rec in top.items():
        other = rec["across"]
        if other > tid:
            pairs.append((tx_for_tid[tid], tx_for_tid[other]))
    pairs = np.array(pairs, dtype=int)
    id_pairs = np.array([[tx_for_tid[a], tx_for_tid[b]] for _, a, b in idnt], dtype=int)
    cen_ref = np.array([dnode[i - 1] / 8.5 for i in range(1, len(dnode) + 1)])
    cen_ref = cen_ref - cen_ref.mean(0)
    return top, pairs, id_pairs, cen_ref, len(bases), n3, n5


def read_frames(path, n):
    with open(path) as fh:
        lines = fh.read().splitlines()
    i = 0
    while i < len(lines):
        if lines[i].startswith("t ="):
            t = float(lines[i].split("=")[1])
            j = i + 1
            while j < len(lines) and not lines[j].startswith("t ="):
                j += 1
            block = lines[i:j]
            hdr = 0
            while hdr < len(block) and not block[hdr].strip()[:1].isdigit() and \
                    not block[hdr].lstrip().startswith("-"):
                hdr += 1
            rows = block[hdr:hdr + n]
            box = 120.0
            for h in block[:3]:
                if h.startswith("b ="):
                    box = float(h.split()[2])
            if len(rows) == n:
                arr = np.array([[float(x) for x in r.split()[:9]] for r in rows])
                yield t, arr[:, :3], arr[:, 3:6], box
            i = j
        else:
            i += 1


def unwrap(pos, n3, n5, box, pairs):
    from collections import deque
    n = len(pos)
    adj = {}
    for i in range(n):
        for j in (n3[i], n5[i]):
            if j >= 0:
                adj.setdefault(i, []).append(int(j))
                adj.setdefault(int(j), []).append(i)
    for a, b in pairs:
        adj.setdefault(int(a), []).append(int(b))
        adj.setdefault(int(b), []).append(int(a))
    up = pos.copy()
    seen = np.zeros(n, bool)
    for st in range(n):
        if seen[st]:
            continue
        seen[st] = True
        q = deque([st])
        while q:
            i = q.popleft()
            for j in adj.get(i, []):
                if not seen[j]:
                    d = pos[j] - pos[i]
                    d -= box * np.round(d / box)
                    up[j] = up[i] + d
                    seen[j] = True
                    q.append(j)
    return up


def frame_metrics(pos, a1, pairs, id_pairs, cen_ref, box, n3=None, n5=None):
    if n3 is not None:
        pos = unwrap(pos, n3, n5, box, pairs)
    bs = pos + 0.4 * a1
    d = bs[pairs[:, 0]] - bs[pairs[:, 1]]
    d -= box * np.round(d / box)
    dist = np.linalg.norm(d, axis=1)
    occ = float(((dist > 0.276908) & (dist < 0.783775)).mean())
    cen = 0.5 * (pos[id_pairs[:, 0]] + pos[id_pairs[:, 1]])
    cen = cen - cen.mean(0)
    P = cen
    Q = cen_ref
    H = P.T @ Q
    U, S, Vt = np.linalg.svd(H)
    sign = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, sign]) @ U.T
    per = np.linalg.norm(P @ R.T - Q, axis=1) * NM
    ext = (pos.max(0) - pos.min(0)) * NM
    rg = np.sqrt(((pos - pos.mean(0)) ** 2).sum(1).mean()) * NM
    return occ, per.mean(), per.max(), ext, rg


def main(base, top, traj, out_prefix):
    topo, pairs, id_pairs, cen_ref, n, n3, n5 = prepare(base, top)
    rows = []
    for t, pos, a1, box in read_frames(traj, n):
        occ, mean, mx, ext, rg = frame_metrics(pos, a1, pairs, id_pairs, cen_ref, box, n3, n5)
        rows.append([t, occ * 100, mean, mx, *ext, rg])
    print(f"frames: {len(rows)}")
    with open(out_prefix + ".csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["t", "occupancy_pct", "rmsd_mean_nm", "rmsd_max_nm",
                    "ext_x", "ext_y", "ext_z", "rg_nm"])
        w.writerows(rows)
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        arr = np.array(rows)
        tt = arr[:, 0] / 1e6
        fig, axs = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
        axs[0, 0].plot(tt, arr[:, 1], "o-")
        axs[0, 0].set_ylabel("designed pair occupancy (%)")
        axs[0, 1].plot(tt, arr[:, 2], "o-", label="mean")
        axs[0, 1].plot(tt, arr[:, 3], "s--", label="max")
        axs[0, 1].set_ylabel("CNDO dNode RMSD (nm)")
        axs[0, 1].legend()
        for k, lab in enumerate(["x", "y", "z"]):
            axs[1, 0].plot(tt, arr[:, 4 + k], "o-", label=lab)
        axs[1, 0].set_ylabel("extent (nm)")
        axs[1, 0].legend()
        axs[1, 1].plot(tt, arr[:, 7], "o-")
        axs[1, 1].set_ylabel("Rg (nm)")
        for ax in axs.ravel():
            ax.set_xlabel("steps (millions)")
            ax.grid(alpha=0.3)
        fig.suptitle(Path(base).name + " — dynamics metrics")
        fig.savefig(out_prefix + ".png", dpi=130)
        print(f"wrote {out_prefix}.csv and {out_prefix}.png")
    except Exception as e:
        print("plot failed:", e)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
