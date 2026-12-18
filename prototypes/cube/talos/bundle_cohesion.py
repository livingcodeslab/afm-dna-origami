#!/usr/bin/env python3
"""Diagnose 6HB bundle cohesion (edge delamination) in a TALOS network.

Tests whether a network that looks "broken into separate chains" at 300 K
has suffered covalent/backbone failure or whether the six-helix-bundle (6HB)
edges have merely peeled apart laterally ("delaminated") while staying one
covalently continuous object.  Reports, for a design directory:

  * scaffold/staples counts and designed-pair occupancy / broken-pair count
    at the minimized frame and the final frame (default t100k.dat);
  * inter-helix neighbor distances: CNDO dNode pairs whose base-pair nts are
    on different helices (no same-chain nt within +/-12 positions), with
    design dNode distance 1.4-3.2 nm, measured between base-pair centroids
    (base site pos + 0.4*a1, graph-unwrapped) at min and the final frame;
  * FENE backbone-bond violations (backbone site pos - 0.4*a1, bond distance
    > 0.85 nm) in c.dat, min.dat and the final frame when those files exist.

Usage:
  bundle_cohesion.py DESIGN_DIR [DESIGN_DIR ...] [--conf PATH]
      [--csv FILE] [--out-prefix PREFIX]

With a single DESIGN_DIR, --out-prefix writes <prefix>.csv.  With --csv FILE
the rows for all DESIGN_DIRs are written to one CSV.
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import talos_analyze as TA
import talos_trajectory as TT

NM_PER_UNIT = 0.85          # oxDNA length unit -> nm
BASE_OFFSET = 0.4           # base site = pos + 0.4 * a1
BACKBONE_OFFSET = -0.4      # backbone site = pos - 0.4 * a1
FENE_LIMIT_NM = 0.85        # 1.0 oxDNA length unit
HB_LO, HB_HI = 0.276908, 0.783775   # oxDNA units
NEIGHBOR_MIN_NM, NEIGHBOR_MAX_NM = 1.4, 3.2
SAME_HELIX_WINDOW = 12      # +/- positions along a CNDO chain

FIELDS = [
    "design", "scaffold_nt", "n_staples", "designed_pairs",
    "occupancy_min_pct", "broken_min", "occupancy_relax_pct", "broken_relax",
    "interhelix_pairs", "interhelix_min_mean_nm", "interhelix_min_median_nm",
    "interhelix_relax_mean_nm", "interhelix_relax_median_nm",
    "interhelix_delta_nm",
    "interhelix_min_pct_gt35", "interhelix_relax_pct_gt35",
    "interhelix_min_pct_gt40", "interhelix_relax_pct_gt40",
    "fene_c_count", "fene_c_max_nm", "fene_min_count", "fene_min_max_nm",
    "fene_relax_count", "fene_relax_max_nm", "relax_conf",
]


def read_top(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[0].split()[0])
    strand, bases, n3, n5 = [], [], [], []
    for line in lines[1:]:
        if not line.strip():
            continue
        p = line.split()
        strand.append(int(p[0]))
        bases.append(p[1])
        n3.append(int(p[2]))
        n5.append(int(p[3]))
    assert len(strand) == n, f"{path}: expected {n} nts, got {len(strand)}"
    return np.array(strand), bases, np.array(n3), np.array(n5)


def read_conf(path, n):
    lines = Path(path).read_text().splitlines()
    hdr = 3 if lines[2].startswith("E =") else 2
    box = float(lines[1].split("=")[1].split()[0])
    rows = np.array([[float(x) for x in l.split()[:9]]
                     for l in lines[hdr:hdr + n]])
    assert len(rows) == n, f"{path}: expected {n} rows, got {len(rows)}"
    return rows[:, :3], rows[:, 3:6], box


def map_design(base, top_path):
    """Reproduce talos_analyze's CNDO -> tacoxDNA index mapping."""
    top, dnode, idnt, chains = TA.read_cndo(base)
    rows = TA.read_csv(base + "_17_sequence.csv")
    bases, tx_chains = TA.read_tacox_top(top_path)
    chain_seq = ["".join(top[t]["seq"] for t in ch) for ch in chains]
    assert chain_seq == [r[6] for r in rows]

    seq_to_row = {r[6]: i for i, r in enumerate(rows)}
    assert len(seq_to_row) == len(rows)
    tid_for_tx = {}
    for ch in tx_chains:
        s = "".join(bases[i] for i in ch)
        rev = False
        if s not in seq_to_row:
            s = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            rev = True
        assert s in seq_to_row, "no sequence match"
        cndo_chain = chains[seq_to_row[s]]
        if rev:
            cndo_chain = list(reversed(cndo_chain))
        assert len(cndo_chain) == len(ch)
        for j, tx_idx in enumerate(ch):
            tid_for_tx[tx_idx] = cndo_chain[j]
    tx_for_tid = {v: k for k, v in tid_for_tx.items()}
    assert len(tx_for_tid) == len(top)

    pairs = []
    for tid, rec in top.items():
        other = rec["across"]
        if other > tid:
            pairs.append((tx_for_tid[tid], tx_for_tid[other]))
    pairs = np.array(pairs, dtype=int)
    assert all(idnt[k][0] == k + 1 for k in range(len(idnt)))
    id_pairs = np.array([[tx_for_tid[a], tx_for_tid[b]] for _, a, b in idnt],
                        dtype=int)
    return top, dnode, idnt, chains, tx_for_tid, pairs, id_pairs


def interhelix_pairs(dnode, idnt, chains):
    """dNode pairs across different helices with design separation 1.4-3.2 nm."""
    nt_chain = {}
    for ci, ch in enumerate(chains):
        for pos, tid in enumerate(ch):
            nt_chain[tid] = (ci, pos)
    n = len(idnt)
    a = np.array([nt_chain[r[1]] for r in idnt])
    b = np.array([nt_chain[r[2]] for r in idnt])
    i, j = np.triu_indices(n, 1)
    same = np.zeros(len(i), bool)
    for x, y in ((a, a), (a, b), (b, a), (b, b)):
        same |= (x[i, 0] == y[j, 0]) & \
                (np.abs(x[i, 1] - y[j, 1]) <= SAME_HELIX_WINDOW)
    design_nm = np.linalg.norm(dnode[i] - dnode[j], axis=1) / 10.0
    keep = (~same) & (design_nm >= NEIGHBOR_MIN_NM) & \
        (design_nm <= NEIGHBOR_MAX_NM)
    return i[keep], j[keep]


def fene_stats(up, a1, n3):
    bb = up + BACKBONE_OFFSET * a1
    bonds = np.where(n3 >= 0)[0]
    dist = np.linalg.norm(bb[bonds] - bb[n3[bonds]], axis=1) * NM_PER_UNIT
    return int((dist > FENE_LIMIT_NM).sum()), float(dist.max())


def occupancy(bs, pairs):
    d = np.linalg.norm(bs[pairs[:, 0]] - bs[pairs[:, 1]], axis=1)
    ok = (d > HB_LO) & (d < HB_HI)
    return float(ok.mean()), int((~ok).sum())


def analyze(design_dir, relax_conf=None):
    design_dir = Path(design_dir)
    cndo_files = sorted((design_dir / "sources").glob("*_16_CNDO.cndo"))
    assert len(cndo_files) == 1, f"{design_dir}: expected one CNDO file"
    base = str(cndo_files[0]).removesuffix("_16_CNDO.cndo")
    top_path = design_dir / "min.top"
    strand, _, n3, n5 = read_top(top_path)
    n = len(strand)
    ids, counts = np.unique(strand, return_counts=True)
    scaffold_nt = int(counts.max())
    n_staples = len(ids) - 1

    _, dnode, idnt, chains, tx_for_tid, pairs, id_pairs = map_design(
        base, top_path)
    pairs_file = design_dir / "talos_designed_pairs.txt"
    if pairs_file.exists():
        file_pairs = np.loadtxt(pairs_file, dtype=int)
        if file_pairs.ndim == 1:
            file_pairs = file_pairs[None, :]
        file_pairs = file_pairs - 1
        assert set(map(tuple, file_pairs)) == set(map(tuple, pairs)), \
            f"{pairs_file} does not match the CNDO designed pairs"

    # min frame: required; final (300 K) frame
    min_path = design_dir / "min.dat"
    if relax_conf is None:
        cand = design_dir / "t100k.dat"
        relax_path = cand if cand.exists() else min_path
    else:
        relax_path = Path(relax_conf)
        if not relax_path.is_absolute():
            relax_path = design_dir / relax_path
    frames = {"min": min_path, "relax": relax_path}
    for name in ("c.dat",):
        if (design_dir / name).exists():
            frames["c"] = design_dir / name

    unwrapped = {}
    for label in ("c", "min", "relax"):
        if label not in frames:
            continue
        pos, a1, box = read_conf(frames[label], n)
        up = TT.unwrap(pos, n3, n5, box, pairs)
        bs = up + BASE_OFFSET * a1
        cen = 0.5 * (bs[id_pairs[:, 0]] + bs[id_pairs[:, 1]])
        unwrapped[label] = (pos, a1, up, bs, cen)

    ni, nj = interhelix_pairs(dnode, idnt, chains)
    rec = {
        "design": design_dir.name,
        "scaffold_nt": scaffold_nt,
        "n_staples": n_staples,
        "designed_pairs": len(pairs),
        "interhelix_pairs": len(ni),
        "relax_conf": relax_path.name,
    }
    for label in ("min", "relax"):
        _, _, up, bs, cen = unwrapped[label]
        occ, broken = occupancy(bs, pairs)
        dist = np.linalg.norm(cen[ni] - cen[nj], axis=1) * NM_PER_UNIT
        rec[f"occupancy_{label}_pct"] = 100.0 * occ
        rec[f"broken_{label}"] = broken
        rec[f"interhelix_{label}_mean_nm"] = float(dist.mean())
        rec[f"interhelix_{label}_median_nm"] = float(np.median(dist))
        rec[f"interhelix_{label}_pct_gt35"] = 100.0 * float((dist > 3.5).mean())
        rec[f"interhelix_{label}_pct_gt40"] = 100.0 * float((dist > 4.0).mean())
    rec["interhelix_delta_nm"] = (rec["interhelix_relax_mean_nm"] -
                                  rec["interhelix_min_mean_nm"])
    for label in ("c", "min", "relax"):
        if label in unwrapped:
            _, a1, up, _, _ = unwrapped[label]
            cnt, mx = fene_stats(up, a1, n3)
            rec[f"fene_{label}_count"] = cnt
            rec[f"fene_{label}_max_nm"] = mx
        else:
            rec[f"fene_{label}_count"] = None
            rec[f"fene_{label}_max_nm"] = None

    print(f"{rec['design']}: {scaffold_nt} nt scaffold, {n_staples} staples; "
          f"{len(pairs)} designed pairs, occupancy min "
          f"{rec['occupancy_min_pct']:.2f}% ({rec['broken_min']} broken), "
          f"{rec['relax_conf']} {rec['occupancy_relax_pct']:.2f}% "
          f"({rec['broken_relax']} broken)")
    print(f"  inter-helix neighbors ({len(ni)}): mean "
          f"{rec['interhelix_min_mean_nm']:.2f} -> "
          f"{rec['interhelix_relax_mean_nm']:.2f} nm "
          f"({rec['interhelix_delta_nm']:+.2f}), median "
          f"{rec['interhelix_min_median_nm']:.2f} -> "
          f"{rec['interhelix_relax_median_nm']:.2f}; "
          f">3.5 nm {rec['interhelix_min_pct_gt35']:.1f}% -> "
          f"{rec['interhelix_relax_pct_gt35']:.1f}%; "
          f">4.0 nm {rec['interhelix_min_pct_gt40']:.1f}% -> "
          f"{rec['interhelix_relax_pct_gt40']:.1f}%")
    parts = []
    for label in ("c", "min", "relax"):
        if rec[f"fene_{label}_count"] is not None:
            parts.append(f"{label} {rec[f'fene_{label}_count']} "
                         f"(max {rec[f'fene_{label}_max_nm']:.2f} nm)")
    print(f"  FENE backbone bonds >0.85 nm: " + ", ".join(parts))
    return rec


def write_csv(path, records):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        writer.writeheader()
        for rec in records:
            row = {}
            for k in FIELDS:
                v = rec.get(k)
                if isinstance(v, float):
                    row[k] = f"{v:.3f}"
                elif v is None:
                    row[k] = ""
                else:
                    row[k] = v
            writer.writerow(row)
    print(f"wrote {path}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("design_dir", nargs="+")
    ap.add_argument("--conf", default=None,
                    help="final frame conf (default: t100k.dat or min.dat)")
    ap.add_argument("--csv", default=None, help="combined output CSV")
    ap.add_argument("--out-prefix", default=None,
                    help="single-design output prefix (<prefix>.csv)")
    args = ap.parse_args()

    records = [analyze(d, args.conf) for d in args.design_dir]
    if args.csv:
        write_csv(args.csv, records)
    if args.out_prefix:
        assert len(records) == 1, "--out-prefix needs a single design dir"
        write_csv(args.out_prefix + ".csv", records)
    if not args.csv and not args.out_prefix:
        pass  # report-only


if __name__ == "__main__":
    main()
