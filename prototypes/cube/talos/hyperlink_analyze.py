#!/usr/bin/env python3
"""Score the hyper-linked octa42m_x routing and its oxDNA runs against octa42m.

octa42m_x keeps the octa42m particles (scaffold + 3,696 paired staple nts)
but renumbers them and re-routes the staple backbones, so the CNDO -> min.top
sequence matching used by talos_analyze.py no longer applies.  This script
reads hyperlink_routing.json (written by hyperlink_staples.py), which carries
the dNode -> particle mapping and the helix lattice, plus the parent octa42m
design (for the inter-helix neighbour pair list), and reports for any conf:

  * Watson-Crick occupancy of the 3,696 designed pairs;
  * rigid-aligned dNode centroid RMSD (mean / max, nm, graph-unwrapped);
  * extent, Rg, and FENE backbone-bond violations (> 0.85 nm);
  * inter-helix neighbour distances, on exactly the dNode pair set that
    bundle_cohesion.py uses, so the numbers compare with octa42m;
  * mid-edge cross-section spacing: for each of the 12 six-helix edges, the
    nearest-neighbour distance between the six duplex base-pair centroids at
    the middle base pair of each helix.

Usage:
  hyperlink_analyze.py --design networks/octa42m --x networks/octa42m_x \
      --top networks/octa42m_x/min.top --conf networks/octa42m_x/min.dat \
      --label min [--traj ... --out-prefix ...]
"""
import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bundle_cohesion as BC
import talos_trajectory as TT

NM = 0.85
HB_LO, HB_HI = 0.276908, 0.783775
FENE_LIMIT_NM = 0.85
EDGE_CUTOFF_NM = 2.7


def read_conf(path, n):
    lines = Path(path).read_text().splitlines()
    hdr = 3 if lines[2].startswith("E =") else 2
    box = float(lines[1].split("=")[1].split()[0])
    rows = np.array([[float(x) for x in l.split()[:9]]
                     for l in lines[hdr:hdr + n]])
    assert len(rows) == n, f"{path}: expected {n} rows, got {len(rows)}"
    return rows[:, :3], rows[:, 3:6], box


def helix_nodes(routing):
    nodes = defaultdict(list)
    for k in range(len(routing["helix_of"])):
        nodes[int(routing["helix_of"][k])].append(k)
    out = {}
    for h, ks in nodes.items():
        out[h] = sorted(ks, key=lambda k: routing["pos_of"][k])
    return out


def edge_partition(routing, helix_of, dnode_nm):
    """Group the 72 duplexes into the 12 six-helix edges of the octahedron.

    The 6 vertices are found by farthest-point sampling of the dNode cloud;
    each helix is assigned to the vertex pair whose edge midpoint is closest
    to its own middle base pair (proximity alone cannot separate the edges:
    neighbouring edges touch at the mitered vertices).
    """
    verts = [int(np.argmax(np.linalg.norm(dnode_nm - dnode_nm.mean(0),
                                          axis=1)))]
    for _ in range(5):
        d = np.min([np.linalg.norm(dnode_nm - dnode_nm[v], axis=1)
                    for v in verts], axis=0)
        verts.append(int(np.argmax(d)))
    pairs = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    groups = defaultdict(list)
    for h, ks in routing["hnodes"].items():
        mid = dnode_nm[ks[len(ks) // 2]]
        best = min(pairs, key=lambda ij: np.linalg.norm(
            mid - 0.5 * (dnode_nm[verts[ij[0]]] + dnode_nm[verts[ij[1]]])))
        groups[best].append(h)
    return [sorted(v) for v in groups.values()]


def load_context(design_dir, x_dir):
    """Everything the scorer needs, from the parent design and octa42m_x."""
    design_dir, x_dir = Path(design_dir), Path(x_dir)
    routing = json.loads((x_dir / "hyperlink_routing.json").read_text())
    base = str(sorted((design_dir / "sources").glob("*_16_CNDO.cndo"))[0]
               ).removesuffix("_16_CNDO.cndo")
    _, dnode, idnt, chains, _, _, _ = BC.map_design(base,
                                                    design_dir / "min.top")
    dnode_nm = np.asarray(dnode) / 10.0
    routing["dnode_nm"] = dnode_nm
    routing["id_pairs"] = np.asarray(routing["id_pairs"], dtype=int)
    routing["pairs"] = routing["id_pairs"]
    routing["helix_of"] = np.asarray(routing["helix_of"], dtype=int)
    routing["pos_of"] = np.asarray(routing["pos_of"], dtype=int)
    routing["interhelix"] = BC.interhelix_pairs(dnode, idnt, chains)
    routing["hnodes"] = helix_nodes(routing)
    routing["edges"] = edge_partition(routing, routing["helix_of"], dnode_nm)
    return routing

def parent_context(design_dir):
    """Scoring context for the parent design itself (apples-to-apples)."""
    design_dir = Path(design_dir)
    import hyperlink_staples as HS
    d = HS.load_design(design_dir)
    hp, helix_of, pos_of = HS.helix_lattice(
        d["dnode_nm"], d["scaf_nt"], d["n3"], d["strand"],
        d["scaf_strand"])
    base = d["base"]
    _, dnode, idnt, chains, _, _, _ = BC.map_design(base,
                                                    design_dir / "min.top")
    routing = {"dnode_nm": d["dnode_nm"],
               "id_pairs": np.asarray(d["id_pairs"], dtype=int),
               "pairs": np.asarray(d["id_pairs"], dtype=int),
               "helix_of": helix_of, "pos_of": pos_of,
               "interhelix": BC.interhelix_pairs(dnode, idnt, chains)}
    routing["hnodes"] = helix_nodes(routing)
    routing["edges"] = edge_partition(routing, helix_of, d["dnode_nm"])
    return routing


def frame_scores(routing, top, conf_path, label):
    strand, bases, n3, n5 = top
    n = len(bases)
    pos, a1, box = read_conf(conf_path, n)
    pairs = routing["pairs"]
    up = TT.unwrap(pos, n3, n5, box, pairs)
    bs = up + 0.4 * a1
    d = bs[pairs[:, 0]] - bs[pairs[:, 1]]
    d -= box * np.round(d / box)
    dist = np.linalg.norm(d, axis=1)
    ok = (dist > HB_LO) & (dist < HB_HI)
    # base-pair centroids: plain positions for the dNode RMSD (comparable to
    # talos_trajectory.py), base sites for the bundle diagnostics (comparable
    # to bundle_cohesion.py)
    cen = 0.5 * (up[pairs[:, 0]] + up[pairs[:, 1]])
    cen_bs = 0.5 * (bs[pairs[:, 0]] + bs[pairs[:, 1]])
    cen_ref = routing["dnode_nm"] / NM
    cen_ref = cen_ref - cen_ref.mean(0)
    P = cen - cen.mean(0)
    U, S, Vt = np.linalg.svd(P.T @ cen_ref)
    sign = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, sign]) @ U.T
    per = np.linalg.norm(P @ R.T - cen_ref, axis=1) * NM
    ext = (up.max(0) - up.min(0)) * NM
    pp = np.unique(pairs.ravel())
    ext_paired = (up[pp].max(0) - up[pp].min(0)) * NM
    rg = np.sqrt(((up - up.mean(0)) ** 2).sum(1).mean()) * NM
    bb = up - 0.4 * a1
    bonds = np.where(n3 >= 0)[0]
    bd = np.linalg.norm(bb[bonds] - bb[n3[bonds]], axis=1) * NM
    ni, nj = routing["interhelix"]
    ih = np.linalg.norm(cen_bs[ni] - cen_bs[nj], axis=1) * NM
    cross = []
    for edge in routing["edges"]:
        mids = []
        for h in edge:
            hp = routing["hnodes"][h]
            k = hp[len(hp) // 2]
            mids.append(cen_bs[k])
        mids = np.array(mids)
        dm = np.linalg.norm(mids[:, None, :] - mids[None, :, :], axis=2)
        np.fill_diagonal(dm, np.inf)
        cross.append(float(dm.min(1).mean()) * NM)
    return {
        "frame": label,
        "particles": n,
        "designed_pairs": int(len(pairs)),
        "occupancy_pct": round(100.0 * float(ok.mean()), 3),
        "broken_pairs": int((~ok).sum()),
        "rmsd_mean_nm": round(float(per.mean()), 3),
        "rmsd_max_nm": round(float(per.max()), 3),
        "extent_nm": [round(float(x), 2) for x in ext],
        "extent_paired_nm": [round(float(x), 2) for x in ext_paired],
        "rg_nm": round(float(rg), 3),
        "fene_gt_085nm": int((bd > FENE_LIMIT_NM).sum()),
        "fene_max_nm": round(float(bd.max()), 3),
        "interhelix_pairs": int(len(ni)),
        "interhelix_mean_nm": round(float(ih.mean()), 3),
        "interhelix_median_nm": round(float(np.median(ih)), 3),
        "interhelix_pct_gt35": round(100.0 * float((ih > 3.5).mean()), 2),
        "interhelix_pct_gt40": round(100.0 * float((ih > 4.0).mean()), 2),
        "cross_section_mean_nm": round(float(np.mean(cross)), 3),
        "cross_section_min_nm": round(float(np.min(cross)), 3),
        "cross_section_max_nm": round(float(np.max(cross)), 3),
        "cross_section_edges_nm": [round(c, 3) for c in cross],
    }


def score_trajectory(routing, top, traj, out_prefix):
    strand, bases, n3, n5 = top
    n = len(bases)
    cen_ref = routing["dnode_nm"] / NM
    cen_ref = cen_ref - cen_ref.mean(0)
    rows = []
    for t, pos, a1, box in TT.read_frames(traj, n):
        occ, mean, mx, ext, rg = TT.frame_metrics(
            pos, a1, routing["pairs"], routing["pairs"], cen_ref, box, n3, n5)
        rows.append([t, occ * 100, mean, mx, *ext, rg])
    print(f"trajectory frames: {len(rows)}")
    with open(out_prefix + ".csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["t", "occupancy_pct", "rmsd_mean_nm", "rmsd_max_nm",
                    "ext_x", "ext_y", "ext_z", "rg_nm"])
        w.writerows(rows)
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
    fig.suptitle("octa42m_x (hyper-linked staples) — 300 K dynamics")
    fig.savefig(out_prefix + ".png", dpi=130)
    print(f"wrote {out_prefix}.csv and {out_prefix}.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", default=str(HERE / "networks/octa42m"))
    ap.add_argument("--x", default=str(HERE / "networks/octa42m_x"))
    ap.add_argument("--top", required=True)
    ap.add_argument("--conf", required=True)
    ap.add_argument("--label", default="conf")
    ap.add_argument("--energy-file", default=None)
    ap.add_argument("--json-out", default=None)
    ap.add_argument("--parent-only", action="store_true",
                    help="score the parent octa42m design itself with the "
                         "same code (paired-nt extent, cross-section)")
    ap.add_argument("--traj", default=None)
    ap.add_argument("--out-prefix", default=None)
    args = ap.parse_args()

    routing = (parent_context(args.design) if args.parent_only
               else load_context(args.design, args.x))
    top = BC.read_top(args.top)
    rec = frame_scores(routing, top, args.conf, args.label)
    if args.energy_file:
        per_nt = float(Path(args.energy_file).read_text().splitlines()[-1]
                       .split()[1])
        rec["potential_per_nt"] = round(per_nt, 5)
        rec["potential_total"] = round(per_nt * len(top[1]), 1)
    print(json.dumps(rec, indent=2))
    if args.json_out:
        Path(args.json_out).write_text(json.dumps(rec, indent=2) + "\n")
    if args.traj:
        score_trajectory(routing, top, args.traj, args.out_prefix)


if __name__ == "__main__":
    main()
