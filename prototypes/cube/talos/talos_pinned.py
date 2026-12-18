#!/usr/bin/env python3
"""Pinned-corner MD diagnostic for TALOS networks (diagnostic, NOT validation).

Free MD after Kabsch alignment is the shape-fidelity acceptance gate.  Trapping
the vertex nucleotides removes the vertex hinge modes and therefore makes the
global RMSD look artificially low; this tool only exists to localise compliance
(how much flexibility is vertex hinge motion vs. edge deformation) or as a
surface-adsorption proxy.  Do not report pinned RMSD as a stability metric.

  prepare  select dNodes within --radius-nm of each design vertex (farthest-point
           sampling of the CNDO dNode cloud), map them to oxDNA nt particles via
           the CNDO id_nt table, and write an oxDNA external-forces file pinning
           those particles harmonically to their positions in the minimized conf.
  analyze  score a trajectory with the pinned-corner decomposition: global
           dNode RMSD, interior-of-edge RMSD after an interior-only Kabsch fit,
           vertex-neighborhood RMSD under that same fit, trap hold displacement,
           occupancy, extent and Rg.  Optionally write a final-frame JSON summary
           and compare against a free final conf.

Stiffness units: oxDNA energy/length^2.  At T=300K (kBT = 0.1 simulation units)
and length unit 0.8518 nm, 1 unit = 57.1 pN/nm.  stiff=50 gives a per-particle
3D RMS thermal excursion sqrt(3*0.1/50)*0.8518 = 0.066 nm.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
import sys
sys.path.insert(0, str(HERE))
import talos_trajectory as TT

NM = TT.NM
KT_300K = 0.1  # oxDNA simulation units (300 K = 0.1)
LENGTH_NM = 0.8518
STIFF_PN_PER_NM = 48.626 / LENGTH_NM  # (10 kBT / 0.8518 nm) / 0.8518 nm


def read_pinning(path):
    data = json.loads(Path(path).read_text())
    vertex_dnodes = np.array(sorted({i for vs in data["vertex_dnodes"] for i in vs}), dtype=int)
    trapped = np.array([p for p, *_ in data["trap_targets"]], dtype=int)
    targets = np.array([[x, y, z] for _, x, y, z in data["trap_targets"]], dtype=float)
    return data, vertex_dnodes, trapped, targets


def find_vertices(cen_ref, n_vertices):
    """Farthest-point sampling of the design dNode cloud, one point per vertex."""
    P = cen_ref - cen_ref.mean(0)
    sel = [int(np.argmax(np.linalg.norm(P, axis=1)))]
    while len(sel) < n_vertices:
        d = np.min([np.linalg.norm(P - P[s], axis=1) for s in sel], axis=0)
        sel.append(int(np.argmax(d)))
    return sel


def prepare(base, top, conf, outdir, radius_nm, stiff, n_vertices):
    topo, pairs, id_pairs, cen_ref, n, n3, n5 = TT.prepare(base, top)
    frames = list(TT.read_frames(conf, n))
    assert frames, f"no configuration frame in {conf}"
    _, pos, a1, box = frames[-1]
    P = cen_ref - cen_ref.mean(0)
    vertices = find_vertices(cen_ref, n_vertices)
    v_node_sets = []
    for v in vertices:
        dist_nm = np.linalg.norm(P - P[v], axis=1) * NM
        ids = np.where(dist_nm < radius_nm)[0]
        if len(ids) == 0:
            raise SystemExit(f"no dNodes within {radius_nm} nm of vertex {v}")
        v_node_sets.append([int(x) for x in ids])
    all_v = sorted({i for vs in v_node_sets for i in vs})
    trapped = sorted({int(p) for d in all_v for p in id_pairs[d]})
    targets = [[int(p), float(pos[p, 0]), float(pos[p, 1]), float(pos[p, 2])] for p in trapped]

    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    lines = [
        "# DIAGNOSTIC ONLY: harmonic corner traps for pinned-corner MD.",
        "# Not a shape-fidelity/stability acceptance metric; free MD is the gate.",
        "# oxDNA MovingTrap format (rate=0, dir unused nonzero); stiffness in",
        "# oxDNA energy/length^2 (1 unit = %.1f pN/nm)." % STIFF_PN_PER_NM,
        "",
    ]
    for p, x, y, z in targets:
        lines += [
            "{",
            "type = trap",
            f"particle = {p}",
            f"stiff = {stiff:g}",
            f"pos0 = {x:.6f},{y:.6f},{z:.6f}",
            "rate = 0.",
            "dir = 0.,0.,1.",
            "}",
            "",
        ]
    force_file = out / "external_forces_pinned.txt"
    force_file.write_text("\n".join(lines))

    meta = {
        "diagnostic": True,
        "label": "pinned-corner MD diagnostic (NOT a stability acceptance metric)",
        "note": ("Corner particles are trapped to their minimized positions to suppress "
                 "vertex hinge modes and localize compliance. Free MD after Kabsch "
                 "alignment remains the shape-fidelity acceptance gate."),
        "base": str(base),
        "top": str(top),
        "conf": str(conf),
        "n_vertices": n_vertices,
        "vertex_dnode_anchor": vertices,
        "vertex_radius_nm": radius_nm,
        "vertex_dnodes": v_node_sets,
        "n_vertex_dnodes": len(all_v),
        "fraction_vertex_dnodes": len(all_v) / len(cen_ref),
        "n_trapped_particles": len(trapped),
        "fraction_trapped_particles": len(trapped) / n,
        "stiffness_oxdna": stiff,
        "stiffness_pN_per_nm": stiff * STIFF_PN_PER_NM,
        "isolated_particle_3d_rms_nm": float(np.sqrt(3 * KT_300K / stiff) * LENGTH_NM),
        "trap_type": "oxDNA MovingTrap (type = trap, rate = 0)",
        "trap_targets": targets,
        "external_forces_file": force_file.name,
    }
    (out / "pinning.json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"vertices (dNode indices): {vertices}")
    for i, vs in enumerate(v_node_sets):
        print(f"  vertex {i}: {len(vs)} dNodes -> {len({int(p) for d in vs for p in id_pairs[d]})} particles")
    print(f"total vertex dNodes: {len(all_v)}/{len(cen_ref)} "
          f"({100 * len(all_v) / len(cen_ref):.2f}%), trapped particles: "
          f"{len(trapped)}/{n} ({100 * len(trapped) / n:.2f}%)")
    print(f"wrote {force_file} and {out / 'pinning.json'}")


def kabsch_rmsd(P, Q, mask):
    Pc = P[mask] - P[mask].mean(0)
    Qc = Q[mask] - Q[mask].mean(0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    sign = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, sign]) @ U.T
    res = np.linalg.norm(Pc @ R.T - Qc, axis=1) * NM
    return res, R, P[mask].mean(0), Q[mask].mean(0)


def decompose(pos, a1, pairs, id_pairs, cen_ref, cen_min, box, n3, n5,
              vertex_mask, trapped, targets):
    raw = pos
    up = TT.unwrap(pos, n3, n5, box, pairs)
    bs = up + 0.4 * a1
    d = bs[pairs[:, 0]] - bs[pairs[:, 1]]
    d -= box * np.round(d / box)
    dist = np.linalg.norm(d, axis=1)
    occ = float(((dist > 0.276908) & (dist < 0.783775)).mean()) * 100.0
    cen = 0.5 * (up[id_pairs[:, 0]] + up[id_pairs[:, 1]])
    P = cen - cen.mean(0)
    Q = cen_ref
    all_mask = np.ones(len(Q), bool)
    glob, _, _, _ = kabsch_rmsd(P, Q, all_mask)
    int_mask = ~vertex_mask
    edge, R, pc, qc = kabsch_rmsd(P, Q, int_mask)
    aligned = (P - pc) @ R.T + qc
    per = np.linalg.norm(aligned - Q, axis=1) * NM
    vert = per[vertex_mask]
    ext = (up.max(0) - up.min(0)) * NM
    rg = np.sqrt(((up - up.mean(0)) ** 2).sum(1).mean()) * NM
    trap_disp = np.linalg.norm(raw[trapped] - targets, axis=1) * NM
    if cen_min is not None:
        vdisp = np.linalg.norm(cen[vertex_mask] - cen_min[vertex_mask], axis=1) * NM
    else:
        vdisp = np.full(len(vertex_mask.nonzero()[0]), np.nan)
    return {
        "occupancy_pct": occ,
        "rmsd_mean_nm": float(glob.mean()),
        "rmsd_max_nm": float(glob.max()),
        "edge_rmsd_mean_nm": float(edge.mean()),
        "edge_rmsd_max_nm": float(edge.max()),
        "vertex_rmsd_mean_nm": float(vert.mean()),
        "vertex_rmsd_max_nm": float(vert.max()),
        "ext_x": float(ext[0]), "ext_y": float(ext[1]), "ext_z": float(ext[2]),
        "rg_nm": float(rg),
        "trap_disp_mean_nm": float(trap_disp.mean()),
        "trap_disp_max_nm": float(trap_disp.max()),
        "vertex_disp_mean_nm": float(vdisp.mean()),
        "vertex_disp_max_nm": float(vdisp.max()),
    }


def analyze(base, top, pinning_json, traj, out_prefix, energy_file=None,
            min_conf=None, free_conf=None, out_json=None):
    meta, v_dnodes, trapped, targets = read_pinning(pinning_json)
    topo, pairs, id_pairs, cen_ref, n, n3, n5 = TT.prepare(base, top)
    vertex_mask = np.zeros(len(cen_ref), bool)
    vertex_mask[v_dnodes] = True
    cen_min = None
    if min_conf:
        mf = list(TT.read_frames(min_conf, n))
        _, mpos, ma1, mbox = mf[-1]
        mup = TT.unwrap(mpos, n3, n5, mbox, pairs)
        cen_min = 0.5 * (mup[id_pairs[:, 0]] + mup[id_pairs[:, 1]])

    rows = []
    for t, pos, a1, box in TT.read_frames(traj, n):
        m = decompose(pos, a1, pairs, id_pairs, cen_ref, cen_min, box, n3, n5,
                      vertex_mask, trapped, targets)
        rows.append([t, m["occupancy_pct"], m["rmsd_mean_nm"], m["rmsd_max_nm"],
                     m["edge_rmsd_mean_nm"], m["edge_rmsd_max_nm"],
                     m["vertex_rmsd_mean_nm"], m["vertex_rmsd_max_nm"],
                     m["ext_x"], m["ext_y"], m["ext_z"], m["rg_nm"],
                     m["trap_disp_mean_nm"], m["trap_disp_max_nm"],
                     m["vertex_disp_mean_nm"], m["vertex_disp_max_nm"]])
    cols = ["t", "occupancy_pct", "rmsd_mean_nm", "rmsd_max_nm",
            "edge_rmsd_mean_nm", "edge_rmsd_max_nm",
            "vertex_rmsd_mean_nm", "vertex_rmsd_max_nm",
            "ext_x", "ext_y", "ext_z", "rg_nm",
            "trap_disp_mean_nm", "trap_disp_max_nm",
            "vertex_disp_mean_nm", "vertex_disp_max_nm"]
    out_prefix = Path(out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    with open(str(out_prefix) + ".csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols)
        w.writerows(rows)
    print(f"frames: {len(rows)}")
    print(f"wrote {out_prefix}.csv")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        arr = np.array(rows)
        tt = arr[:, 0] / 1e6
        fig, axs = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
        axs[0, 0].plot(tt, arr[:, 1], "o-")
        axs[0, 0].set_ylabel("designed pair occupancy (%)")
        axs[0, 1].plot(tt, arr[:, 2], "o-", label="global mean")
        axs[0, 1].plot(tt, arr[:, 3], "s--", label="global max")
        axs[0, 1].plot(tt, arr[:, 4], "^-", label="edge residual mean")
        axs[0, 1].plot(tt, arr[:, 6], "d-", label="vertex mean")
        axs[0, 1].set_ylabel("dNode RMSD (nm)")
        axs[0, 1].legend(fontsize=8)
        for k, lab in enumerate(["x", "y", "z"]):
            axs[1, 0].plot(tt, arr[:, 8 + k], "o-", label=lab)
        axs[1, 0].set_ylabel("extent (nm)")
        axs[1, 0].legend()
        axs[1, 1].plot(tt, arr[:, 13], "o-", label="trap max disp")
        axs[1, 1].plot(tt, arr[:, 15], "s-", label="vertex max disp")
        axs[1, 1].set_ylabel("displacement (nm)")
        axs[1, 1].legend(fontsize=8)
        for ax in axs.ravel():
            ax.set_xlabel("steps (millions)")
            ax.grid(alpha=0.3)
        fig.suptitle("tetra42 pinned-corner MD DIAGNOSTIC (not a stability metric)")
        fig.savefig(str(out_prefix) + ".png", dpi=130)
        print(f"wrote {out_prefix}.png")
    except Exception as e:
        print("plot failed:", e)

    if out_json:
        try:
            design_name = Path(meta.get("conf", "")).resolve().parent.name
        except Exception:
            design_name = meta.get("base", "").split("/")[-1]
        summary = {
            "name": design_name,
            "diagnostic": True,
            "label": "pinned-corner MD diagnostic (NOT a stability acceptance metric)",
            "steps": int(rows[-1][0]),
            "occupancy_pct": round(rows[-1][1], 2),
            "designed_pairs": int(len(pairs)),
            "rmsd_mean_nm": round(rows[-1][2], 2),
            "rmsd_max_nm": round(rows[-1][3], 2),
            "edge_rmsd_mean_nm": round(rows[-1][4], 2),
            "edge_rmsd_max_nm": round(rows[-1][5], 2),
            "vertex_rmsd_mean_nm": round(rows[-1][6], 2),
            "vertex_rmsd_max_nm": round(rows[-1][7], 2),
            "extent_nm": [round(rows[-1][8], 2), round(rows[-1][9], 2), round(rows[-1][10], 2)],
            "rg_nm": round(rows[-1][11], 2),
            "trap_disp_mean_nm": round(rows[-1][12], 2),
            "trap_disp_max_nm": round(rows[-1][13], 2),
            "vertex_disp_mean_nm": round(rows[-1][14], 2),
            "vertex_disp_max_nm": round(rows[-1][15], 2),
        }
        if energy_file and Path(energy_file).exists():
            last = Path(energy_file).read_text().splitlines()[-1].split()
            summary["energy_per_nt"] = float(last[1])
        summary["pinning"] = {
            "vertex_radius_nm": meta["vertex_radius_nm"],
            "n_vertex_dnodes": meta["n_vertex_dnodes"],
            "fraction_vertex_dnodes": meta["fraction_vertex_dnodes"],
            "n_trapped_particles": meta["n_trapped_particles"],
            "fraction_trapped_particles": meta["fraction_trapped_particles"],
            "stiffness_oxdna": meta["stiffness_oxdna"],
            "stiffness_pN_per_nm": meta["stiffness_pN_per_nm"],
            "isolated_particle_3d_rms_nm": meta["isolated_particle_3d_rms_nm"],
        }
        if free_conf:
            ff = list(TT.read_frames(free_conf, n))
            _, fpos, fa1, fbox = ff[-1]
            fm = decompose(fpos, fa1, pairs, id_pairs, cen_ref, None, fbox, n3, n5,
                           vertex_mask, trapped, targets)
            fsummary = {
                "steps": int(ff[-1][0]),
                "occupancy_pct": round(fm["occupancy_pct"], 2),
                "rmsd_mean_nm": round(fm["rmsd_mean_nm"], 2),
                "rmsd_max_nm": round(fm["rmsd_max_nm"], 2),
                "edge_rmsd_mean_nm": round(fm["edge_rmsd_mean_nm"], 2),
                "edge_rmsd_max_nm": round(fm["edge_rmsd_max_nm"], 2),
                "vertex_rmsd_mean_nm": round(fm["vertex_rmsd_mean_nm"], 2),
                "vertex_rmsd_max_nm": round(fm["vertex_rmsd_max_nm"], 2),
                "extent_nm": [round(fm["ext_x"], 2), round(fm["ext_y"], 2), round(fm["ext_z"], 2)],
                "rg_nm": round(fm["rg_nm"], 2),
            }
            summary["free_comparison"] = fsummary
            summary["delta_pinned_minus_free"] = {
                "occupancy_pct": round(summary["occupancy_pct"] - fsummary["occupancy_pct"], 2),
                "rmsd_mean_nm": round(summary["rmsd_mean_nm"] - fsummary["rmsd_mean_nm"], 2),
                "rmsd_max_nm": round(summary["rmsd_max_nm"] - fsummary["rmsd_max_nm"], 2),
                "edge_rmsd_mean_nm": round(summary["edge_rmsd_mean_nm"] - fsummary["edge_rmsd_mean_nm"], 2),
                "vertex_rmsd_mean_nm": round(summary["vertex_rmsd_mean_nm"] - fsummary["vertex_rmsd_mean_nm"], 2),
            }
        Path(out_json).write_text(json.dumps(summary, indent=2) + "\n")
        print(json.dumps(summary, indent=2))
        print(f"wrote {out_json}")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("prepare")
    p.add_argument("--base", required=True)
    p.add_argument("--top", required=True)
    p.add_argument("--conf", required=True)
    p.add_argument("--out-dir", required=True)
    p.add_argument("--radius-nm", type=float, default=1.5)
    p.add_argument("--stiff", type=float, default=50.0)
    p.add_argument("--n-vertices", type=int, default=4)
    a = sub.add_parser("analyze")
    a.add_argument("--base", required=True)
    a.add_argument("--top", required=True)
    a.add_argument("--pinning", required=True)
    a.add_argument("--traj", required=True)
    a.add_argument("--out-prefix", required=True)
    a.add_argument("--energy-file", default=None)
    a.add_argument("--min-conf", default=None)
    a.add_argument("--free-conf", default=None)
    a.add_argument("--out-json", default=None)
    args = ap.parse_args()
    if args.cmd == "prepare":
        prepare(args.base, args.top, args.conf, args.out_dir,
                args.radius_nm, args.stiff, args.n_vertices)
    else:
        analyze(args.base, args.top, args.pinning, args.traj, args.out_prefix,
                args.energy_file, args.min_conf, args.free_conf, args.out_json)


if __name__ == "__main__":
    main()
