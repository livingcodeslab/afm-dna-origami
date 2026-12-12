#!/usr/bin/env python3
"""Simulate the AFM drying process: adsorb a structure flat onto a plane
and quench (minimize) — the dried outline is what the AFM should see.

Protocol:
1. orient the structure with its sheet plane parallel to z=0 (PCA normal
   -> z), touching the plane;
2. staged pressing: iteratively compress z toward the plane with brief
   oxDNA minimisations in between (adsorption);
3. final long minimisation (drying: no thermal/solvent entropy, structure
   settles to its internal-energy minimum);
4. report occupancy + write top-view render.

Usage: .venv/bin/python dry_fold.py <dir> <conf> <top>
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

NM = 0.85
OXDNA = "/tmp/oxdna/oxDNA/build/bin/oxDNA"


def read_conf(path):
    lines = open(path).read().splitlines()
    hdr = 2
    if lines[2].startswith("E ="):
        hdr = 3
    n = len(lines) - hdr
    pos = np.array([[float(x) for x in l.split()[0:3]] for l in lines[hdr:hdr + n]])
    a1 = np.array([[float(x) for x in l.split()[3:6]] for l in lines[hdr:hdr + n]])
    return lines, hdr, pos, a1, n


def write_conf(path, lines, hdr, pos, a1, n, box=190.0):
    with open(path, "w") as fh:
        fh.write("t = 0\n")
        fh.write(f"b = {box} {box} {box}\n")
        if hdr == 3:
            fh.write("E = 0 0 0\n")
        for i in range(n):
            fh.write(" ".join(f"{x:.10g}" for x in list(pos[i]) + list(a1[i])) + "\n")


def orient_flat(pos):
    """rotate so the structure's plane (PCA comps 1-2) lies in x-y."""
    Vt = np.linalg.svd(pos - pos.mean(0), full_matrices=False)[2]
    # we want Vt[2] (the plane normal) to point along z
    R = np.zeros((3, 3))
    R[:, 0] = Vt[0]
    R[:, 1] = Vt[1]
    R[:, 2] = np.cross(Vt[0], Vt[1])
    if R[2, 2] < 0:  # keep normal pointing +z (or flip rows 0,1)
        R[:, 0] = -Vt[0]
        R[:, 1] = -Vt[1]
        R[:, 2] = np.cross(R[:, 0], R[:, 1])
    return pos @ R


def main():
    simdir, conf, top = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
    lines, hdr, pos, a1, n = read_conf(simdir / conf)
    # orient flat, touching plane
    pos = orient_flat(pos)
    pos[:, 2] -= pos[:, 2].min()
    # quench/dry: anneal at low temperature (no pressing): large-scale
    # rearrangements freeze, local fluctuations remain; this models drying
    # onto a surface better than a full minimization (which removes the
    # solvent entropy that keeps 2D origami open).
    cur = simdir / "dry_quench.conf"
    write_conf(cur, lines, hdr, pos, a1, n)
    inp = simdir / "input_dry_final"
    inp.write_text(f"""backend = CPU
sim_type = MD
steps = 2e6
T = 0.05
thermostat = langevin
diff_coeff = 2.5
dt = 0.005
verlet_skin = 0.5
interaction_type = DNA
max_backbone_force = 5.
topology = {top}
conf_file = dry_quench.conf
trajectory_file = dry_traj_final.dat
print_conf_interval = 2e5
energy_file = dry_energy_final.dat
print_energy_every = 1e4
no_stdout_energy = false
time_scale = linear
restart_step_counter = 1
refresh_vel = 1
""")
    subprocess.run([OXDNA, str(inp)], cwd=simdir, capture_output=True)
    (simdir / "dry_final.conf").write_text((simdir / "last_conf.dat").read_text())
    lines2, hdr2, pos, a1, n = read_conf(simdir / "dry_final.conf")
    pairs = np.loadtxt(simdir / "designed_pairs.txt", dtype=int) - 1
    bs = pos + 0.4 * a1
    d = np.linalg.norm(bs[pairs[:, 0]] - bs[pairs[:, 1]], axis=1)
    occ = ((d > 0.277) & (d < 0.784)).mean()
    print(f"dried occupancy: {occ*100:.1f}%")
    # 4. top-view render
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    strand = np.array([int(l.split()[0]) for l in open(simdir / top).read().splitlines()[1:]])
    m = strand == 1
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.scatter(pos[m, 0], pos[m, 1], s=0.7, c="#d62728", lw=0, label="scaffold")
    ax.scatter(pos[~m, 0], pos[~m, 1], s=0.7, c="#1f77b4", lw=0, label="staples")
    ax.set_aspect("equal"); ax.legend(markerscale=8)
    ax.set_title(f"dried on surface: {conf} (top view, nm)")
    fig.savefig(simdir / "dried_top_view.png", dpi=130)
    print(f"wrote {simdir/'dried_top_view.png'}; extent "
          f"{(pos[:,0].max()-pos[:,0].min())*NM:.0f} x {(pos[:,1].max()-pos[:,1].min())*NM:.0f} nm")


if __name__ == "__main__":
    main()
