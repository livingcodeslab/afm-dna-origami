#!/usr/bin/env python3
"""One-command iteration loop for TALOS 6HB cube networks.

Runs, in order:
  1. cuboid surface mesh generation (a x b x c unit cubes, shared faces)
  2. TALOS design  -> caDNAno JSON + CNDO + sequence CSV
  3. tacoxDNA CNDO -> oxDNA .top/.dat
  4. oxDNA minimization (CPU; jitters exact-coincident bonded atoms first)
  5. sequence verification (M13 slice + every designed pair complementary)
  6. talos_analyze.py  (pair occupancy + dNode correspondence)
  7. render_vis.py     (readable multi-view ball-and-stick PNG)

The results are written to --out, laid out like networks/domino211/.
A long 300 K GPU relax is NOT run by default; the exact command is printed.

Usage:
  network_pipeline.py --size 2 1 1 --name domino211 --out prototypes/cube/talos/networks/domino211
  network_pipeline.py --ply my.ply --name mynet --out /tmp/mynet
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]

TALOS_SRC = Path(os.environ.get("TALOS_SRC", "/tmp/TALOS4"))
OXDNA_BIN = Path(os.environ.get("OXDNA_BIN", "/tmp/oxdna/oxDNA/build/bin/oxDNA"))
TACOX = Path(os.environ.get("TACOXDNA", "/tmp/tacoxDNA/src/CanDo_oxDNA.py"))
TALOS_EXE = TALOS_SRC / "src" / "TALOS"

MIN_INPUT = """backend = CPU
steps = {steps}
sim_type = min
dt = 0.005
verlet_skin = 0.3
T = 300K
interaction_type = DNA
max_backbone_force = 5.
topology = c.top
conf_file = c.dat
trajectory_file = trajectory_min.dat
print_conf_interval = {steps}
energy_file = energy_min.dat
print_energy_every = 500
no_stdout_energy = false
time_scale = linear
restart_step_counter = 1
refresh_vel = 1
"""


def sh(cmd, cwd=None, log=None, check=True):
    r = subprocess.run([str(c) for c in cmd], cwd=cwd, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True)
    if log:
        Path(log).write_text(r.stdout)
    if check and r.returncode != 0:
        print(r.stdout[-3000:])
        raise SystemExit(f"command failed ({r.returncode}): {' '.join(map(str, cmd))}")
    return r


def run_talos(name, ply, work, vertex=1):
    work.mkdir(parents=True, exist_ok=True)
    for item in ("env.txt",):
        shutil.copy(TALOS_SRC / "make" / item, work / item)
    for item in ("input", "resources", "tools"):
        dst = work / item
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(TALOS_SRC / "make" / item, dst)
    (work / "output").mkdir(exist_ok=True)
    shutil.copy(ply, work / "input" / f"{name}.ply")
    sh([TALOS_EXE, f"{name}.ply", str(vertex), "1", "1"], cwd=work, log=work / "run.log")
    outs = sorted((work / "output").glob("*.json")) + sorted((work / "output").glob("*.cndo")) \
        + sorted((work / "output").glob("*sequence.csv")) + sorted((work / "output").glob("TXT_*.txt"))
    if not outs:
        raise SystemExit("TALOS produced no outputs")
    return outs


def convert_cndo(cndo, work, box):
    (work / "cndo").mkdir(parents=True, exist_ok=True)
    shutil.copy(cndo, work / "cndo" / cndo.name)
    sh([sys.executable, TACOX, cndo.name, "-b", str(box)], cwd=work / "cndo",
       log=work / "tacox.log")
    top = work / "cndo" / (cndo.name + ".top")
    dat = work / "cndo" / (cndo.name + ".oxdna")
    if not (top.exists() and dat.exists()):
        raise SystemExit("tacoxDNA produced no .top/.oxdna")
    return top, dat


def jitter_zero_bonds(top, dat, out, seed=0, amp=0.005):
    """Return path to a config with zero-length bonded pairs perturbed."""
    lines = Path(top).read_text().splitlines()
    n = int(lines[0].split()[0])
    n3 = []
    for l in lines[1:]:
        if l.strip():
            n3.append(int(l.split()[2]))
    cl = Path(dat).read_text().splitlines()
    hdr = 3 if cl[2].startswith("E =") else 2
    arr = np.array([[float(x) for x in l.split()] for l in cl[hdr:hdr + n]])
    zero = 0
    for i, j in enumerate(n3):
        if j >= 0 and np.linalg.norm(arr[j, :3] - arr[i, :3]) < 1e-6:
            zero += 1
    if zero == 0:
        return dat, 0
    rng = np.random.default_rng(seed)
    arr[:, :3] += rng.normal(0.0, amp, size=(n, 3))
    out = Path(out)
    with open(out, "w") as fh:
        fh.write("\n".join(cl[:hdr]) + "\n")
        for row in arr:
            fh.write(" ".join(f"{x:.6f}" for x in row) + "\n")
    return out, zero


def parse_analyze(text):
    res = {}
    for line in text.splitlines():
        if line.startswith("designed pairs:"):
            p = line.split("occupancy:")[1].strip().rstrip("%")
            res["occupancy_pct"] = float(p)
            res["designed_pairs"] = int(line.split()[2].rstrip(";"))
        elif line.startswith("dNode centroid correspondence:"):
            mean = line.split("mean")[1].split("nm")[0].strip()
            mx = line.split("max")[1].split("nm")[0].strip()
            res["rmsd_mean_nm"] = float(mean)
            res["rmsd_max_nm"] = float(mx)
        elif line.startswith("structure extent (nm):"):
            res["extent_nm"] = [float(x) for x in line.split(":")[1].strip(" []").split()]
    return res


def verify_sequences(base, top_path, conf_path):
    """Check scaffold is one M13 slice and all designed pairs are WC."""
    sys.path.insert(0, str(HERE))
    import talos_analyze as TA
    import scadnano as sc

    base = str(base)
    mm = [int(l.split()[2]) for l in Path(top_path).read_text().splitlines()[1:] if l.strip()]
    topo, dnode, idnt, chains = TA.read_cndo(base)
    rows = TA.read_csv(base + "_17_sequence.csv")
    scaf = [r for r in rows if len(r[6]) > 1000]
    m13 = sc.m13()
    idx = (m13 + m13).find(scaf[0][6]) if scaf else -1
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    bad = 0
    npairs = 0
    for i, t in topo.items():
        j = t["across"]
        if j > i:
            npairs += 1
            if comp.get(t["seq"]) != topo[j]["seq"]:
                bad += 1
    scaf_nt = len(scaf[0][6]) if scaf else 0
    if idx >= 0:
        kind = "M13mp18"
    elif scaf_nt <= 8064:
        kind = "ss8064 (assumed from TALOS length rule)"
    else:
        kind = "lambda (assumed from TALOS length rule)"
    return {"m13_offset": idx, "m13_match": idx >= 0, "scaffold_kind": kind,
            "pairs_checked": npairs,
            "non_complementary": bad, "scaffold_nt": scaf_nt,
            "n_staples": len(rows) - (1 if scaf else 0),
            "staple_nt": sum(len(r[6]) for r in rows if r is not scaf[0]) if scaf else 0}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--size", nargs=3, type=int, metavar=("A", "B", "C"), default=None)
    ap.add_argument("--ply", default=None)
    ap.add_argument("--preset", default=None,
                    help="polycube preset from mesh_polycube.py (L3, corner4, T4, ...)")
    ap.add_argument("--voxels", default=None,
                    help="polycube voxels as 'x,y,z;x,y,z;...'")
    ap.add_argument("--vox-file", default=None,
                    help="polycube voxel file (.txt coordinates or .json)")
    ap.add_argument("--name", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--box", type=int, default=120)
    ap.add_argument("--min-steps", type=int, default=10000)
    ap.add_argument("--views", default="iso,front,top,side")
    ap.add_argument("--vertex", type=int, default=1, choices=[1, 2],
                    help="1=flat, 2=mitered")
    ap.add_argument("--relax-steps", type=int, default=0)
    ap.add_argument("--no-render", action="store_true")
    args = ap.parse_args()

    if args.size is None and args.ply is None and args.preset is None \
            and args.voxels is None and args.vox_file is None:
        ap.error("give --size A B C, --ply FILE, --preset NAME, --voxels ..., or --vox-file FILE")
    out = Path(args.out).resolve()
    if not out.is_absolute():
        out = (REPO / out).resolve()
    sources = out / "sources"
    sources.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f"net_{args.name}_"))
    print(f"work dir: {work}")

    # 1. PLY
    sys.path.insert(0, str(HERE))
    if args.ply:
        ply = Path(args.ply).resolve()
    elif args.preset or args.voxels or args.vox_file:
        from mesh_polycube import PRESETS, write_ply, parse_voxels, load_file
        if args.preset:
            vox = PRESETS[args.preset]
        elif args.voxels:
            vox = parse_voxels(args.voxels)
        else:
            vox = load_file(args.vox_file)
        ply = work / f"{args.name}.ply"
        write_ply(vox, str(ply))
    else:
        ply = work / f"{args.name}.ply"
        from mesh_cuboid import make_ply
        make_ply(*args.size, str(ply))
    if not ply.exists():
        raise SystemExit(f"missing ply {ply}")

    # 2. TALOS
    outs = run_talos(args.name, ply, work / "talos", args.vertex)
    for f in outs:
        shutil.copy(f, sources / f.name)
    cndo = [f for f in outs if f.suffix == ".cndo"][0]

    # 3. tacoxDNA
    top, dat = convert_cndo(cndo, work, args.box)
    shutil.copy(top, out / "c.top")
    shutil.copy(dat, out / "c.dat")

    # 4. minimize (with zero-bond jitter if needed)
    minwork = work / "min"
    minwork.mkdir()
    shutil.copy(out / "c.top", minwork / "c.top")
    dat2, nzero = jitter_zero_bonds(out / "c.top", out / "c.dat", minwork / "c.dat")
    if Path(dat2).resolve() != (minwork / "c.dat").resolve():
        shutil.copy(dat2, minwork / "c.dat")
    (minwork / "input").write_text(MIN_INPUT.format(steps=args.min_steps))
    (out / "input_min.txt").write_text(MIN_INPUT.format(steps=args.min_steps))
    if (HERE / "D1" / "input_relax.txt").exists():
        shutil.copy(HERE / "D1" / "input_relax.txt", out / "input_relax.txt")
    sh([OXDNA_BIN, "input"], cwd=minwork, log=minwork / "run.log")
    shutil.copy(minwork / "last_conf.dat", out / "min.dat")
    shutil.copy(out / "c.top", out / "min.top")
    energy = float((minwork / "energy_min.dat").read_text().splitlines()[-1].split()[1])

    # 5/6. verify + analyze
    cndo_copy = sources / cndo.name
    base = Path(str(cndo_copy)[:-len("_16_CNDO.cndo")])
    ver = verify_sequences(base, out / "min.top", out / "min.dat")
    r = sh([sys.executable, HERE / "talos_analyze.py", str(base), out / "min.top", out / "min.dat"],
           cwd=REPO, check=False)
    (out / "analysis_min.txt").write_text((r.stdout or "") + (r.stderr or ""))
    print(r.stdout.strip())
    met = parse_analyze(r.stdout)
    metrics = {"name": args.name, "size": args.size, "zero_bond_atoms": nzero,
               "min_energy_per_nt": energy, **met, **ver}
    (out / "metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")

    # 7. render
    if not args.no_render:
        pairs = out / "talos_designed_pairs.txt"
        sh([sys.executable, REPO / "render_vis.py", out / "min.dat", out / "min.top",
            out / "vis_min.png", "--pairs", pairs, "--atom", 5, "--bond", 3,
            "--views", args.views,
            "--title", f"{args.name} ({'x'.join(map(str, args.size)) if args.size else (args.preset or 'custom')}) — minimized: "
                       f"{ver['pairs_checked']} pairs, {met.get('occupancy_pct', 0):.1f}%"])
    if args.relax_steps > 0:
        rel = work / "relax"
        rel.mkdir()
        shutil.copy(out / "min.top", rel / "c.top")
        shutil.copy(out / "min.dat", rel / "min.dat")
        rel_in = (out / "input_relax.txt").read_text()
        rel_in = rel_in.replace("steps = 2e6", f"steps = {args.relax_steps}")
        rel_in = rel_in.replace("backend = CUDA\nbackend_precision = float", "backend = CPU")
        (rel / "input").write_text(rel_in)
        sh([OXDNA_BIN, "input"], cwd=rel, log=rel / "run.log")
        shutil.copy(rel / "last_conf.dat", out / "final.dat")
        r2 = sh([sys.executable, HERE / "talos_analyze.py", str(base), out / "min.top", out / "final.dat"],
                cwd=REPO, check=False)
        (out / "analysis_final.txt").write_text(r2.stdout or "")
        print(r2.stdout.strip())
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
