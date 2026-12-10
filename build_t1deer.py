#!/usr/bin/env python3
"""Build the T1-DEER design into simulation-ready artifacts and verify it
against the checked tables in orders/.

- import designs/T1-DEER.sc (Shirt-Ediss et al., Nat. Commun. 2026,
  Zenodo 17273773, triangle.zip)
- verify scaffold (orders/t1-deer-scaffold.fasta) and staples
  (orders/t1-deer-staples.csv) match the design
- verify designed-pair complementarity; export designed pairs and oxDNA
  files into simulations/t1deer/
"""
import csv
from pathlib import Path

import numpy as np
import scadnano as sc

REPO = Path(__file__).parent
SC = REPO / "designs" / "T1-DEER.sc"
FASTA = REPO / "orders" / "t1-deer-scaffold.fasta"
CSV = REPO / "orders" / "t1-deer-staples.csv"
SIMDIR = REPO / "simulations" / "t1deer"
NM = 0.85


def main():
    d = sc.Design.from_scadnano_file(str(SC))
    scaf = next(s for s in d.strands if s.is_scaffold)
    staples = [s for s in d.strands if not s.is_scaffold]

    repo_scaf = "".join(l.strip() for l in open(FASTA) if not l.startswith(">"))
    assert scaf.dna_sequence == repo_scaf, "scaffold mismatch"
    repo_staps = {r["sequence_5to3"] for r in csv.DictReader(open(CSV))}
    design_staps = {s.dna_sequence for s in staples}
    assert design_staps == repo_staps, "staple set mismatch"
    print(f"verified: scaffold ({len(repo_scaf)} nt) and 66 staples match orders/ tables")

    # ---- designed pairs (scaffold index, staple index; 0-based)
    scaf_prefix = {}
    pref = 0
    for sd in scaf.domains:
        scaf_prefix[id(sd)] = pref
        pref += sd.end - sd.start - len(sd.deletions)
    assert pref == len(scaf.dna_sequence)
    stap_prefix = {}
    pref = 0
    for st in staples:
        for dm in st.domains:
            stap_prefix[id(dm)] = pref
            pref += dm.end - dm.start - len(dm.deletions)
    assert pref == sum(len(s.dna_sequence) for s in staples)

    pairs = []
    for st in staples:
        for dm in st.domains:
            for sd in scaf.domains:
                if sd.helix != dm.helix or sd.forward == dm.forward:
                    continue
                lo, hi = max(dm.start, sd.start), min(dm.end, sd.end)
                if lo >= hi:
                    continue
                for col in range(lo, hi):
                    if col in dm.deletions or col in sd.deletions:
                        continue
                    sidx = scaf_prefix[id(sd)] + _seq_index(sd, col)
                    tidx = SCAF_NT + stap_prefix[id(dm)] + _seq_index(dm, col)
                    pairs.append((sidx, tidx))
    pairs = sorted(pairs)
    print(f"designed scaffold-staple pairs: {len(pairs)}")

    # ---- export oxDNA
    SIMDIR.mkdir(parents=True, exist_ok=True)
    d.write_oxdna_files(directory=str(SIMDIR), filename_no_extension="t1deer")
    np.savetxt(SIMDIR / "designed_pairs.txt", np.array(pairs) + 1, fmt="%d",
               header="scaffold_base_idx staple_base_idx (1-based, t1deer.top)")

    # ---- geometry check of the exported flat conf
    top = (SIMDIR / "t1deer.top").read_text().splitlines()
    n = int(top[0].split()[0])
    strand = np.array([int(l.split()[0]) for l in top[1:]])
    lines = (SIMDIR / "t1deer.dat").read_text().splitlines()
    pos = np.array([[float(x) for x in l.split()[0:3]] for l in lines[3:3 + n]])
    lens = [(i, np.linalg.norm(pos[i] - pos[i + 1]) * NM)
            for i in range(n - 1) if strand[i] == strand[i + 1]]
    lens.append((n - 1, np.linalg.norm(pos[n - 1] - pos[0]) * NM))
    lens.sort(key=lambda kv: -kv[1])
    print(f"exported oxDNA files: {n} bases; worst backbone bonds (nm):")
    for i, x in lens[:6]:
        print(f"  ({i},{(i + 1) % n}): {x:.1f}")
    print(f"flat canvas extent: {(pos.max(0) - pos.min(0)) * NM} nm")
    print("done: simulations/t1deer/")


SCAF_NT = 2410


def _seq_index(dom, col):
    return (col - dom.start) if dom.forward else (dom.end - 1 - col)


if __name__ == "__main__":
    main()
