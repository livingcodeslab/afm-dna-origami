#!/usr/bin/env python3
"""Design a broad-outline L on the Thermo Fisher M13mp18 (7,249 nt) scaffold.

Approach: generate the bounding rectangle with scadnano's battle-tested
origami_rectangle (serpentine scaffold + proven staggered staple pattern),
then carve the notch out of the top-right by truncating every scaffold and
staple domain to the row's occupied column range. The seam is placed
inside the vertical arm so every row keeps its two seam domains.

Shape: horizontal arm = rows 0..9 x cols 0..23 (~130 x 26 nm), vertical arm
= rows 0..49 x cols 0..4 (~130 x 27 nm), notch ~104 x 104 nm. Unused
scaffold (~209 nt) loops out at the route's 5' end.

Outputs into designs/ (scadnano), orders/ (CSV + IDT bulk) and
simulations/L/ (oxDNA + designed pairs).
"""
import csv
from pathlib import Path

import numpy as np
import scadnano as sc
from scadnano import origami_rectangle as rect

REPO = Path(__file__).parent
ROWS, COLS = 50, 26          # bounding grid: rows = helices, cols = 16-base columns
H_ARM, W_ARM = 10, 5          # arm thicknesses (rows / cols)
BP_COL = 16

def row_range(h):
    """occupied offset (base) range for helix h"""
    return (0, COLS * BP_COL) if h < H_ARM else (0, W_ARM * BP_COL)

def clamp_domain(d):
    lo, hi = row_range(d.helix)
    start, end = max(d.start, lo), min(d.end, hi)
    if end - start <= 0:
        return None
    return sc.Domain(helix=d.helix, forward=d.forward, start=start, end=end)

def main():
    # bounding rectangle, seam inside the vertical arm (col 2-3)
    d = rect.create(num_helices=ROWS, num_cols=COLS, seam_left_column=2)

    # carve the notch: truncate scaffold and staple domains
    new_strands = []
    for s in d.strands:
        doms = [clamp_domain(x) for x in s.domains]
        doms = [x for x in doms if x is not None]
        if not doms:
            continue
        if s.is_scaffold:
            new_strands.append(sc.Strand(domains=doms, color=s.color, is_scaffold=True))
        else:
            total = sum(x.end - x.start for x in doms)
            if total < 16:
                continue
            new_strands.append(sc.Strand(domains=doms, color=s.color))

    helices = [sc.Helix(max_offset=COLS * BP_COL) for _ in range(ROWS)]
    design = sc.Design(helices=helices, strands=new_strands, grid=sc.square)
    scaf = next(s for s in design.strands if s.is_scaffold)
    staples = [s for s in design.strands if not s.is_scaffold]
    design.assign_dna(scaf, sc.m13())

    used = sum(x.end - x.start for x in scaf.domains)
    print(f"staples: {len(staples)}; scaffold used: {used} / 7,249 ({7249-used} nt loop out)")
    lens = [len(s.dna_sequence) for s in staples]
    print(f"staple lengths: {min(lens)}-{max(lens)} nt, total {sum(lens)} nt")

    # designed pairs
    pairs = []
    for si, st in enumerate(staples):
        dom_off = 0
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
                    sp = sum(x.end - x.start for x in scaf.domains[:scaf.domains.index(sd)])
                    sidx = sp + (col - sd.start if sd.forward else sd.end - 1 - col)
                    tp = sum(len(s2.dna_sequence) for s2 in staples[:si])
                    tp += dom_off + (col - dm.start if dm.forward else dm.end - 1 - col)
                    pairs.append((sidx, tp))
            dom_off += dm.end - dm.start - len(dm.deletions)
    comp = {"A": "T", "C": "G", "G": "C", "T": "A"}
    sseq = scaf.dna_sequence
    scaf_used = sum(x.end - x.start for x in scaf.domains)
    seq_by_base = []
    for st in staples:
        seq_by_base.extend(st.dna_sequence)
    mismatch = sum(1 for a, b in pairs if comp[sseq[a]] != seq_by_base[b])
    print(f"designed pairs: {len(pairs)}; mismatches: {mismatch}")

    # exports
    (REPO / "designs").mkdir(exist_ok=True)
    design.write_scadnano_file(directory=str(REPO / "designs"), filename="L_shape.sc")
    (REPO / "simulations" / "L").mkdir(parents=True, exist_ok=True)
    design.write_oxdna_files(directory=str(REPO / "simulations" / "L"), filename_no_extension="L_shape")
    np.savetxt(REPO / "simulations" / "L" / "designed_pairs.txt",
               np.array([(a + 1, scaf_used + b + 1) for a, b in sorted(pairs)]),
               fmt="%d", header="scaffold_base_idx staple_base_idx (1-based, L_shape.top)")

    with open(REPO / "orders" / "L_shape_staples.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["name", "sequence_5to3", "length_nt", "GC_percent"])
        for i, st in enumerate(staples):
            seq = st.dna_sequence
            gc = 100 * (seq.count("G") + seq.count("C")) / len(seq)
            w.writerow([f"LST-{i+1:03d}", seq, len(seq), f"{gc:.1f}"])
    with open(REPO / "orders" / "L_shape_idt_bulk.idt", "w") as fh:
        for i, st in enumerate(staples):
            fh.write(f"LST-{i+1:03d},{st.dna_sequence},25nm,STD\n")
    print("wrote designs/L_shape.sc, orders/L_shape_*, simulations/L/*")


SCAF_NT = 7249  # full M13 length (used scaffold = sum of domain lengths; loopout excluded)

if __name__ == "__main__":
    main()
