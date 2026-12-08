#!/usr/bin/env python3
"""Build the sharp-triangle design into order-ready and simulation-ready artifacts.

Pipeline (see TRIANGLE.md for provenance; design: Rossi-Gendron et al.,
Nat. Nanotechnol. 2023, Zenodo 7998757, CC BY 4.0; internal route name
"Rothemund Triangle.json"):

  1. Import the bundled caDNAno v2 design (routing only, no sequences).
  2. Assign the standard M13 p7249 scaffold to the route, 5' end of the route
     = base 0 of p7249 (register assumption, flagged for review).
  3. Hinge bases: 18 staple bases sit on columns with no scaffold partner at
     the three vertex jumps of the canvas. caDNAno routing does not determine
     their sequence; they are assigned 'T' (inert) and flagged in the order
     manifest.
  4. Verify topology against inspect_triangle.py (10 helices, 7249-nt
     circular scaffold, 207 staples, 7170 nt, lengths 22-43).
  5. Export:
       designs/2D_Sharp_Triangle_with_sequences.sc  (scadnano, editable)
       designs/scaffold_p7249.fasta
       orders/2D_Sharp_Triangle_staples.csv         (review manifest)
       orders/2D_Sharp_Triangle_idt_bulk.idt        (IDT bulk order input)
       simulations/triangle/sharp_triangle.top/.dat (oxDNA)
       simulations/triangle/designed_pairs.txt     (scaffold-staple base pairs)

Usage: .venv/bin/python build_triangle.py
"""
import csv
import json
import sys
from pathlib import Path

import scadnano as sc

REPO = Path(__file__).parent
CADNANO = REPO / "2D_Sharp_Triangle.json"

# Known-good topology numbers from inspect_triangle.py / TRIANGLE.md
EXPECTED = dict(helices=10, scaffold_nt=7249, staples=207, staple_nt=7170,
                 staple_len_min=22, staple_len_max=43)


def complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGT", "TGCA"))


def main() -> None:
    design = sc.Design.from_cadnano_v2(filename=str(CADNANO))

    scaffold = next(s for s in design.strands if s.is_scaffold)
    staples = [s for s in design.strands if not s.is_scaffold]

    # --- scaffold assignment (register assumption: route 5' end = p7249 base 0)
    design.assign_dna(scaffold, sc.m13())

    # --- hinge bases: unassigned positions become 'T' and are flagged
    hinge_counts = {}  # staple name suffix -> count; keyed by staple list index
    hinge_by_idx = {}
    for i, st in enumerate(staples):
        seq = st.dna_sequence
        if "?" in seq:
            fixed = seq.replace("?", "T")
            design.assign_dna(st, fixed)
            assert st.dna_sequence == fixed
            hinge_by_idx[i] = seq.count("?")
    staples = [s for s in design.strands if not s.is_scaffold]

    # --- name staples for order tables (stable: design traversal order)
    names = [f"2DST-{i+1:03d}" for i in range(len(staples))]

    # --- verify topology
    assert len(design.helices) == EXPECTED["helices"]
    assert len(staples) == EXPECTED["staples"]
    assert scaffold.dna_sequence and "?" not in scaffold.dna_sequence
    assert len(scaffold.dna_sequence) == EXPECTED["scaffold_nt"]
    lens = [len(s.dna_sequence) for s in staples]
    assert sum(lens) == EXPECTED["staple_nt"], sum(lens)
    assert min(lens) == EXPECTED["staple_len_min"]
    assert max(lens) == EXPECTED["staple_len_max"]
    assert all("?" not in s.dna_sequence for s in staples)
    print(f"verified: {EXPECTED['helices']} helices, {len(scaffold.dna_sequence)}-nt scaffold, "
          f"{len(staples)} staples ({sum(lens)} nt, {min(lens)}-{max(lens)} nt)")
    print(f"hinge bases assigned 'T' on {len(hinge_by_idx)} staples: "
          + ", ".join(f"2DST-{i+1:03d}x{n}" for i, n in hinge_by_idx.items()))

    # --- designs/ exports
    (REPO / "designs").mkdir(exist_ok=True)
    design.write_scadnano_file(directory=str(REPO / "designs"),
                               filename="2D_Sharp_Triangle_with_sequences.sc")
    (REPO / "designs" / "scaffold_p7249.fasta").write_text(
        ">M13mp18_p7249_circular_register_route5p_eq_base0\n" + sc.m13() + "\n")

    # --- orders/ exports (review manifest + IDT bulk input)
    (REPO / "orders").mkdir(exist_ok=True)
    try:
        import primer3
        have_p3 = True
    except ImportError:
        have_p3 = False
        print("warning: primer3 not installed; Tm columns omitted", file=sys.stderr)

    with open(REPO / "orders" / "2D_Sharp_Triangle_staples.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        header = ["name", "sequence_5to3", "length_nt", "GC_percent",
                  "hinge_T_bases", "domains_helix_start_end", "Tm_C"]
        w.writerow(header)
        for i, st in enumerate(staples):
            seq = st.dna_sequence
            gc = 100.0 * (seq.count("G") + seq.count("C")) / len(seq)
            doms = ";".join(f"h{d.helix}:{d.start}-{d.end}" for d in st.domains)
            tm = f"{primer3.calc_tm(seq):.1f}" if have_p3 else "NA"
            w.writerow([names[i], seq, len(seq), f"{gc:.1f}",
                        hinge_by_idx.get(i, ""), doms, tm])

    idt_lines = []
    for i, st in enumerate(staples):
        idt_lines.append(f"{names[i]},{st.dna_sequence},25nm,STD")
    (REPO / "orders" / "2D_Sharp_Triangle_idt_bulk.idt").write_text("\n".join(idt_lines) + "\n")

    # --- simulations/ exports (oxDNA files + designed-pair list)
    simdir = REPO / "simulations" / "triangle"
    simdir.mkdir(parents=True, exist_ok=True)
    design.write_oxdna_files(directory=str(simdir), filename_no_extension="sharp_triangle")

    # designed scaffold-staple base pairs, as oxDNA base indices (1-based) in the
    # exported .top file: scaffold is strand 1, staples follow in design order.
    # oxDNA export order of strands: scaffold first, then staples.
    with open(simdir / "designed_pairs.txt", "w") as fh:
        fh.write("# scaffold_base_idx staple_base_idx (1-based, sharp_triangle.top)\n")
        npairs = 0
        # cumulative 5'-offset of each scaffold domain along the whole route
        scaf_prefix = []
        pref = 0
        for sd in scaffold.domains:
            scaf_prefix.append(pref)
            pref += sd.end - sd.start - len(sd.deletions) + sum(x[1] for x in sd.insertions)
        assert pref == len(scaffold.dna_sequence)

        base0 = len(scaffold.dna_sequence)  # 1-based index of first staple base = scaffold_len + 1
        for si, st in enumerate(staples):
            off = base0 + sum(len(x.dna_sequence) for x in staples[:si])
            dom_prefix = 0  # bases contributed by earlier domains of this staple
            for d in st.domains:
                dom_prefix_local = dom_prefix
                dom_prefix += d.end - d.start - len(d.deletions) + sum(x[1] for x in d.insertions)
                # find overlapping scaffold domain and pair offsets column by column
                for sdi, sd in enumerate(scaffold.domains):
                    if sd.helix != d.helix or sd.forward == d.forward:
                        continue
                    lo, hi = max(d.start, sd.start), min(d.end, sd.end)
                    if lo >= hi:
                        continue
                    for col in range(lo, hi):
                        if col in d.deletions or col in sd.deletions:
                            continue
                        # position within strand sequence (deletions removed)
                        dpos = dom_prefix_local + _seq_index(d, col) + off
                        spos = scaf_prefix[sdi] + _seq_index(sd, col)
                        fh.write(f"{spos + 1} {dpos + 1}\n")
                        npairs += 1
    print(f"wrote {npairs} designed scaffold-staple base pairs")
    print("exports done: designs/, orders/, simulations/triangle/")


def _seq_index(domain, col: int) -> int:
    """Index of column `col` in the strand's dna_sequence, accounting for deletions."""
    c0 = domain.start if domain.forward else domain.end - 1
    idx = abs(col - c0)
    for dele in sorted(domain.deletions):
        if (domain.forward and dele < col) or (not domain.forward and dele > col):
            idx -= 1
    return idx


if __name__ == "__main__":
    main()
