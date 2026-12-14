#!/usr/bin/env python3
"""Export order tables for the cube series designs (8/16/32 nm)."""
import csv
from pathlib import Path

import primer3
import scadnano as sc

REPO = Path(__file__).parent
(REPO / "orders").mkdir(exist_ok=True)


def main():
    for size in (8, 16, 32):
        d = sc.Design.from_scadnano_file(str(REPO / "designs" / f"cube{size}.sc"))
        staps = [s for s in d.strands if not s.is_scaffold]
        assert all("?" not in (s.dna_sequence or "?") for s in staps)
        csv_path = REPO / "orders" / f"cube{size}_staples.csv"
        with open(csv_path, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["name", "sequence_5to3", "length_nt", "GC_percent",
                        "Tm_C", "hairpin_Tm_C", "homodimer_Tm_C"])
            for i, st in enumerate(staps):
                seq = st.dna_sequence
                gc = 100 * (seq.count("G") + seq.count("C")) / len(seq)
                w.writerow([f"C{size}-{i+1:03d}", seq, len(seq), f"{gc:.1f}",
                            f"{primer3.calc_tm(seq):.1f}",
                            f"{primer3.calc_hairpin(seq).tm:.1f}",
                            f"{primer3.calc_homodimer(seq).tm:.1f}"])
        with open(REPO / "orders" / f"cube{size}_idt_bulk.idt", "w") as fh:
            for i, st in enumerate(staps):
                fh.write(f"C{size}-{i+1:03d},{st.dna_sequence},25nm,STD\n")
        lens = [len(s.dna_sequence) for s in staps]
        print(f"cube{size}: {len(staps)} staples, {min(lens)}-{max(lens)} nt "
              f"-> {csv_path}")


if __name__ == "__main__":
    main()
