# Order manifest — L-shape staples (DRAFT FOR REVIEW)

Status: **draft, not yet ordered.** First custom design in this repo, built
per the README plan (broad outline, arms and openings separated by several
tip radii).

## What to order

- `L_shape_idt_bulk.idt` — 205 staples (24–32 nt), IDT bulk-input format
  (name, sequence 5′→3′, 25 nmole, standard desalting).
- `L_shape_staples.csv` — the review table (sequence, length, GC%, Tm,
  hairpin screen).
- Scaffold: **Thermo Fisher M13mp18 ssDNA** (circular, 7,249 nt; do not
  linearize — circular folds fine and the circular nick becomes the route's
  seam). ~$100–150/tube ≈ 10 nmol = thousands of folding reactions; no
  cloning/amplification needed. Quantify on arrival, aliquot single-use
  working stocks at −20 °C.

## Design and provenance

- Custom design generated in this repo by `build_L.py` using
  scadnano 0.21.1 (`origami_rectangle` bounding 50×26 grid, notch carved by
  domain truncation; seam at col 2 inside the vertical arm).
- Shape: horizontal arm rows 0..9 × cols 0..25 (~148 nm × 26 nm), vertical
  arm rows 0..49 × cols 0..4 (~132 nm × 27 nm), notch ~107 × 105 nm —
  openings separated by several 20-nm tip radii for a recognizable
  silhouette on the N5.
- Scaffold: M13mp18 p7249; route 5' end = base 0 of scadnano p7249
  (= NEB corrected record position 5588). 6,560 bases used; 689 nt loop-out
  at the route start (9.5% — acceptable for a first design; can be trimmed
  by widening the vertical arm if review prefers).
- Designed pairs: 6,472, complementarity verified, no duplicates.

## Simulated folding

- Flat design (standard crossover bonds only; no vertex jumps), so no
  pre-fold needed. After a 25-s minimisation: **100% of designed pairs
  hydrogen-bonded**, energy −1.51/base. At ~10^5 Langevin relax steps at
  300 K: **99.9% designed pairs bonded**, worst backbone bond 11.5 nm and
  closing. Render: `simulations/L/L_folding_3d.png`; interactive PDB:
  `simulations/L/L_folding.pdb`.
- Caveat: sequence-averaged oxDNA model with the relax force on; the
  definitive stability number should come from a DNA2/salt production run.

## Order QC summary

| Check | Result |
| --- | --- |
| Staples | 205 (no duplicates) |
| Length | 24–32 nt (6,472 nt total) |
| GC content | 16.7–68.8% |
| Predicted Tm (primer3, default salt) | 48.6–78.4 °C |
| Designed-pair complementarity | 6,472/6,472 verified |

## Folding buffer

TANa (40 mM Trizma base, 20 mM acetic acid) + NaCl (150 mM), 25–30 °C
isothermal, 40× staple excess — same protocol as the published triangle for
direct AFM comparison.
