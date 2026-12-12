# Order manifests — 6HB cube series (DRAFT FOR REVIEW)

Status: **draft, not yet ordered.** 3D companion designs to the L. All
three use the same Thermo Fisher/NEB M13mp18 scaffold and are verified
in simulation to hold their cubic geometry to ~0.3–0.4 nm mean vertex
error after minimization.

## What to order

| Design | Size (edge) | Staples | Scaffold use | IDT file |
| --- | --- | --- | --- | --- |
| cube8 | ~8.2 nm | 84 (16 nt) | 1,728 / 7,249 nt | `cube8_idt_bulk.idt` |
| cube16 | ~16.0 nm | 120 (16–32 nt) | 3,384 / 7,249 nt | `cube16_idt_bulk.idt` |
| cube32 | ~32.0 nm | 336 (16–20 nt) | 6,768 / 7,249 nt | `cube32_idt_bulk.idt` |

- Scaffold: **Thermo Fisher/NEB M13mp18 ssDNA**, same as the L. The
  unused part of the M13 route (7,249 − used) is loop-out slack in the
  design; no linearization.
- Order staples as an equimolar pool if available, otherwise plates.
- Review CSVs: `cube{8,16,32}_staples.csv` (sequences, GC%, Tm,
  hairpin/homodimer screen). All sequences are checked: 0 wildcards;
  designed-pair complementarity verified (mismatches = 0).

## Design and verification

- Generator: `build_cube.py`. Calibrated Euler orientation
  (`R = Ry(yaw) Rx(-pitch) Rz(roll)`, local z = helix axis); rolls
  optimized per vertex for close, orientation-valid crossovers.
- 12 edges per cube, each a 6-helix bundle. Intra-edge U-staples cover
  the central region; 48 vertex-linker strands per cube tie adjacent
  edges' terminal 8-nt domains together at the corners (one linker per
  helix end at most).
- Numerical verification (`cube_check.py`) after minimisation:

| Cube | Mean vertex error (rigid-aligned) | Max vertex error | Occupancy |
| --- | --- | --- | --- |
| 8 | 0.38 nm | 0.43 nm | 99.5% |
| 16 | 0.30 nm | 0.40 nm | 99.9% |
| 32 | 0.31 nm | 0.41 nm | 100.0% |

These are direct numerical comparisons of the eight intended vertex
coordinates with the folded structure (Kabsch-aligned), not visual
estimates.

## Caveats

- The 8-nm cube's intra-edge staples are sparse (central segment only
  4 nt per phase, 16-nt oligos); the 16/32-nm designs have full central
  coverage and 16–32-nt oligos. Full-scale relax stability runs are in
  progress and will be appended to `simulations/cubes_README.md`.
- 48 linkers per cube leave 48 of 144 vertex helix-ends (1/3) unlinked;
  all are terminal 8-nt overhangs, which may fray but don't compromise
  the edge network.
