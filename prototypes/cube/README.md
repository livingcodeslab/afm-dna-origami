# 6HB cube prototypes — generator + validation (NOT order-ready)

Three cube candidates were generated (8.2, 16.0, 32.0 nm edge) using
12 six-helix-bundle edges and vertex crossovers. The numerical checker
verifies that the intended cube geometry is realized and that the
designed staple pairs are complementary. **These prototypes are not
released for synthesis.** The scaffold-routing and vertex physics are
not yet good enough for an order.

## What is verified

- `cube_check.py` maps scaffold domains to oxDNA base indices, measures
  the eight vertex positions against the design, and scores designed-
  pair hydrogen-bond occupancy. After minimisation (seed 42 for 8/32,
  seed 3 for 16):

| Nominal edge | Mean vertex error (rigid-aligned) | Occupancy |
| --- | --- | --- |
| 8.2 nm | 0.38 nm | 99.7% |
| 16.0 nm | 0.29 nm | 99.9% |
| 32.0 nm | 0.31 nm | 100.0% |

- All three scaffold routes use M13mp18 with a manageable loop-out
  budget, and all staple sequences are wildcard-free and complementary
  (0 mismatches).
- The generator uses the calibrated scadnano Euler convention
  `R = Ry(yaw) Rx(-pitch) Rz(roll)`; scans over roll angles maximize
  close, orientation-valid vertex linkers.

## Why the cubes are not released

1. **Crossover geometry is not a valid 6HB junction.** Scaffold
   handoffs between adjacent edge helices measure 1.7–3.3 nm even
   within a bundle. A covalent crossover needs backbone atoms close to
   bonding distance. This is the dominant artifact in the long
   relaxations and it makes the “folding” results an upper bound, not a
   buildability demonstration.
2. **Some scaffold jumps are long.** The original edge-trail routing
   left direct scaffold links of ~10–34 nm at trail boundaries.
3. In 300 K relax runs, the cubes hold together (96–98% designed pairs)
   but settle with mean vertex errors of roughly 1 nm (8 nm cube), 2 nm
   (16 nm cube), and 3 nm (32 nm cube). That is corner compliance, not
   the rigidity these designs need.
4. A split-scaffold variant (one scaffold fragment per edge, modeling
   ideal slack loop-outs) was also tested; it gave the same vertex
   errors, so the problem is the junction/linker geometry, not only
   scaffold tension.

## What to do before ordering any cube

- Use proper 6HB/honeycomb junction routing: helix roll and crossover
  phases must be chosen so scaffold and staple crossovers connect
  atoms, not just domains in the design file.
- Make a single continuous M13 path with realistic loop-out lengths
  (and no direct >~1 nm backbone jumps), then re-run `cube_check.py`
  and a long relax.
- Alternatively generate the mesh with a dedicated tool (ATHENA /
  DAEDALUS-class) and use the same numerical checks.

## Contents

- `build_cube.py` — parameterized prototype generator (8/16/32; seed 42
  for 8/32, seed 3 for 16). Writes `designs/cube*.sc`, `orders/`
  snapshots and `simulations/cube*/` **relative to this directory** when
  run from here; `--out-tag` can redirect output.
- `cube_check.py` — numerical verifier (edge-vertex correspondence,
  occupancy).
- `cube{8,16,32}.sc` — candidate scadnano documents for development.
- `cube{8,16,32}_staples.csv/.idt` and `ORDER_SNAPSHOT_NOT_READY.md` —
  sequence snapshots only, **not approved for ordering**.

The verified, order-ready designs remain the L and T1-DEER documented
in `orders/README.md`.
