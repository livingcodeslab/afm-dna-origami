# 6HB cube prototypes — NOT order-ready

This directory contains two attempts at a 3D DNA-origami cube. Neither is
released into `orders/`. The order-ready designs remain the L and T1-DEER.

## Contents

- `talos/` — **the useful attempt**: complete 6HB wireframe cube designs
  generated automatically by TALOS, with verified CNDO topology, full
  M13 scaffold sequence and all staple sequences. It includes the
  gfortran compatibility patch, conversion scripts, source design files,
  oxDNA inputs, and measured results for three sizes (14.28, 21.42,
  28.56 nm edge). Start with `talos/README.md`.
- `hand-rolled/` — our first custom generator. Its junction geometry is
  not physically valid (direct scaffold crossovers of 1.7–3.3 nm and
  some long scaffold jumps), so only retained as a record of what was
  tried and the numerical checks that rejected it.

## Current verdict

The TALOS designs convert cleanly (tacoxDNA can parse CNDO) and minimize
to essentially exact CNDO geometry with **100% of designed base pairs**
intact. However, 300 K oxDNA runs expand/breathe well beyond the target
geometry while retaining most pairs. That is not a validated rigid cube,
so the design should not be ordered on the strength of the minimisation
metric alone. The TALOS files are a good starting point for CanDo/oxDNA
comparison and for a stiffer junction / lower-temperature study.

## Update — cube networks and readable renders

The TALOS pipeline now has a one-command iteration loop
(`talos/network_pipeline.py`), a readable ball-and-stick renderer
(`render_vis.py` at the repo root), and per-frame trajectory metrics
(`talos/talos_trajectory.py`).  A 2×1×1 shared-face domino was designed
on M13 (5,000-nt scaffold, 120 staples, 20 edges) and minimized to 100%
of its 5,000 designed pairs (0.10 nm dNode RMSD); a mitered-junction
variant (6,200-nt scaffold, 148 staples, 5,936 pairs) minimized to
0.08 nm.  Their 300 K oxDNA1 dynamics and the scaffold budget for larger
networks (2×2×1 → p8064; 2×2×2 → lambda) are documented in
`talos/README.md` and `talos/networks/README.md`.  Both remain
prototypes, not order-ready designs.
