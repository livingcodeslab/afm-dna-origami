# Simulated folding — L-shape (oxDNA)

The first custom design in this repo: a broad-outline L
(~148 x 132 nm, ~26-27 nm arms, notch ~105 x 107 nm) on the
Thermo Fisher M13mp18 (7,249 nt, circular) scaffold. 6,560 bases used
(689-nt loop-out); 205 staples, 24-32 nt; 6,472 designed pairs
(complementarity verified, no duplicates). See orders/L_shape_ORDER.md.

## Pipeline

- `build_L.py`: bounding rectangle via scadnano's `origami_rectangle`
  (50 x 26 grid, seam inside the vertical arm), notch carved by domain
  truncation; exports scadnano/oxDNA/IDT artifacts plus designed pairs.
- Flat design (standard crossovers only; no vertex jumps) -> no pre-fold.
- Minimisation (5k steps): **100% designed pairs hydrogen-bonded**,
  energy -1.51/base.
- Relaxation: CUDA, 300 K, sequence-averaged model, relax force on,
  2e7 steps (~25 h).

## Result

The full run completes with **99.7% of designed pairs hydrogen-bonded**
(stable 99.6-99.8% plateau over the final frames), all backbone bonds
closed (worst 1.4 nm), energy -1.20/base. The L outline holds throughout:
no collapse, no peeling, no explosion. The design is validated as-is for
ordering; a DNA2/salt production run at 303 K remains optional for a
definitive stability number.

## Files

- `L_design_flat.png` — flat-canvas design render
- `L_folding_3d.png` / `L_folding.pdb` — early equilibrated state
- `L_folding_final_3d.png` / `L_folding_final.pdb` — final state
