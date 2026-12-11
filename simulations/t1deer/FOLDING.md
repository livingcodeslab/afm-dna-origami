# Simulated folding — T1-DEER triangle (oxDNA)

The 2,410-nt synthetic-scaffold triangle (Shirt-Ediss et al., Nat. Commun.
2026, Zenodo 17273773, triangle.zip member `triangle/T1-DEER.sc`) — 66
staples, 20–44 nt, 2,232 designed scaffold–staple pairs — run through the
same pipeline as the large sharp triangle.

## Pipeline

- `build_t1deer.py` imports the deposited scadnano design, verifies the
  scaffold sequence against `orders/t1-deer-scaffold.fasta` and the full
  staple set against `orders/t1-deer-staples.csv` (exact match), and
  exports oxDNA topology/configuration plus `designed_pairs.txt`.
- The deposited design is already nearly pre-folded on the canvas: worst
  vertex jumps are only ~10–15 nm (vs ~400 nm in the large sharp
  triangle), so no geometric pre-fold is needed.
- Minimisation (`input_min`, 5k steps) brings the designed-pair occupancy
  to 2,034/2,232 (91%) and energy to −1.75/base.
- Relaxation (`input_relax`, CUDA, 300 K, sequence-averaged model,
  `max_backbone_force = 5`, gentle default far force): all vertex bonds
  close within the first ~3×10^5 steps; designed-pair occupancy holds at
  ~91%.
- `render3d.py` exports PDB (one CA per nucleotide, chain per strand) and
  3D scatter renders.

## Result

The full 2e7-step relaxation (~11 h) completes with **91.2% of designed
pairs hydrogen-bonded** (stable 91.1-91.5% plateau over the final frames),
all backbone bonds closed (worst 1.4 nm), energy -1.19/base. The frame
holds a flat, hollow triangular outline of ~50-60 nm throughout — no
peeling, no collapse, no explosion. This is consistent with the design
being scaffold-sequence-selected for folding performance and supports the
order (staples as a set + separate synthetic ssDNA scaffold quote, see
`orders/README.md`).

## Files

- `simulations/t1deer/t1deer_folding_3d.png` — 3D render of the folded
  state (scaffold red, staples blue)
- `simulations/t1deer/t1deer_folding.pdb` — interactive PDB
- `simulations/t1deer/trajectory_relax.dat` — folding trajectory
- `simulations/t1deer/input_min`, `input_relax`
