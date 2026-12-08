# Simulated folding — 2D sharp triangle (oxDNA)

Status: relaxation in progress; this file records the pipeline, the
intermediate results, and how to reproduce/extend them.

## Pipeline

1. **Export** (`build_triangle.py`): the caDNAno route is imported with
   scadnano, the M13 p7249 scaffold is assigned (register: route base 0 =
   NEB M13mp18 record position 5588; verified against NEB's corrected
   record), 18 vertex-hinge bases are assigned `T`, and the design is
   exported to scadnano/IDT/oxDNA formats plus the designed-pairs list.
2. **Geometric pre-fold** (`pre_fold_triangle.py`): the flat caDNAno canvas
   (three side-strips end-to-end, joined by 17 vertex mega-jumps) is
   assembled into the triangular frame before simulation:
   - the backbone is cut at the 17 mega-jump bonds; the route falls into 5
     scaffold segments (G1, h0, G2, side-2, side-3);
   - correspondences between segments come from (a) scaffold mega-jump
     endpoints, (b) corner-staple pieces (walk inward from each cut to the
     nearest paired scaffold base), and (c) **weld staples** — every staple
     backbone bond whose two designed partners lie on different segments
     (these include the *seam* staples, e.g. 2DST-025/-063/-118/-185/-207,
     which weld G1 to G2 across the canvas col-1048 plane on every helix);
   - segments are placed by Kabsch alignment of their anchor
     constellations with a clash-avoiding translation scan; side-1's two
     halves are placed through the seam (not the corner), and S3's twist
     about its first corner is refined to close its second corner.
3. **Minimisation** (`input_min_pf`, CPU, `sim_type = min`,
   `max_backbone_force = 5`, 20k steps): resolves scadnano's short
   crossover contacts and the pre-fold's residual strain. After min:
   **7060/7152 (98.7%) of designed pairs hydrogen-bonded**, energy
   -1.17/base; worst remaining bonds localized at one corner, the h0
   junction and the scaffold nick (14-28 nm).
4. **Relaxation** (`input_relax_pf`, CUDA, `interaction_type = DNA`,
   `max_backbone_force = 5`, `max_backbone_force_far = 0.1` (~5 pN),
   Langevin 300 K, dt = 0.005): closes the remaining vertex bonds and
   equilibrates the frame.
5. **Analysis** (`analyze_folding.py`): hydrogen-bond occupancy of the
   7,152 designed pairs (oxDNA HB geometry criterion: base sites
   pos + 0.4*a1 within (0.277, 0.784) oxDNA units), per-staple
   occupancy, and a PCA-projected outline image
   (`folding_outline.png`, expected: ~127 nm triangle).

## Results so far

- The pre-fold assembles a recognizable triangular frame from the flat
  canvas with designed pairs preserved exactly; two corners and the
  G1-G2 seam close to ~2 nm, the remaining corner to ~29 nm.
- After minimisation: 98.7% designed pairs bonded, energy -1.17/base.
- Relaxation (in progress) shows the frame with all backbone bonds closed
  except the scaffold nick (16.6 nm and closing) at the last check;
  pair occupancy breathes around ~58% at 300 K in the sequence-averaged
  model while the last corner re-zips. The projected outline measures
  ~126 x 111 nm, consistent with the ~127 nm design.

## Caveats

- `interaction_type = DNA` (sequence-averaged) is used for the folding/
  relaxation stage, per the oxDNA authors' own protocol for exotic
  cadnano files; the production/stability stage should use `DNA2`
  (sequence-dependent, salt) at 303 K (the paper's 30 C AFM condition;
  note oxDNA models monovalent salt only — the paper's TANa buffer has no
  Mg either).
- oxDNA CUDA with the default double precision wastes ~16x throughput on
  GeForce GPUs; all runs here use `backend_precision = float`.
- The 18 vertex-hinge bases are assigned `T` (see order manifest); the
  simulation uses those same sequences, so the computational result
  corresponds to the manifest.
