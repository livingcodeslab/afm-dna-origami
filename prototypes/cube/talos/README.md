# TALOS 6HB cube designs (automated wireframe generator)

These are the automatically routed 6HB cube designs produced by **TALOS**
(Hyungmin Jun, MIT), which superseded the hand-rolled junction attempts in
`../hand-rolled/`. TALOS uses its own scaffold/junction algorithms; the
sequence CSV, caDNAno JSON and CanDo CNDO files are from the official
source, built here with a gfortran compatibility patch.

**Status: topologically and energetically promising, but dynamic
validation is not clean and the cube snapshots are NOT cleared for
ordering.** See `../README.md` first.

## Designs generated

| Name | Edge | Edge length | Scaffold | Staples |
| --- | --- | --- | --- | --- |
| D1 | 42 bp (2 turns) | 14.28 nm | 2,904 nt (M13) | 72 |
| D2 | 63 bp (3 turns) | 21.42 nm | 4,416 nt (M13) | 113 |
| D3 | 84 bp (4 turns) | 28.56 nm | 5,928 nt (M13) | 144 |

Source files for each are in `sources/` (CNDO, caDNAno JSON, sequence
CSV). D4/D5 were not generated here: TALOS assigns 7,440 / 8,952 nt
scaffolds (ss8064 / lambda), which are not our M13 supply.

The scaffold rows are one M13mp18 sequence segment starting at base 1629
of the NEB corrected record (verified against `scadnano.m13()`), so the
unused M13 bases form a single loop-out. Staple sequences are unique and
fully complementary to the scaffold route.

## Files per design (`D1/`, `D2/`, `D3/`)

- `c.top`, `c.dat` — tacoxDNA (CanDo converter) initial configuration.
- `min.dat` — oxDNA minimization (10,000 steps, CPU).
- `final.dat` — last saved frame of the 300 K production run (D1 full
  2x10^6 steps; D2/D3 were stopped early during the same run).
- `input_min.txt`, `input_relax.txt` — the exact inputs used.
- `talos_designed_pairs.txt` — 1-based base-index pairs in tacoxDNA order.
- `energy_min.dat` / `energy_final.dat` — not retained; re-run to
  regenerate. `trajectory_*` likewise.

## Validation results

After minimization (tacoxDNA conversion + oxDNA minimization):

| Design | Designed pairs | Occupancy | CNDO dNode centroid RMSD |
| --- | --- | --- | --- |
| D1 | 2,904 | 100.0% | 0.10 nm mean / 0.28 nm max |
| D2 | 4,416 | 100.0% | 0.10 nm mean / 0.32 nm max |
| D3 | 5,928 | 100.0% | 0.09 nm mean / 0.31 nm max |

After the 300 K production runs (D1 full 2e6 steps; D2 1.8e6; D3 1.3e6):

| Design | Occupancy | dNode RMSD, mean / max |
| --- | --- | --- |
| D1 | 99.3% | 3.94 / 11.64 nm |
| D2 | 99.4% | 4.95 / 79.97 nm (max is a PBC unwrap outlier) |
| D3 | 99.6% | 5.30 / 15.86 nm |

So the designs are topologically sound and minimize correctly, but the
oxDNA 300 K dynamics expand/breathe well beyond the CNDO target (while
keeping most Watson–Crick pairs). The shape is not validated as rigid
at room temperature in this model. Next steps: test in CanDo (the
native elastic model), check sensitivity to salt/temperature, and if
ordering is desired, use the measured geometry as a flexible-envelope
bound. Do not treat the old order-table snapshots as released.

## Reproducing

Build TALOS (Linux/gfortran) once:

```sh
cd prototypes/cube/talos
TALOS_SRC=/path/to/TALOS-build ./build_talos.sh
```

The patch `talos-gfortran.patch` fixes VMS/Intel Fortran extensions,
enables the caDNAno/CanDo outputs, and disables the multi-GB Tecplot
file. It was tested with gfortran 13.

Generate a design, then convert and simulate (examples in `D1/`):

```sh
TALOS_SRC=/path/to/TALOS ./run_talos.sh 1 /tmp/talos_D1_out
# convert the CNDO with tacoxDNA's CanDo_oxDNA.py, copy .top/.oxdna
python tacoxDNA/src/CanDo_oxDNA.py /tmp/talos_D1_out/*_16_CNDO.cndo -b 100
# minimization, then relax with input_min.txt / input_relax.txt in D1/
```

`talos_analyze.py <base> <top> <conf>` reports occupancy and
PBC-aware CNDO dNode centroid RMSD; `<base>` is the path without the
`_16_CNDO.cndo` suffix. It is used to produce the numbers above.

## Feedback loop for design iteration

Two tools make each design iteration a repeatable loop:

- `mesh_cuboid.py A B C out.ply` generates the TALOS surface mesh for an
  A×B×C lattice of unit cubes sharing faces (hollow surface grid). Examples:
  1×1×1 = 8 vertices / 12 edges / 6 faces; 2×1×1 = 12 / 20 / 10;
  2×2×1 = 18 / 32 / 16; 2×2×2 = 26 / 48 / 24.
- `mesh_polycube.py OUT.ply --preset NAME | --voxels "x,y,z;..." | --file FILE`
  generates any face-connected polycube (L/T/stair/3D corner/ring ...) boundary
  mesh, with manifold and Euler checks and a rough scaffold estimate; the same
  options (`--preset`, `--voxels`, `--vox-file`) are accepted directly by
  `network_pipeline.py`.
- `network_pipeline.py --size A B C --name NAME --out DIR` runs the full loop:
  mesh -> TALOS -> tacoxDNA -> oxDNA minimization -> sequence verification
  (M13 slice + Watson–Crick pairs) -> `talos_analyze.py` (occupancy + dNode
  correspondence) -> `render_vis.py` (multi-view ball-and-stick PNG).
  It also writes `metrics.json` and `analysis_min.txt`.
- `render_vis.py CONF TOP OUT.png` is the readable renderer: thick shaded
  atoms/bonds, depth cueing, orthographic panels (`iso,front,top,side`),
  optional `--zoom x,y,z,r` close-up, and a corner close-up inset.
- `talos_trajectory.py BASE TOP trajectory.dat out_prefix` scores every frame
  of a relax trajectory (pair occupancy, rigid-aligned dNode RMSD, extent,
  Rg) and plots the time series.

Note: TALOS's CNDO leaves unpaired T vertex spacers at coincident coordinates
with their neighbours. tacoxDNA copies them literally, which can make oxDNA's
first stacking call divide by zero. `network_pipeline.py` detects exact
zero-length bonded pairs and applies a tiny deterministic 0.005 (oxDNA unit)
jitter before minimization; the minimizer then resolves the junction.
The saved `c.dat` remains the untouched conversion.

## Cube networks

A network shares the edges of the face between neighbouring cubes.  For a
2×1×1 domino (two cubes sharing one face) the surface mesh has 12 vertices
and 20 edges instead of 24; the shared face ring is four shared edges.

| Network | Vertices | Edges | Scaffold nt | Staples | Scaffold |
| --- | --- | --- | --- | --- | --- |
| 1×1×1 (D1) | 8 | 12 | 2,904 | 72 | M13 (7,249) |
| 2×1×1 (domino211) | 12 | 20 | 5,000 | 120 | M13 |
| 2×2×1 slab | 18 | 32 | 7,896 | 192 | ss8064 (8,064) only |
| 2×2×2 | 26 | 48 | 11,760 | 288 | lambda (48,502) |
| Nested cube (tesseract, TALOS #43) | 16 | 32 | 13,552 | 336 | lambda |

Scaffold cost is ≈250 nt per 42-bp 6HB edge, so M13 caps a single-scaffold
design at ~29 edges.  That fits exactly one cube (12) or a domino (20), but
not the 2×2×1 slab (32 edges): the next architecture step needs the standard
8,064-nt p8064 scaffold.  Per-cell edge cost falls with sharing:
12 edges/cell (1×1×1) -> 10 (2×1×1) -> 8 (2×2×1) -> 6 (2×2×2).

**Domino211 (2×1×1, 42-bp edges, M13).**  After minimization:
5,000 designed pairs, 100.0% occupancy, 0.10 nm mean / 0.57 nm max CNDO
dNode RMSD, extent 44.5 × 27.0 × 27.0 nm, energy −1.781 per nt.  The
scaffold is the 5,000-nt M13 slice at offset 1629 and all 5,000 pairs are
Watson–Crick.  See `networks/domino211/` for the source files, the min
renders (`vis_min.png`, close-ups) and the 300 K dynamics results
(`dynamics_2e6.csv`/`.png`, `analysis_2e6.txt`, `metrics_2e6.json`,
`vis_2e6.png`).

Visual feedback on the D1 cube is in `D1/vis_min.png` (100% pairs, clean
wireframe) and `D1/vis_final.png` (the swollen 2×10^6-step state).

### Dynamics comparison (300 K, oxDNA1, Langevin, dt=0.005)

| Design | min: occupancy / dNode RMSD / extent | 100k steps | 2e6 steps |
| --- | --- | --- | --- |
| D1 1×1×1 | 100% / 0.10 nm / 25.7 nm | 99.66% / 2.46 nm / 33×34×33 nm | 99.31% / 3.94 nm / 35×36×36 nm |
| domino211 (flat) | 100% / 0.10 nm / 44.5 nm | 99.66% / 2.72 nm / 59×40×38 nm | 99.14% / 4.65 nm / 57×39×43 nm |
| domino211m (mitered) | 100% / 0.08 nm / 47.2 nm | 99.73% / 1.64 nm / 51×33×33 nm | — |
| tetra42 (tetrahedron) | 100% / 0.12 nm / 22.8 nm | 99.72% / 2.00 nm / 29×27×24 nm | — |
| octa42 (octahedron) | 100% / 0.10 nm / 29.9 nm | 99.76% / 2.62 nm / 35×34×33 nm | — |
| cube111m (mitered cube) | 100% / 0.08 nm / 28.3 nm | 99.49% / 1.17 nm / 30×30×29 nm | — |
| tricube42 (braced cube) | 99.75% / 0.08 nm / 26.5 nm | 99.73% / 3.58 nm / 41×40×37 nm | — |
| L3 (3-cube planar L, ss8064) | 100% / 0.44 nm / 48.2×48.2×28.7 nm | 99.66% / 2.50 nm / 55.6×54.8×40.0 nm | — |

At 100k steps the two-cell domino has distorted by almost the same RMSD as the
single cube (2.72 vs 2.46 nm) and its bounding box expanded ~30% in x and
~40% in y/z.  In both cases the pair occupancy stays above 99.6%: the DNA
duplexes remain intact while the wireframe joints breathe.  The Rg only grows
from 19.1 → 20.2 nm (domino) and 14.9 → 15.4 nm (D1): the distortion is
corner/edge flexure, not uniform swelling.  So sharing the face does **not**
by itself suppress the room-temperature flexibility in oxDNA1.  The
mitered-junction variant (domino211m, 60–62 bp edges, 6,200-nt scaffold,
148 staples, 264 unpaired scaffold nt) is the next iteration: same shared
face, but the corners are cut/mitered instead of flat loops.  At 100k steps it
distorts noticeably less than the flat domino and the single cube: mean dNode
RMSD 1.64 nm vs 2.72 nm (flat domino) / 2.46 nm (D1), with extents 50.7×32.7×32.9 nm
from a 47.2×29.6×31.0 nm design.  So junction geometry, not cell count alone,
is the main lever on room-temperature shape stability in oxDNA1.

The flat domino is the only network taken to 2e6 steps, and its 100k numbers
above were preliminary.  Over 100k → 2e6 the box growth plateaus (mean-extent
ratio 1.39 → 1.41, per-frame extents steady in 51–61 × 36–43 × 37–43 nm,
Rg 20.2 → 19.6 nm) while internal creep continues: mean dNode RMSD 2.72 →
4.65 nm, occupancy 99.66 → 99.14% (17 → 43 of 5,000 pairs outside the HB
window), potential −1.471 → −1.466 per nt (min −1.781).  So the flat-domino
swelling is a bounded steady state rather than a runaway; the joints keep
breathing.  Curve: `networks/domino211/dynamics_2e6.png`.

The architectural lesson so far: scaffold cost per cell improves with shared
faces (12 → 10 → 8 → 6 edges/cell for 1, 2, 4, 8 cells), but the weak points
are the junctions.  The cleanest comparison is flat cube (D1) vs mitered cube
(cube111m), same 1×1×1 shape and 12 edges, only the vertex mode differs: 100k
mean RMSD drops 2.46 → 1.17 nm and extent growth 1.31 → 1.05.  Isostatic
trusses (tetra 2.00 nm / 1.19×, octa 2.62 nm / 1.16×) also do better than the
unbraced cube; a triangulated cube with 5-arm vertices is worse (3.58 nm /
1.46×) because those junctions are strained.  Most promising next steps:
mitered joints on the larger networks (the mitered domino is already 1.64 nm
/ 1.08×) and double-layered or extra-crossovers at vertices; the 2×2×1 slab
needs p8064 rather than M13.

The tricube result is a caution: although its 1-skeleton is isostatic
(Maxwell count 3V-6 = E = 18), its six 5-arm vertices are not clean TALOS
junctions (13 pairs already sit just outside the HB cutoff after
minimization) and it distorts fastest of all (3.58 nm at 100k steps).
Bracing only pays off when the junctions are well designed; the mitered
4-arm/3-arm domino corners are the best result so far (1.64 nm).

Arbitrary polycube tests live in `networks/L3/` (3-cube planar L, 7,688-nt
ss8064 scaffold; 100k result above) and `networks/corner4/` (4-cube 3D corner,
10,236-nt placeholder lambda-length scaffold; 100% pairs / 0.60 nm at min);
see `networks/README.md`.
