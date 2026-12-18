# TALOS cube networks and truss shapes — iteration log

Everything here is produced by `../network_pipeline.py` (mesh -> TALOS ->
tacoxDNA -> oxDNA minimization -> sequence verification -> `talos_analyze.py`
-> `render_vis.py`).  Each design directory has `sources/` (CNDO, caDNAno
JSON, sequence CSV), `c.top`/`c.dat` (tacoxDNA conversion), `min.top`/
`min.dat` (10k-step oxDNA minimization), `talos_designed_pairs.txt`,
`metrics.json`, `analysis_min.txt`, and renders (`vis_min.png`, close-ups,
`hero_min.png`, and the space-filling `spacefill_min.png`).  Where a
100k-step 300 K run was scored the directory also has
`dynamics_100k.csv`/`.png`, `t100k.dat`, `analysis_100k.txt`,
`metrics_100k.json` and `vis_100k.png`.  `domino211/` is the only design run
past 100k steps: its 100k files are the preliminary result, and
`dynamics_2e6.csv`/`.png`, `t2e6.dat`, `analysis_2e6.txt`, `metrics_2e6.json`,
`vis_2e6.png` are the long-time (2e6-step) result.

| Directory | Shape | Cells / faces | Vertices / edges | Scaffold | Staples | Min occupancy / dNode RMSD | 300 K oxDNA1 dynamics |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `D1` (in `../`) | cube | 1 cell, 6 square faces | 8 / 12 | 2,904 nt M13 | 72 | 100% / 0.10 nm | 99.66% / 2.46 nm mean, 33×34×33 nm |
| `domino211/` | 2×1×1 shared face | 2 cells | 12 / 20 | 5,000 nt M13 | 120 | 100% / 0.10 nm | 100k: 99.66% / 2.72 nm mean, 59×40×38 nm (preliminary); **2e6: 99.14% / 4.65 nm mean, 57×39×43 nm** |
| `domino211m/` | 2×1×1 shared face, mitered joints | 2 cells | 12 / 20 | 6,200 nt M13 | 148 | 100% / 0.08 nm | 99.73% / 1.64 nm mean, 51×33×33 nm |
| `tetra42/` | tetrahedron (all triangles) | 4 triangular faces | 4 / 6 | 1,452 nt M13 | 36 | 100% / 0.12 nm | 99.72% / 2.00 nm mean, 29×27×24 nm |
| `octa42/` | octahedron (all triangles) | 8 triangular faces | 6 / 12 | 2,904 nt M13 | 72 | 100% / 0.10 nm | 99.76% / 2.62 nm mean, 35×34×33 nm |
| `cube111m/` | cube, mitered joints | 1 cell | 8 / 12 | 3,704 nt M13 | 86 | 100% / 0.08 nm | 99.49% / 1.17 nm mean, 30×30×29 nm |
| `tricube42/` | triangulated cube (6 face diagonals) | 6 square faces, each split | 8 / 18 | 5,112 nt M13 | 127 | 99.75% / 0.08 nm | 99.73% / 3.58 nm mean, 41×40×37 nm |
| `slab221/` | 2×2×1 shared faces | 4 cells | 18 / 32 | 7,896 nt ss8064 | 192 | design only | not run (needs p8064) |

`D1` lives in the parent directory; the rest are in this directory.
`slab221/sources/` holds the TALOS design files only.
Measured TALOS designs that did not fit a single M13 strand and were not
stored: 2×2×2 cube = 11,760 nt scaffold, 288 staples; TALOS #43 nested cube
= 13,552 nt scaffold, 336 staples (both need lambda-scale scaffold).

## Rigidity principle (Maxwell count)

For pin-jointed 3D frames, floppy modes = 3V - 6 - E:

| Frame | V | E | 3V-6 | floppy modes |
| --- | --- | --- | --- | --- |
| cube (unbraced) | 8 | 12 | 18 | 6 |
| 2×1×1 domino | 12 | 20 | 30 | 10 |
| 2×2×1 slab | 18 | 32 | 48 | 16 |
| 2×2×2 | 26 | 48 | 72 | 24 |
| tetrahedron | 4 | 6 | 6 | 0 |
| octahedron | 6 | 12 | 12 | 0 |
| triangulated cube | 8 | 18 | 18 | 0 |

Plain cube grids share faces but stay under-braced; only triangulation makes
the 1-skeleton isostatic.  TALOS accepted the tetrahedron (6 edges, 1,452 nt),
the octahedron (12 edges, 2,904 nt) and a triangulated cube (6 face diagonals,
18 edges, 5,112 nt; all still fit M13).  At 100k steps the isostatic shapes
grow less than the plain cube: tetrahedron extent ratio 1.19, octahedron 1.16,
mitered domino 1.08 vs plain cube 1.31, flat domino 1.39, triangulated cube
1.46.  The flat domino extended to 2e6 steps holds the same ratio (1.41), so
its box growth has plateaued.  The triangulated cube is the exception because
its six 5-arm vertices
are not clean TALOS junctions (99.75% pair occupancy after min; 13 pairs sit
just outside the HB cutoff at 0.81–1.09 oxDNA units) and it distorts fastest.
So both geometry (triangulation) and junction quality matter.  The cleanest
controlled comparison is flat cube (D1) vs mitered cube (cube111m): same
1×1×1 shape, same 12 edges, only the vertex mode differs; 100k RMSD drops from
2.46 to 1.17 nm and the relative box growth from 1.31 to 1.05.  Mitered
joints are the strongest single lever found so far.

## domino211 long-time run (2e6 steps, 300 K)

The 100k numbers in the table for `domino211/` were preliminary; it is the
only network taken to 2e6 steps (20 frames, `input_relax.txt`,
`print_conf_interval = 1e5`).

| step | occupancy | dNode RMSD mean / max | extent (nm) | growth vs min | potential / nt |
| --- | --- | --- | --- | --- | --- |
| min | 100.00% | 0.10 / 0.57 nm | 44.5×27.0×27.0 | 1.00 | −1.781 |
| 100k | 99.66% | 2.72 / 10.96 nm | 58.6×40.4×38.4 | 1.39 | −1.471 |
| 2e6 | 99.14% | 4.65 / 11.89 nm | 56.9×39.2×42.7 | 1.41 | −1.466 |

Box growth has plateaued: the mean-extent ratio moves only 1.393 → 1.408
(+1%) between 100k and 2e6, and the per-frame extents stay in 51–61 (x),
36–43 (y), 37–43 (z) nm — the swollen state is a steady envelope, not a
runaway expansion.  The cost is slow internal creep: mean dNode RMSD climbs
2.72 → 4.65 nm and occupancy drifts 99.66 → 99.14% (17 → 43 of the 5,000
pairs outside the HB window).  Rg moves 20.2 → 19.6 nm (frame range
18.9–20.2 nm), so it is still corner/edge flexure rather than swelling.
Axis growth ratios at 2e6: x 1.28, y 1.45, z 1.58.

Anomalies checked while scoring the trajectory:

- The per-frame max RMSD spikes once to 20.2 nm at 1.7e6, on a contiguous
  4-dNode block, then relaxes to 11.9 nm by 2e6.  Both the graph unwrap and
  the anchor unwrap give the same 20.21 nm, so it is a real local distortion,
  not a PBC artifact.
- `../talos_analyze.py` unwraps dNode centroids relative to centroid 0 only,
  which fails on a configuration that straddles the box boundary: on the
  domino211 100k frame it reports 80.06 nm max, while the full backbone+pair
  graph unwrap in `../talos_trajectory.py` gives 10.96 nm.  The published
  100k and 2e6 numbers come from the graph unwrap; the 2e6 final frame unwraps
  cleanly under both (4.65 nm mean / 11.9 nm max), so `analysis_2e6.txt` and
  `dynamics_2e6.csv` agree.

## Runtime notes

`../network_pipeline.py --ply FILE --name NAME --out DIR [--vertex 2]` runs
the whole loop.  `../talos_trajectory.py BASE TOP trajectory.dat PREFIX`
scores every recorded frame (occupancy, PBC-unwrapped rigid-aligned dNode
RMSD, extents, Rg).  The oxDNA relax input is `../D1/input_relax.txt`
(CUDA, `backend_precision=float`, 300 K Langevin, dt=0.005, 2e6 steps).
`../render_vis.py CONF TOP OUT.png --pairs talos_designed_pairs.txt --views
iso,front,top,side --width 1300 --height 650 --title TEXT` builds the 4-view
panels used for `vis_100k.png`/`vis_2e6.png`.  `../../../../render_spacefill.py
CONF TOP OUT.png --pairs talos_designed_pairs.txt --views iso,front,top,side
[--radius 0.55] [--zoom x,y,z,r] --title TEXT` is the space-filling (CPK)
renderer of the same frames: one shaded sphere per nucleotide at the base site
(pos + 0.4*a1), z-buffered, scaffold red / staples blue.  It gives the
external-surface view — solid ~2 nm duplex tubes with the grooves still
visible — and is used for `spacefill_min.png`, `spacefill_100k.png`,
`spacefill_2e6.png` and `cube111m/spacefill_cube111m_closeup.png`; keep
`render_vis.py` ball-and-stick when strands or base pairs must be traced.
`summarize_dynamics.py` still
builds `dynamics_compare.png` from the `dynamics_100k.csv` files only (the
cross-design 100k comparison, left as is); long-time curves are plotted per
design, so far only `domino211/dynamics_2e6.png`.

## Scaffold size / loop-out discussion

See `../SCAFFOLDS.md` for: per-design M13 loop-out sizes (simulations
currently omit the unused scaffold segment), when multiple M13 copies or
p8064 are appropriate, and why native lambda DNA (dsDNA) is not a
plug-and-play scaffold.

## Arbitrary cube-based (polycube) structures

`../mesh_polycube.py` turns any face-connected set of unit cubes (a polycube)
into the TALOS boundary quad mesh.  The 1-skeleton is the cube-edge wireframe
(shared face edges are included; Euler characteristic and manifoldness are
checked).  TALOS then routes 6HB edges exactly as for the boxes.

Ways to give the voxels:

```sh
# preset shape -> PLY
.venv/bin/python prototypes/cube/talos/mesh_polycube.py out.ply --preset corner4
# inline voxel list "x,y,z;x,y,z;..."
.venv/bin/python prototypes/cube/talos/mesh_polycube.py out.ply \
    --voxels "0,0,0;1,0,0;0,1,0;0,0,1"
# from a text file (one "x y z" per line, # comments) or JSON {"voxels": [[x,y,z],...]}
.venv/bin/python prototypes/cube/talos/mesh_polycube.py out.ply --file shape.txt
```

The same inputs work directly in the full loop:

```sh
.venv/bin/python prototypes/cube/talos/network_pipeline.py \
    --preset L3 --name L3 --out prototypes/cube/talos/networks/L3
.venv/bin/python prototypes/cube/talos/network_pipeline.py \
    --voxels "0,0,0;1,0,0;0,1,0;0,0,1" --name corner4 --out .../corner4
```

Presets: `L3` (planar L, 3 cubes), `corner4` (3D corner, 4 cubes), `T4`
(planar T), `stair4`, `L5`, `slab6` (3×2 solid), `ring8` (3×3 minus centre,
genus 1).

### Scaffold budget for arbitrary polycubes (TALOS, flat vertex, 42 bp)

| Shape | Cubes | V / E | TALOS scaffold (nt) | Staples | Scaffold class |
| --- | --- | --- | --- | --- | --- |
| single cube (D1) | 1 | 8 / 12 | 2,904 | 72 | M13 |
| 2×1×1 domino | 2 | 12 / 20 | 5,000 | 120 | M13 |
| planar L (L3) | 3 | 16 / 28 | 7,688 | 195 | ss8064 (376 nt loopout) |
| 2×2×1 slab | 4 | 18 / 32 | 7,896 | 192 | ss8064 (168 nt loopout) |
| planar T (T4) | 4 | 20 / 36 | 9,760 | 251 | > p8064 |
| stair4 | 4 | 20 / 36 | 9,764 | 250 | > p8064 |
| 3D corner4 | 4 | 20 / 36 | 10,236 | 265 | > p8064 |
| 3×2 slab6 | 6 | 24 / 44 | 10,800 | 264 | > p8064 |
| L5 | 5 | 24 / 44 | 12,516 | 325 | > p8064 |
| planar ring8 | 8 | 32 / 64 | 16,976 | — | > p8064 |

M13 fits only 1–2 cubes; p8064 fits compact 3–4-cube shapes with ≤32 edges
(L3 and 2×2×1).  Any 36-edge 4-cube shape is ~9.8–10.2 kb, and larger
polycubes grow roughly linearly with edge count (~245–285 nt per edge);
they need a longer scaffold (custom ssDNA, lambda-derived, or multi-scaffold
assembly — see `../SCAFFOLDS.md`).  Note TALOS automatically switches the
sequence to ss8064 above 7,249 nt and to lambda above 8,064 nt; those are
placeholder sequences for a scaffold of that length, not an instruction to
use a full 48.5 kb lambda circle.

Arbitrary-polycube validation:

- `L3/` (3-cube planar L, 28 edges, 7,688-nt ss8064 scaffold, 195 staples)
  minimized to **100% of 7,688 designed pairs**, 0.44 nm mean / 0.70 nm max
  dNode RMSD (slightly larger than the boxes' 0.08–0.10 nm, at the concave
  junction), extent 48.2×48.2×28.7 nm.  After 100k steps at 300 K it keeps
  99.66% pair occupancy with 2.50 nm mean / 11.45 nm max dNode RMSD and
  extent 55.6×54.8×40.0 nm: 1.20× mean box growth (x 1.15, y 1.14, z 1.40),
  comparable to the isostatic tetrahedron/octahedron (1.16–1.19×) and below
  the flat cube (1.31×).  The 100k maximum is localised to a few dNodes at
  the concave junction (none above 15 nm).  Sources, min config, per-frame
  dynamics (`dynamics_100k.csv`/`.png`), final frame (`t100k.dat`,
  `analysis_100k.txt`, `metrics_100k.json`) and 4-view render (`vis_100k.png`)
  are in `L3/`.
- `corner4/` (4-cube 3D corner, 36 edges, 10,236-nt scaffold, 265 staples)
  minimized to **100% of 10,236 designed pairs**, 0.60 nm mean / 0.81 nm max
  dNode RMSD, extent 49.7×50.1×49.8 nm, min energy −1.765329/nt.  TALOS chose
  the lambda sequence only as a placeholder because 10,236 > 8,064 nt; the
  simulation uses a 10,236-nt scaffold with no loop-out.  A real fold needs a
  ~10 kb ssDNA scaffold, not a full 48.5 kb lambda circle.  No 100k dynamics
  run yet.
