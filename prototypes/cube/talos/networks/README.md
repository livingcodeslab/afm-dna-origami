# TALOS cube networks and truss shapes — iteration log

Everything here is produced by `../network_pipeline.py` (mesh -> TALOS ->
tacoxDNA -> oxDNA minimization -> sequence verification -> `talos_analyze.py`
-> `render_vis.py`).  Each design directory has `sources/` (CNDO, caDNAno
JSON, sequence CSV), `c.top`/`c.dat` (tacoxDNA conversion), `min.top`/
`min.dat` (10k-step oxDNA minimization), `talos_designed_pairs.txt`,
`metrics.json`, `analysis_min.txt`, and renders (`vis_min.png`, close-ups,
`hero_min.png`).

| Directory | Shape | Cells / faces | Vertices / edges | Scaffold | Staples | Min occupancy / dNode RMSD | 100k-step oxDNA1 dynamics |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `D1` (in `../`) | cube | 1 cell, 6 square faces | 8 / 12 | 2,904 nt M13 | 72 | 100% / 0.10 nm | 99.66% / 2.46 nm mean, 33×34×33 nm |
| `domino211/` | 2×1×1 shared face | 2 cells | 12 / 20 | 5,000 nt M13 | 120 | 100% / 0.10 nm | 99.66% / 2.72 nm mean, 59×40×38 nm |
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
1.46.  The triangulated cube is the exception because its six 5-arm vertices
are not clean TALOS junctions (99.75% pair occupancy after min; 13 pairs sit
just outside the HB cutoff at 0.81–1.09 oxDNA units) and it distorts fastest.
So both geometry (triangulation) and junction quality matter.  The cleanest
controlled comparison is flat cube (D1) vs mitered cube (cube111m): same
1×1×1 shape, same 12 edges, only the vertex mode differs; 100k RMSD drops from
2.46 to 1.17 nm and the relative box growth from 1.31 to 1.05.  Mitered
joints are the strongest single lever found so far.

## Runtime notes

`../network_pipeline.py --ply FILE --name NAME --out DIR [--vertex 2]` runs
the whole loop.  `../talos_trajectory.py BASE TOP trajectory.dat PREFIX`
scores every recorded frame (occupancy, PBC-unwrapped rigid-aligned dNode
RMSD, extents, Rg).  The oxDNA relax input is `../D1/input_relax.txt`
(CUDA, `backend_precision=float`, 300 K Langevin, dt=0.005, 2e6 steps).

## Scaffold size / loop-out discussion

See `../SCAFFOLDS.md` for: per-design M13 loop-out sizes (simulations
currently omit the unused scaffold segment), when multiple M13 copies or
p8064 are appropriate, and why native lambda DNA (dsDNA) is not a
plug-and-play scaffold.
