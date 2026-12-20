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
| `tetra42m/` | tetrahedron, mitered joints | 4 triangular faces | 4 / 6 | 2,118 nt M13 | 48 | 100% / 0.10 nm | 99.95% / 1.04 nm mean, 29×30×28 nm |
| `octa42/` | octahedron (all triangles) | 8 triangular faces | 6 / 12 | 2,904 nt M13 | 72 | 100% / 0.10 nm | 99.76% / 2.62 nm mean, 35×34×33 nm |
| `octa42m/` | octahedron, mitered joints | 8 triangular faces | 6 / 12 | 3,846 nt M13 | 89 | 100% / 0.08 nm | 99.68% / 1.22 nm mean, 40×39×40 nm |
| `octa42m_x/` | `octa42m` re-routed for 355 staple crossovers | 8 triangular faces | 6 / 12 | 3,846 nt M13 | 167 | 100% / 0.09 nm | 99.95% / 0.87 nm mean, 38×37×38 nm |
| `cube111m/` | cube, mitered joints | 1 cell | 8 / 12 | 3,704 nt M13 | 86 | 100% / 0.08 nm | 99.49% / 1.17 nm mean, 30×30×29 nm |
| `tricube42/` | triangulated cube (6 face diagonals) | 6 square faces, each split | 8 / 18 | 5,112 nt M13 | 127 | 99.75% / 0.08 nm | 99.73% / 3.58 nm mean, 41×40×37 nm |
| `tricube42m/` | triangulated cube, mitered joints | 6 square faces, each split | 8 / 18 | 7,507 nt ss8064 | 174 | 99.99% / 0.08 nm | 99.86% / 2.22 nm mean, 42×40×40 nm |
| `slab221/` | 2×2×1 shared faces | 4 cells | 18 / 32 | 7,896 nt ss8064 | 192 | design only | not run (needs p8064) |

`D1` lives in the parent directory; the rest are in this directory.
`slab221/sources/` holds the TALOS design files only.
Measured TALOS designs that did not fit a single M13 strand and were not
stored: 2×2×2 cube = 11,760 nt scaffold, 288 staples; TALOS #43 nested cube
= 13,552 nt scaffold, 336 staples (both need lambda-scale scaffold).
`tricube42m/` is above the 7,249-nt TALOS threshold, so TALOS emitted its
ss8064 sequence class (7,507 nt scaffold, 174 staples); it fits p8064 but not
M13, so a physical fold needs a p8064/custom ssDNA scaffold.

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

## Mitered trusses (vertex=2)

`network_pipeline.py --vertex 2` was run on the same PLYs as the flat trusses
(topologies verified V/F/E = 4/4/6, 6/8/12 and 8/12/18 for the tetrahedron,
octahedron and triangulated cube).  TALOS's mitered junctions add base pairs
at the joints and lengthen the routed edges, so the mitered designs are larger
and not iso-edge-length; the controlled comparison is flat vs mitered vertex
mode on the same PLY.

| Design (flat → mitered) | Unique edge lengths (bp) | Scaffold / staples | Min occ / dNode RMSD | 100k occ | 100k dNode RMSD mean / max (nm) | 100k extent (nm) | Extent ratio vs min |
| --- | --- | --- | --- | --- | --- | --- | --- |
| tetra42 → tetra42m | 39/40/42 → 42/52/74 | 1,452/36 → 2,118/48 | 100% / 0.12 → 100% / 0.10 | 99.72% → 99.95% | 2.00 / 7.59 → 1.04 / 2.76 | 28.9×26.6×23.8 → 28.5×29.8×28.4 | 1.19 → 0.96 |
| octa42 → octa42m | 39/40/42 → 42/46/66 | 2,904/72 → 3,846/89 | 100% / 0.10 → 100% / 0.08 | 99.76% → 99.68% | 2.62 / 9.28 → 1.22 / 4.39 | 35.5×34.4×33.2 → 40.5×38.9×39.9 | 1.16 → 0.95 |
| tricube42 → tricube42m | 39/40/42/60/61/63 → 53/54/69/73/98 | 5,112/127 → 7,507/174 | 99.75% / 0.08 → 99.99% / 0.08 | 99.73% → 99.86% | 3.58 / 12.08 → 2.22 / 6.03 | 40.7×40.2×36.7 → 41.9×40.3×40.1 | 1.46 → 1.13 |

Mitering cuts the 100k mean dNode RMSD by roughly half on all three isostatic
trusses (tetra 2.00 → 1.04 nm, octa 2.62 → 1.22 nm, tricube 3.58 → 2.22 nm)
and suppresses the extremes (max 7.59 → 2.76, 9.28 → 4.39, 12.08 → 6.03 nm).
Pair occupancy stays high (99.68–99.95%); the mitered tetra and octa extents
are a few percent smaller than their minimized extents (0.96× and 0.95×, no
box growth), while mitered tricube grows only 1.13× vs 1.46× flat.  This
extends the cube result (flat D1 2.46 nm → mitered cube111m 1.17 nm) to the
stiffest isostatic trusses: junction mode is the dominant lever, and the
mitered trusses are among the best 100k shape holders measured (tetra42m
1.04 nm, cube111m 1.17 nm, octa42m 1.22 nm).  The mitered tricube
is limited by the same imperfect 5-arm junctions as flat tricube42 (min
occupancy 99.99%, 1 pair just outside the HB cutoff), not by vertex mode.

## 6HB edge delamination in flat tetra/octa (not covalent breakage)

The ball-and-stick 100k renders (`vis_100k.png`) of the flat trusses make it
look as if the tetrahedron and octahedron have broken into separate strands or
tubes.  They have not: the 6HB edges delaminate.  Each edge is six duplexes
packed side by side; without lateral crossovers or mitered joints the six
duplexes peel apart sideways and bow relative to the design edge axis, while
the scaffold and staples stay one covalently continuous structure.  The
ball-and-stick view exaggerates the separate-tube look because it draws every
helix as an independent bead chain.  The space-filling renders
(`tetra42/spacefill_min.png`, `tetra42/spacefill_100k.png`,
`octa42/spacefill_100k.png`, `octa42m/spacefill_100k.png`) show the same
frames as solid ~2 nm duplex tubes.

`../bundle_cohesion.py` measures this directly:

- designed-pair occupancy and broken-pair count from the CNDO `across` pairs;
- inter-helix neighbors: CNDO dNode pairs whose base-pair nts are on
  different helices (no nt of the two pairs on the same CNDO chain within
  ±12 positions), selected by design dNode separation 1.4–3.2 nm, then
  measured between base-pair centroids (base site `pos + 0.4*a1`,
  graph-unwrapped) at min and the 300 K frame;
- FENE backbone-bond violations: backbone site `pos - 0.4*a1` bond distance
  > 0.85 nm (1.0 oxDNA length unit) in `c.dat`, `min.dat` and the 300 K frame.

| Design (flat / mitered) | Scaffold / staples | Designed pairs | Occupancy min → 100k | Broken pairs (100k) | Inter-helix mean min → 100k (Δ) | Median min → 100k | >3.5 nm (100k) | >4.0 nm (100k) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `tetra42/` (flat) | 1,452 / 36 | 1,452 | 100% → 99.72% | 4 | 2.59 → 3.52 nm (+0.93) | 2.54 → 3.24 | 37.9% | 22.9% |
| `tetra42m/` (mitered) | 2,118 / 48 | 2,016 | 100% → 99.95% | 1 | 2.63 → 2.97 nm (+0.33) | 2.60 → 2.91 | 14.3% | 3.9% |
| `octa42/` (flat) | 2,904 / 72 | 2,904 | 100% → 99.76% | 7 | 2.60 → 3.52 nm (+0.92) | 2.54 → 3.16 | 34.9% | 21.9% |
| `octa42m/` (mitered) | 3,846 / 89 | 3,696 | 100% → 99.68% | 12 | 2.63 → 2.94 nm (+0.31) | 2.59 → 2.89 | 13.3% | 3.8% |
| `cube111m/` (mitered) | 3,704 / 86 | 3,504 | 100% → 99.49% | 18 | 2.64 → 2.97 nm (+0.33) | 2.61 → 2.90 | 13.9% | 4.6% |
| `domino211m/` (mitered) | 6,200 / 148 | 5,936 | 100% → 99.73% | 16 | 2.63 → 3.04 nm (+0.42) | 2.58 → 2.95 | 18.2% | 7.3% |

`bundle_cohesion.csv` has the full per-design rows (all six designs are 0%
>3.5/>4.0 nm at min).  For the flat tetrahedron the 1,452-nt scaffold is a
single continuous chain and 99.72% of the 1,452 designed pairs are intact
(only 4 broken), so the "separate chains" look is not strand scission.  At
100k the flat designs move the mean inter-helix separation +0.93 nm (tetra) /
+0.92 nm (octa) and push 35–38% of neighbor pairs past 3.5 nm; mitering cuts
the change ~3× (+0.33 nm, ~14% >3.5 nm) but does not eliminate it.  Every
mitered design measured keeps a 13–18% >3.5 nm tail, so lateral edge
compliance remains even with mitered junctions.

| FENE backbone bonds >0.85 nm (max) | `c.dat` | `min.dat` | 100k |
| --- | --- | --- | --- |
| `tetra42/` (flat) | 66 (5.31 nm) | 15 (3.44 nm) | 0 (0.84 nm) |
| `tetra42m/` | 136 (5.02 nm) | 16 (3.27 nm) | 0 (0.80 nm) |
| `octa42/` (flat) | 126 (5.56 nm) | 29 (4.36 nm) | 2 (1.00 nm) |
| `octa42m/` | 265 (5.42 nm) | 45 (4.81 nm) | 0 (0.85 nm) |
| `cube111m/` | 254 (4.37 nm) | 47 (3.97 nm) | 2 (1.22 nm) |
| `domino211m/` | 406 (4.55 nm) | 129 (4.28 nm) | 2 (1.05 nm) |

For flat `tetra42/` every backbone bond is in range at 100k (max 0.84 nm on a
0.85 nm FENE limit); the other designs have 0–2 marginal exceptions (max
1.22 nm in `cube111m/`), far from chain scission.  Conversion caveat: the raw
TALOS → tacoxDNA conversion (`c.dat`) has overlong direct backbone bonds at
the junctions — 66 bonds > 0.85 nm in tetra42 (max 5.31 nm).  Minimization
pulls almost all of them in (15 bonds, max 3.44 nm), and by 100k none remain
in tetra42 (max 0.84 nm).  The overlong bonds come from TALOS routing direct
backbone links across junction gaps; the next design fix is to insert
explicit unpaired ssDNA spacers/base bridges at overlong junctions instead of
direct backbone bonds, and/or add lateral edge crossovers so the six duplexes
of a 6HB edge are held together against lateral peeling.  This conversion
artifact is not specific to tetra42: every TALOS→oxDNA model starts with
overlong junctions (see table), and the same spacer/crossover fix applies to
all of them.

## Hyper-linked octa42m staple test (`octa42m_x/`)

Does re-routing the staples for far more strand-to-strand crossovers stiffen
the mitered octahedron?  `../hyperlink_staples.py` drops the 408 unpaired
staple nucleotides (TALOS spacer nts between crossover junctions) and
re-routes the 3,696 paired staple nts onto 167 new linear strands, chosen by
a MILP that maximises crossover links (design dNode distance 1.8–2.7 nm and
staple backbone-site distance < 1.0 oxDNA unit = 0.85 nm at `octa42m/min.dat`
— 914 candidate links, 242 of which the original routing already uses).
Constraints: one 3' and one 5' neighbour per nt, ≥ 3 axial nts between cuts on
one helix, strands 20–150 nt, no closed strands.  Scaffold (3,846 nt, 1
strand, same connectivity/sequence) and all 3,696 base pairs are unchanged;
the 7,542-particle `c.dat` is `octa42m/min.dat` filtered and renumbered.

| | `octa42m/` | `octa42m_x/` |
| --- | --- | --- |
| particles | 7,950 | 7,542 (spacers dropped) |
| staples | 89 (4,104 nt, 22–59 nt) | 167 (3,696 nt, 20–35 nt, mean 22.1) |
| staple-staple crossovers | 242 | **355** (1.47×) |
| axial run between cuts | mean 11.2 nt | mean 7.1 nt (3–18) |
| new crossover bond length in `c.dat` | — | 0.66 nm mean / 0.82 nm max |
| min occupancy / dNode RMSD | 100% / 0.08 nm mean, 0.34 max | 100% / 0.09 mean, 0.33 max |
| min extent, all / paired nts (nm) | 42.11×41.87×42.12 / 36.73 | 36.79×36.78×36.75 / 36.79 |
| min inter-helix mean / median (nm) | 2.632 / 2.589 | 2.620 / 2.566 |
| min cross-section spacing (nm) | 2.277 | 2.266 |
| 100k occupancy (broken pairs) | 99.68% (12) | **99.95%** (2) |
| 100k dNode RMSD mean / max (nm) | 1.22 / 4.39 | **0.87 / 3.27** |
| 100k extent, all nts (nm) | 40.46×38.93×39.89 | 37.82×37.38×37.61 |
| 100k extent, paired nts (nm) | 38.74×37.63×37.64 | 37.82×37.31×37.61 |
| paired-nt extent growth vs min | 1.035× (mean) | **1.023×** |
| 100k Rg (nm) | 14.61 (1.042× min) | 14.09 (1.013× min) |
| 100k inter-helix mean (nm) | 2.942 (+0.311) | **2.748 (+0.128)** |
| 100k inter-helix median (nm) | 2.885 | 2.695 |
| 100k inter-helix > 3.5 nm / > 4.0 nm | 13.3% / 3.8% | **5.6% / 1.7%** |
| 100k mid-edge cross-section (nm) | 2.291 (min 2.068, max 2.501) | 2.220 (min 2.086, max 2.295) |
| 100k potential / nt | −1.437 | −1.465 |
| 100k FENE bonds > 0.85 nm | 0 (max 0.846 nm) | 0 (max 0.829 nm) |

Both designs scored with the same code (`../hyperlink_analyze.py`; the
`--parent-only` flag scores `octa42m/` itself and reproduces its published
numbers: 1.216/4.394 nm, 99.675%, inter-helix 2.632 → 2.942 nm, cross-section
2.277 → 2.291 nm).  `octa42m_x/comparison.csv` holds both rows.

Conclusion: **yes, substantially more staple-staple crossovers stiffen the
truss.**  Going from 242 to 355 crossovers (one every 7.1 nt instead of
11.2 nt of duplex) cuts the 100k mean dNode RMSD 1.22 → 0.87 nm (−28%) and
the max 4.39 → 3.27 nm (−26%), cuts the 6HB lateral peel 3× (inter-helix
mean +0.31 → +0.13 nm, > 3.5 nm tail 13.3% → 5.6%), keeps 99.95% of designed
pairs (2 broken vs 12) and holds the mid-edge cross-section spacing at
2.22 nm instead of relaxing it to 2.29 nm.  The residual error is therefore
not only 42-bp edge bending: a 1.5× crossover density buys a ~28% RMSD
reduction on the same geometry and the same mitered vertices.  `vis_100k.png`
and `spacefill_100k.png` show an intact octahedron with tight 6HB edges.

Caveats, in order of importance:

- **Not order-ready.**  The 167 staples are 20–35 nt (octa42m's shortest is
  22 nt, but its mean is 46 nt); real folding would need longer strands and
the spacer nts back.  This is a mechanical upper-bound test, not a fold
  recipe.
- **355 is the MILP optimum at 20-nt strands, not a geometric limit.**  With
  strands ≥ 30 nt the same MILP optimises to 180 crossovers — *below*
  octa42m's 242 — and with 3-nt strands allowed it reaches 450.  So the
  binding constraint is the strand-length budget, not the 914-link candidate
  set.  The candidate set itself is set by the 2.1–2.3 nm inter-helix spacing:
  only 914 pairs of adjacent-helix staple nts sit within one backbone bond
  (0.85 nm) of each other, and a shared crossover cut costs two of them
  (departure at helix position p, arrival at p+1).
- Crossovers with a large axial offset (|Δp| up to 64 bp, i.e. at the mitered
  vertices) are used where they help; they are as close in space as the
  in-phase ones (backbone-site distance < 0.85 nm by construction).
- `octa42m_x/c.dat` starts from `octa42m/min.dat`, an already-minimized
  configuration, rather than from a raw tacoxDNA `c.dat`; the starting
  structure is therefore 0.09 nm from the design instead of 0.10 nm, and the
  45 overlong scaffold junction bonds of `octa42m/min.dat` relax to 0 in the
  new `min.dat` (they were pulled in by the second minimization pass).
- Extent and Rg are quoted both for all particles and for the paired nts only:
  octa42m's 42 nm extent is inflated by its 408 + 150 unpaired nts bulging
  out at the vertices (paired-nt extent 36.7 nm); with the spacers dropped the
  two designs start from the same 36.7–36.8 nm box, so the paired-nt extent is
  the fair growth measure.
- One seed, 100k steps, no long-time run: the ranking is from a single
  Langevin trajectory, and the 2e6-step `domino211` run shows that creep
  continues slowly after 100k.

## Why not pin corners in MD?

Free MD after Kabsch alignment is the shape-fidelity acceptance gate.  Pinning
corner nucleotides with harmonic traps suppresses the vertex hinge modes; it
can therefore make global dNode RMSD artificially low and is not a validation
of the free design.  Legitimate pinning is a diagnostic (localise compliance:
vertex hinge motion vs edge deformation) or a surface-adsorption proxy.  Never
report pinned RMSD as a stability metric.

`tetra42/pinned_corners/` is that diagnostic (labelled `"diagnostic": true`
in its JSON and the render titles).  `../talos_pinned.py prepare` finds the 4
tetrahedron vertices by farthest-point sampling of the CNDO dNode cloud and
selects every dNode whose design centroid is within 1.5 nm of a vertex:
5 dNodes/vertex = 20 of 1,452 dNodes (1.38%), i.e. 40 of 2,988 nucleotide
particles (1.34%).  Traps use oxDNA `MovingTrap` (`type = trap`, `rate = 0`,
`stiff = 50` oxDNA energy/length² = 2,854 pN/nm; isolated-particle 3D RMS
thermal excursion 0.066 nm) to the `min.dat` positions.  The 100k-step 300 K
run uses the same 120-unit box and input as free tetra42 (CPU float; in this
oxDNA build CUDA float segfaults when external forces are enabled while CUDA
double works).  The RNG seed is independent (the free seed was not logged).
The traps held: max trap-particle displacement 0.11 nm (mean 0.04), max
vertex-centroid displacement 0.06 nm (mean 0.03).

| tetra42 at 100k | free | pinned, 4 corners held |
| --- | --- | --- |
| designed-pair occupancy | 99.72% | 99.79% |
| global dNode RMSD mean / max | 2.00 / 7.59 nm | 1.92 / 7.78 nm |
| edge residual (interior-only Kabsch) mean / max | 1.99 / 7.59 nm | 1.93 / 7.78 nm |
| vertex-neighborhood residual mean / max | 2.87 / 4.21 nm | 0.94 / 1.32 nm |
| extent | 28.9×26.6×23.8 nm | 27.2×24.3×23.7 nm |
| Rg | 11.08 nm | 10.81 nm |
| potential / nt | −1.466 | −1.468 |

Interpretation: holding the corners cuts the vertex-neighborhood residual from
2.87 to 0.94 nm but leaves the interior-of-edge residual at ~1.9 nm and moves
the global mean RMSD only −0.08 nm (2.00 → 1.92).  Tetra42's flexibility is
therefore dominated by edge deformation, not vertex hinge motion; pinning
does not even buy a low global RMSD on this truss.  That is why pinned RMSD
cannot serve as the acceptance gate: it removes a real mode, the removed
contribution is design-dependent, and the diagnostic is useful precisely for
showing where the compliance lives.  Raw pinned artifacts (`input_relax_pinned.txt`,
`external_forces_pinned.txt`, `pinning.json`, `dynamics_100k_pinned.csv`/`.png`,
`t100k_pinned.dat`, `metrics_pinned.json`, `analysis_pinned.txt`,
`vis_100k_pinned.png`, `spacefill_100k_pinned.png`) are under
`tetra42/pinned_corners/`; the free tetra42 files are untouched.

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
the whole loop (`--vertex 2` produces the mitered joints).  `../talos_trajectory.py BASE TOP trajectory.dat PREFIX`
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
`spacefill_2e6.png`, `cube111m/spacefill_cube111m_closeup.png`, the new
mitered `tetra42m/`, `octa42m/`, `tricube42m/` spacefill renders, and
`tetra42/pinned_corners/spacefill_100k_pinned.png`; keep `render_vis.py`
ball-and-stick when strands or base pairs must be traced.
`../talos_pinned.py prepare ...` and `analyze ...` implement the pinned-corner
diagnostic (vertex selection, external-forces file, edge/vertex RMSD
separation); the saved tetra42 run is in `tetra42/pinned_corners/`.
`../bundle_cohesion.py NET_DIR [NET_DIR ...] [--csv FILE]` is the 6HB edge
delamination diagnostic (occupancy, inter-helix neighbors, FENE backbone
bonds); `bundle_cohesion.csv` holds its rows for tetra42/tetra42m/octa42/
octa42m/cube111m/domino211m.  `summarize_dynamics.py` builds
`dynamics_compare.png` from the
`dynamics_100k.csv` files only (the cross-design 100k comparison, including
the mitered truss and cube rows); long-time curves are plotted per design, so
far only `domino211/dynamics_2e6.png`.
`../hyperlink_staples.py --design DIR --out DIR2` re-routes a design's staples
for maximum strand-to-strand crossovers (MILP, scipy/HiGHS);
`../hyperlink_analyze.py --top CONF_TOP --conf CONF` scores the re-routed
design (occupancy, dNode RMSD, inter-helix neighbours, mid-edge cross-section
spacing); `--parent-only` scores the parent design with the same code so the
numbers are directly comparable.  Both are documented in `octa42m_x/sources/NOTES.md`.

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
