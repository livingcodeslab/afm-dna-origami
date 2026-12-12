# 6HB-edge cube series (8 / 16 / 32 nm)

Three-dimensional cubes with 6-helix-bundle edges — the interleaving the L
lacks. 12 edges per cube, hexagonal bundles, intra-edge U-staples plus
**vertex-linker strands that bind the terminal 8 nt of helices from two
adjacent edges**, making edge-to-edge crossovers at every corner (62
vertex links per cube; ~86% of helix ends at vertices are linked).
Terminal 8-nt domains otherwise would overlap intra staples, so intra
U-staples are phase-tiled through the central region only.

## Files

- `build_cube.py [--size 8|16|32]` — generator. Uses the empirically
  calibrated scadnano Euler convention `R = Ry(yaw) Rx(-pitch) Rz(roll)`
  (local z is the helix axis) so every edge is actually oriented along its
  cube axis; rolls are optimized to bring adjacent-edge helices close at
  each vertex. Scaffolds follow edge trails with loop-out slack (4 nt);
  unused M13 bases are the loop-out budget.
- `simulations/cube{8,16,32}/` — oxDNA topology, minimized/relaxed
  configurations, designed pairs, `cube_check` inputs, PDB and 3D render.
- `cube_check.py` — numerical verification: maps scaffold domains to
  oxDNA base indices, measures all 8 vertex positions and designed-pair
  hydrogen-bond occupancy in a folded configuration.

## Verification (after minimization)

| Cube | Edge length | Mean vertex error | Occupancy |
| --- | --- | --- | --- |
| 8 nm (24 bases/edge) | 8.2 nm | 0.4 nm | 98.4% |
| 16 nm (47 bases/edge) | 16.0 nm | 0.3 nm | 99.4% |
| 32 nm (94 bases/edge) | 32.0 nm | 0.3 nm | 99.7% |

All eight vertices land within 0.3–0.5 nm of the intended cube. This is
the numerical correspondence check — preferred over visual inspection
because a 3D point-cloud render compresses depth.

## Caveats / next steps

- Vertex linkers are 8-bp duplexes on each edge, so they're the weakest
  points; 20 of 144 vertex helix-ends remain unlinked. Possible upgrades:
  12-nt terminal domains, or two linkers per helix where sterics allow.
- The intra-edge U-staple pattern for the short 8-nm edge is sparse
  (only alternating pairs); for 16/32 nm edges it covers the central
  region completely. Scheduled relax runs test dynamic stability.
- 64/128 nm would need multi-scaffold or DX-wireframe edges (M13's
  7,249 nt tops out near ~95 bases/edge, i.e. ~32 nm edge for a full
  single-scaffold 6HB cube).
