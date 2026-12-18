# DNA origami for AFM imaging

**Objective:** Find DNA objects with outlines or height contrast clear enough to recognize on the lab’s N5 with its nominal 20 nm tip radius. Establish the controls on mica first, then repeat on graphene. Treat measured lateral widths as tip-broadened, not as molecular dimensions.

## First samples: no new design required

| Sample | Why start here | Source |
| --- | --- | --- |
| Rothemund triangle | About 120 nm per side, with an open center. Use the outline on mica rather than fine internal features. | [Kit or prefolded](https://www.tilibit.com/products/rothemund-triangle-updated) · [AFM study](https://pubs.rsc.org/en/content/articlehtml/2024/ma/d4ma00828f) |
| Origami rod | 464 × 8 × 7 nm. Look for length and height contrast, not true width; a taller object is useful on graphene. | [Kit or prefolded](https://www.tilibit.com/products/rod-staple-mixture-copy) |
| Solid cuboid (optional) | 61 × 27 × 14 nm. Useful for height contrast; not a hollow-box test. | [Catalog](https://www.tilibit.com/products/cuboid-new) |
| Purified pUC19 | 2,686 bp, predominantly supercoiled. Familiar plasmid control, not a round fiducial. | [Fisher FERSD0061](https://www.fishersci.com/shop/products/fermentas-puc19-dna/FERSD0061) |

Catalog listings are not stock or quote confirmations. Include bare mica and bare graphene controls. Record tip, substrate, height, and whether the expected outline is identifiable before moving to less familiar designs.

## Reusable files and custom shapes

- [Zenodo 7998757](https://zenodo.org/records/7998757): editable caDNAno designs and AFM data for a 2D triangle, tall rectangle, 3D triangle and Toblerone. Start by opening an existing design rather than ordering a new staple set immediately.
- Use [scadnano](https://github.com/UC-Davis-molecular-computing/scadnano) for scripted lattice designs and large outline letters; use [ATHENA](https://github.com/lcbb/athena) for wireframe rings, pyramids and other mesh shapes. Use [oxView](https://github.com/sulcgroup/oxdna-viewer) for a geometry sanity check when relevant.
- First custom target: a broad outline L or T, with arms and openings separated by several tip radii. A recognizable silhouette is more useful than fine pixels. [Published planar rings](https://www.nature.com/articles/nature24651) reach about 350 nm using origami subunits; revisit after a single-shape control. Defer the [classic hollow box](https://www.nature.com/articles/nature07971): its small cavity and [collapse under AFM](https://doi.org/10.1002/jemt.20962) complicate interpretation.
- Before ordering custom staples, record source and license, exact scaffold, dimensions, design tool/version, and export a named 5′→3′ staple table for review. Keep design files in `designs/`, quotes and reviewed order manifests in `orders/`, and scan summaries in `imaging/` as they are added. No custom design is ready to order yet.

## 3D cube-network prototype (in progress, not order-ready)

The 3D work lives under `prototypes/cube/`. The automatically routed TALOS
wireframes (6-helix-bundle edges, single M13 scaffold) are the basis:

- `prototypes/cube/README.md` — status of the 3D prototypes (all **not**
  order-ready; only the L and T1-DEER designs in `orders/` are released).
- `prototypes/cube/talos/README.md` — TALOS build patch, designs D1–D3,
  the iteration loop, and the 300 K dynamics comparison.
- `prototypes/cube/talos/networks/` — shared-face cube networks, truss
  candidates and arbitrary polycubes: 2×1×1 domino (flat, M13, min + 100k +
  2e6 dynamics; mitered, 100k), tetrahedron, octahedron, triangulated cube,
  3-cube planar L (ss8064, min +
  100k dynamics), 4-cube 3D corner (10.2 kb placeholder scaffold), 2×2×1 slab
  (ss8064), and polycube presets/CLI (`mesh_polycube.py`).
- `render_vis.py` — readable ball-and-stick renderer (shaded atoms, thick
  bonds, depth cueing, multi-view, close-ups).
- `render_spacefill.py` — space-filling / CPK-style renderer of the same
  structures: one shaded sphere per nucleotide at the base site (radius
  0.55 nm, so a duplex reads as a solid ~2 nm tube with the grooves still
  visible), z-buffered so the depth order is exact. Same CLI as
  `render_vis.py` (`--views`, `--zoom`, `--radius`, `--title`).
- `prototypes/cube/talos/network_pipeline.py` — one-command design→sim→
  analyze→render iteration loop.

## Renders

Two renderers work on any oxDNA `.dat`/`.top` pair. Both take `--pairs` (to
unwrap PBC), `--views`, `--zoom x,y,z,r` and `--title`:

```sh
# space-filling (CPK) surface: one shaded sphere per nucleotide, r = 0.55 nm
.venv/bin/python render_spacefill.py CONF TOP OUT.png \
    --pairs talos_designed_pairs.txt --views iso,front,top,side \
    --radius 0.55 --title "cube111m, minimized (space-filling)"
# readable ball-and-stick (shaded atoms + bonds) of the same structure
.venv/bin/python render_vis.py CONF TOP OUT.png \
    --pairs talos_designed_pairs.txt --views iso,front,top,side \
    --width 1300 --height 650
```

The space-filling render is the external-surface view: spheres at the
nucleotide base sites (pos + 0.4·a1) in a z-buffer, scaffold red, staples
blue. The default 0.55 nm radius is the tuned value — 0.50 nm keeps the two
strands of a duplex distinct, 0.60 nm fuses a 6-helix-bundle edge into a
smoother envelope while the grooves stay visible. Use it for the published
`spacefill_*.png` panels (`cube111m` min + corner close-up, `L3` min + 100k,
`corner4` min, `domino211` 2e6, `domino211m` min); use the ball-and-stick
`vis_*.png` when individual strands or base pairs need to be traced.
