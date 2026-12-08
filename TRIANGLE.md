# Sharp triangle: first AFM reference

The first target is a published 2D sharp triangle. Its roughly 120 nm outline is on a scale worth trying with the N5's nominal 20 nm tip radius. Start on mica. Look for a closed triangular outline and a central opening; don't interpret rounded corners or apparent edge widths as the real molecular dimensions. Then compare to a blank and a deposited sample on graphene.

![Published AFM height image of sharp triangles, with 600 nm scale bar](sharp-triangle-afm-150mM-30C.jpeg)

This is a representative published image, **not** a Living Codes Lab scan or an N5 resolution claim. The image comes from the 150 mM NaCl, 30 °C folder used for Figure 1c. It is a rendered JPEG, not a raw height matrix; do not infer quantitative heights from its pixel values.

## Open the design and inspect it

Open [2D_Sharp_Triangle.json](2D_Sharp_Triangle.json) in [caDNAno](https://cadnano.org/) or import it into [scadnano](https://github.com/UC-Davis-molecular-computing/scadnano). This Python check needs no third-party dependencies:

```bash
python3 inspect_triangle.py
```

The design has 10 virtual helices, one 7,249-nt scaffold route, and 207 staples (22–43 nt; 7,170 nt total). The JSON encodes routing, not a checked order list. This published sharp triangle and tilibit's PF-8 are separate references unless their routes and staple sequences are shown to match.

For an independent folding order, first verify the exact scaffold identity, sequence and circular register against the published methods; then assign the scaffold to the route, export the staple table, and check order and lengths against the original design before requesting a quote. For a first custom shape, use the sharp triangle as a scale reference: aim for a recognizable outline and an opening several tip radii wide before investing in finer detail.

## Sources and license

Rossi-Gendron et al., “Isothermal self-assembly of multicomponent and evolutive DNA nanostructures,” [Nature Nanotechnology](https://doi.org/10.1038/s41565-023-01468-2). The two unchanged files below are from the authors' [dataset, DOI 10.5281/zenodo.7998757](https://doi.org/10.5281/zenodo.7998757), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The local JPEG filename was made descriptive; file contents are unchanged.

- `Data Set/Cadnano Files/2D_Sharp_Triangle.json`
- `Data Set/Figure 1C/[NaCl] 150 mM/Na150mM_30C/Height0.jpeg`

The full archive remains on Zenodo (MD5 `a5bcf063d22f14ecbf147887b789cab5`).

## Verification results and pipeline (working notes)

The verification this file prescribes has been run; artifacts are in `designs/`,
`orders/` and `simulations/triangle/`, produced by `build_triangle.py` and
`analyze_folding.py` (Python deps: `scadnano`, `primer3-py`, `numpy`,
`matplotlib`).

- **Scaffold identity/register — resolved.** The paper used NEB M13mp18
  (7,249 nt). `scadnano.m13()` was confirmed to match NEB's corrected M13mp18
  record exactly (7,249/7,249 bases, circular, at rotation 5587; route base 0 =
  NEB record position 5588, 1-based). The old GenBank entry X02513 differs from
  the corrected NEB record and was not used. All 207 staples are derived under
  this register, so the exported set is self-consistent with physical NEB
  M13mp18.
- **The published staple mixes are not this table.** The 2023 SI states the
  sharp triangle used Rothemund's 2006 staple mixes. Those sequences show
  near-zero overlap with this route's recomputed staples under every circular
  register tested, so the JSON's route differs from Rothemund's original cut of
  the design (different register and/or nick pattern). Consequence: order the
  recomputed table as a set; do not mix with SI/2006 lists.
- **Hinge bases.** 18 staple bases at the three vertex jumps have no scaffold
  partner on the canvas (single-stranded hinges); routing alone does not fix
  their sequence. They are assigned `T` (inert) and flagged in the order table.
- **Simulated folding.** oxDNA (sulcgroup build, CUDA) folds the exported route:
  minimisation → `max_backbone_force` relaxation contracting the vertex jumps →
  production MD (sequence-dependent DNA2, salted) at 303 K; designed-base-pair
  occupancy and the projected outline are reported in
  `simulations/triangle/FOLDING.md`.

See `orders/2D_Sharp_Triangle_ORDER.md` for the draft order manifest and its
review checklist.
