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
