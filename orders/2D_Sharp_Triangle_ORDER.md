# Order manifest — 2D sharp triangle staples (DRAFT FOR REVIEW)

Status: **draft, not yet ordered.** This manifest follows the README rule that a
staple table is exported and reviewed (source, license, scaffold, register,
dimensions, tool versions) before any quote is requested.

## What to order

- `2D_Sharp_Triangle_idt_bulk.idt` — 207 staple oligos in IDT bulk-input format
  (name, sequence 5′→3′, 25 nmole scale, standard desalting). Paste into the
  vendor's bulk order field after review.
- `2D_Sharp_Triangle_staples.csv` — the review table: sequence, length, GC%,
  predicted Tm (primer3), hairpin/homodimer screen, hinge-base flags, and the
  caDNAno helix/domain positions each staple occupies.
- Scaffold: **not ordered** — use lab stock of NEB M13mp18 ssDNA (7,249 nt),
  the same scaffold as the publication (see register section).

## Design and provenance

- Design: 2D sharp ("Rothemund") triangle, caDNAno v2 file
  `2D_Sharp_Triangle.json` from Rossi-Gendron et al.,
  *Isothermal self-assembly of multicomponent and evolutive DNA nanostructures*,
  Nat. Nanotechnol. 2023, DOI 10.1038/s41565-023-01468-2; dataset
  Zenodo 7998757, CC BY 4.0 (unchanged file; local copy at repo root).
- The paper's SI states the sharp triangle used "the same staple strand mixes
  as described in the 2006 article by Rothemund".
- Topology (verified by `inspect_triangle.py` and re-verified via scadnano
  import): 10 virtual helices; one circular 7,249-nt scaffold route; 207
  staples, 7,170 nt total, 22–43 nt each; 7,152 designed scaffold–staple base
  pairs; three vertex constructions where the route jumps across the canvas
  (the "sharp" corners), bridged by short single-stranded hinges.

## Scaffold identity and register — verified

- The paper used NEB M13mp18 single-stranded DNA. `scadnano.m13()` was
  confirmed to match NEB's current corrected M13mp18 record (7,249/7,249 bases,
  circular, at rotation 5587 of the NEB file, i.e. route base 0 = position
  5588, 1-based, of the NEB record). The stale GenBank entry X02513 differs
  from the corrected NEB record and was **not** used.
- Register convention used here: the 5′ end of the exported scaffold route is
  assigned base 0 of the `scadnano` p7249 sequence (= NEB record position
  5588). All 207 staple sequences in this manifest are derived under that
  register, so the manifest is self-consistent **as a set**: ordered together
  with any physical M13mp18 7,249-nt preparation (e.g. NEB N4040), the staples
  bind the intended scaffold positions and fold this route.
- Do **not** mix these staples with Rothemund's published 2006 staple lists or
  with portions of the 2023 paper's SI tables: those lists were derived under
  a different register/nick pattern (verified: near-zero sequence overlap with
  this route's recomputed staples under every circular register tested), so
  they are not interchangeable base-for-base with this table.

## Hinge bases (18 bases, design caveat)

The caDNAno JSON encodes routing only — no sequences. Eighteen staple bases at
the three vertex jumps sit on canvas columns with no scaffold partner (single-
stranded hinges). Their sequences are not determined by the routing and are
**not** recoverable from the 2023 paper's SI under this route. This manifest
assigns them `T` (inert). Flagged per-staple in the `hinge_T_bases` column of
the CSV (staples 2DST-031/032/033 ×3, 2DST-070/073/076 ×2, 2DST-127/130/133 ×1).
If a future comparison to a sequence-complete version of this exact route
recovers the intended hinge bases, update before ordering; otherwise `T`
hinges are a reasonable engineering choice and are what the simulated folding
below assumed.

## Order QC summary

| Check | Result |
| --- | --- |
| Staples | 207 (no duplicate sequences) |
| Length | 22–43 nt (7,170 nt total) |
| GC content | 15.6–68.8% |
| Predicted Tm (primer3, default salt) | 52.0–80.8 °C, mean 67.4 °C |
| Hairpin Tm > 55 °C | 36 staples flagged (informational; typical for origami staples, see CSV) |
| Homodimer Tm > 55 °C | 0 staples |
| Scaffold–staple complementarity | 7,152/7,152 designed pairs verified complementary |

## Folding protocol reference (from the publication)

TANa buffer (40 mM Trizma base, 20 mM acetic acid) with NaCl (paper's AFM data:
150 mM, 30 °C), 40× staple excess, isothermal incubation at 25–30 °C; see
TRIANGLE.md and the paper's methods for full details.

## Simulated folding (oxDNA)

- Toolchain: scadnano 0.21.1 (import, scaffold assignment, exports) → oxDNA
  (sulcgroup/oxDNA, built from source, CUDA backend, sm_89).
- Pipeline: minimisation (steepest descent, `max_backbone_force = 5`) →
  Langevin MD relaxation (`interaction_type = DNA`, `max_backbone_force = 5`,
  300 K) that contracts the vertex jumps → production MD (sequence-dependent
  DNA2 model, salted, 303 K) → designed-base-pair occupancy and outline
  analysis (`analyze_folding.py`, `simulations/triangle/`).
- Results summary is written to `simulations/triangle/FOLDING.md` when the
  run completes.
