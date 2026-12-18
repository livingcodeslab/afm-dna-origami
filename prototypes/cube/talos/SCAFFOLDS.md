# Scaffold options for larger TALOS cube/truss networks

Discussion note (2026-12).  Status: no change to the order-ready designs;
the cube/truss work remains prototype-only.

## 1. How much M13 each current design actually uses

TALOS designs a single scaffold strand; the scaffold sequence it assigns is
one contiguous slice of M13mp18 (7,249 nt).  The CNDO/oxDNA files contain
only the *used* scaffold segment, not the whole circle.  The unused part of
the real M13 circle would be an unpaired loop-out at folding time (and is
not in our simulations).

| Design | Scaffold used (nt) | Loop-out if using full M13 (nt) |
| --- | --- | --- |
| D1 flat cube | 2,904 | 4,345 |
| cube111m mitered cube | 3,704 | 3,545 |
| domino211 flat | 5,000 | 2,249 |
| domino211m mitered domino | 6,200 | 1,049 |
| tetra42 | 1,452 | 5,797 |
| octa42 | 2,904 | 4,345 |
| tricube42 | 5,112 | 2,137 |
| slab221 2×2×1 (ss8064) | 7,896 | 168 (of 8,064) |
| 2×2×2 cube | 11,760 | 36,742 if full lambda (48,502) |
| nested cube (#43) | 13,552 | 34,950 if full lambda |

So for the current small designs, 40–80% of the M13 circle is unused.
Loop-outs of 1–2 kb (mitered domino, flat domino) are tolerable in many
origami designs; 3.5–5.8 kb (mitered cube, tetrahedron) is a lot of floppy
ssDNA and would deserve checking/trimming or a different scaffold size.
The oxDNA models so far ignore this loop-out; a realistic next simulation
should add it.

## 2. Can the same scaffold be used multiple times?

**In separate objects:** yes, trivially.  All our designs use the same NEB
M13mp18 stock.  10 µg of 7,249-nt ssDNA is ~4.2 pmol, i.e. roughly 5–10
foldings at 0.4–0.8 pmol scale; scaffold is a minor cost compared with the
staple pool.

**Several M13 molecules in one object (multi-scaffold origami):** possible
in principle, but not a drop-in change:

- TALOS routes one continuous scaffold; its output has a single scaffold
  strand.  Multi-scaffold designs would need modular assembly or a
  different/multi-scaffold design route.
- Published multi-scaffold origami normally uses *orthogonal*
  (sequence-distinct) scaffolds.  Two copies of the identical M13 sequence
  compete for the same staples, so assigning one copy to region A and the
  other to region B is not straightforward.
- A practical route without new design tools is modular: fold two
  2×1×1 dominoes separately (each with its own M13, 5,000 nt used), then
  join them with bridge staples / sticky ends to make a 2×2×1 slab.  Each
  module is folded in its own tube, so identical scaffold sequence is not a
  problem; the seam is the new engineering step.
- If one-pot two-scaffold design is desired, use distinct scaffolds, e.g.
  M13 + p8064, or two different phagemid scaffolds.

## 3. Phage lambda as a scaffold

NEB "lambda DNA" (N3011, 48,502 bp) is **double-stranded**.  Standard DNA
origami needs a long **single-stranded** scaffold; ds lambda cannot simply
be mixed with staples.  Options reported in the literature:

- λ/M13 hybrid phage producing a 51,466-nt circular ssDNA scaffold
  (Nickels et al., "Toward larger DNA origami", PubMed 25179827).
- Asymmetric PCR from a lambda template to make defined ssDNA fragments
  (e.g. 26,182 nt reported; see Molecules 2020 review, MDPI 25(15):3386).
- Phagemid-based ssDNA production (Nano Lett. 2015, PMC4532261).
- Special "double-stranded DNA as a unified scaffold" designs (PMC3654836)
  exist, but are not the standard workflow.

TALOS itself has hard-coded scaffold sequences for M13mp18 (7,249 nt),
ss8064 (8,064 nt) and lambda (48,502 nt), and automatically selects:
≤7,249 → M13; 7,250–8,064 → ss8064; 8,065–48,502 → lambda.  So the
pipeline can already emit a lambda-sequence design for the 2×2×2/nested
meshes; the blocker is producing pure ss lambda and the loop-out.  For our
11.8–13.6 kb designs a full 48.5 kb lambda circle would leave 35–37 kb of
unpaired ssDNA — not practical.  Lambda only makes sense for a design that
uses most of the ~48.5 kb genome (~180 42-bp 6HB edges), a much larger
project.

## 4. Practical recommendation

1. **2×2×1 slab (4 cells, 7,896 nt): use p8064 (8,064 nt).**  TALOS selects
   ss8064 automatically; only 168 nt loop-out; ss p8064 is a standard
   catalog scaffold (Tilibit; also p8634 exists at 8,634 nt).  This is the
   cleanest next step: run `network_pipeline.py --ply slab221.ply`.
2. **2×2×2 (8 cells, 11,760 nt):** the simplest single-scaffold route is a
   ~12–15 kb ssDNA scaffold prepared for the project (not NEB lambda dsDNA,
   not full 48.5 kb λ).  Otherwise use a two-scaffold design (e.g. M13 +
   p8064 = 15,313 nt capacity, leaving 3,553 nt loop-out total) or modular
   assembly of two 2×1×1/2×2×1 units.  All require design-tool work beyond
   TALOS's single-scaffold route.
3. **Do not buy NEB lambda DNA as an origami scaffold** unless the plan
   explicitly includes making ssDNA from it and designing an object that
   consumes most of the 48.5 kb.
4. **Model the loop-out.**  Current oxDNA runs include only the designed
   scaffold segment.  The mitered domino (1,049 nt loop-out) is nearly
   exempt; the cube/truss designs with 3.5–5.8 kb loop-out should be
   simulated with the loop-out added before judging foldability/stability.

## References

- Nickels et al., "Toward larger DNA origami" (lambda/M13 hybrid phage,
  51,466-nt circular ssDNA scaffold): https://pubmed.ncbi.nlm.nih.gov/25179827/
- "Efficient Production of Single-Stranded Phage DNA as Scaffolds for DNA
  Origami": https://pmc.ncbi.nlm.nih.gov/articles/PMC4532261/
- "Synthesis of DNA Origami Scaffolds: Current and Emerging Strategies":
  https://www.mdpi.com/1420-3049/25/15/3386
- Multi-scaffold DNA origami (two distinct scaffolds):
  https://pubs.acs.org/doi/10.1021/acs.bioconjchem.0c00644
- Custom-size scaffolds: https://pmc.ncbi.nlm.nih.gov/articles/PMC6992424/
- Double-stranded DNA as a unified scaffold:
  https://pmc.ncbi.nlm.nih.gov/articles/PMC3654836/
- Tilibit ssDNA scaffolds: https://www.tilibit.com/pages/ssdna-for-dna-origami
