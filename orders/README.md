# AFM origami orders

| Design | Order line | Matching scaffold |
| --- | --- | --- |
| [tilibit PF-8 Rothemund Triangle](https://www.tilibit.com/products/rothemund-triangle-updated) | 1 × Complete Kit; first choice for the approximately 120 nm AFM triangle | 7,249 nt, included |
| [tilibit PF-7 Rod](https://www.tilibit.com/products/rod-staple-mixture-copy) | 1 × Complete Kit, optional taller control | 8,064 nt, included |
| T1-DEER, published synthetic-scaffold triangle | 66 unmodified staples, 20–44 nt; quote an equimolar pool or plate | 2,410-nt synthetic ssDNA, separate quote |

The complete kits contain their matching scaffold and staple mix. Quote lead time and price; catalog listings do not establish stock. The Fisher pUC19 and pBR322 items are separate AFM controls, not origami scaffolds.

## Custom quote: T1-DEER only

- [Staple order CSV](t1-deer-staples.csv), one sequence per row, 5′ to 3′.
- [Matching synthetic scaffold FASTA](t1-deer-scaffold.fasta), also 5′ to 3′. Ask whether the vendor can supply the exact strand as purified ssDNA; do not substitute dsDNA or a different scaffold. The published group used a synthetic dsDNA precursor and prepared its ssDNA in-house.
- Ask initially for availability, format and price, not purchase. Specify a single equimolar pool if offered, otherwise request a normalized plate. This is a smaller, separately AFM-tested triangle, not a replacement for the large kit control.

Source: [Shirt-Ediss et al.](https://doi.org/10.1038/s41467-026-73387-4), [dataset](https://doi.org/10.5281/zenodo.17273773), triangle.zip, member triangle/T1-DEER.sc. Tables were derived from the deposited sequences. Verified 66 unique staples and one 2,410-nt scaffold, checked all strand lengths against domain routing, and found no mismatches among the 2,232 paired staple positions. The design also contains 24 unpaired staple positions.

The [larger sharp-triangle design](../TRIANGLE.md) already in this repository has 207 routed staples. It is a different design from T1-DEER, and has not been established to match PF-8. Do not mix files across these three designs.
