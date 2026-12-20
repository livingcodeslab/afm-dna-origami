# octa42m_x sources

No new TALOS run: the design geometry (dNodes, base pairs, scaffold) is
exactly `../octa42m/`'s.  The parent CNDO / caDNAno JSON / sequence CSV are
therefore not duplicated here — they live in `../octa42m/sources/`, and
`hyperlink_analyze.py` reads them from there (`--design` defaults to
`networks/octa42m`).  Do not copy `*_16_CNDO.cndo` into this directory:
`bundle_cohesion.py`'s glob would pick it up and its CNDO → `min.top`
sequence matching does not hold for the re-routed staples.

What was produced, in order:

1. `../../../hyperlink_staples.py --design ../octa42m --out .`
   * drops the 408 unpaired staple nts (TALOS spacer nts between crossover
     junctions), keeping the 3,846-nt scaffold and the 3,696 paired staple
     nts = 7,542 particles;
   * groups the 3,696 dNodes into 72 stacked duplexes (24 x 42, 24 x 46,
     24 x 66 bp) by design dNode geometry, oriented 5'→3' along the staples;
   * lists the 914 candidate crossover links (design dNode distance
     1.8–2.7 nm and staple backbone-site distance < 1.0 oxDNA unit = 0.85 nm
     at `../octa42m/min.dat`; 242 of them are the original design's own
     staple crossovers);
   * solves a MILP (`scipy.optimize.milp` / HiGHS) that maximises the number
     of crossover links with exact strand-length bookkeeping: each nt has at
     most one 3' and one 5' neighbour, axial runs ≥ 3 nt between cuts on one
     helix, every strand 20–150 nt, no closed strands;
   * writes `c.top`, `c.dat`, `talos_designed_pairs.txt`,
     `hyperlink_routing.json`, `hyperlink_stats.json`,
     `staples_hyperlinked.csv` / `.fasta`.

   Result: 355 staple-staple crossovers (vs 242 in octa42m), 167 staple
   strands of 20–35 nt (mean 22.1), axial runs 3–18 nt (mean 7.1).
   The MILP optimum is 355 at min strand length 20 nt; at min 30 nt it drops
   to 180 (i.e. below octa42m), so the length/crossover trade-off is binding,
   not the 914-link candidate set.  New crossover bonds are 0.66 nm mean /
   0.82 nm max between backbone sites in the starting conf (limit 0.85 nm).

2. oxDNA minimization (CPU, `input_min.txt`: 10,000 steps, `max_backbone_force
   = 5`, box = 120) → `min.top`, `min.dat`, `energy_min.dat`.
   Note: `c.dat` is `../octa42m/min.dat` filtered and renumbered, so the
   minimization starts from an already-minimized configuration rather than
   from a raw tacoxDNA conversion.  The 18 remaining backbone bonds > 0.85 nm
   in `c.dat` are scaffold junction bonds inherited unchanged from
   `../octa42m/min.dat`; all of them relax below 0.73 nm by `min.dat`.

3. oxDNA 300 K relax (`input_relax_100k.txt`: CUDA float, 100,000 steps,
   Langevin, dt = 0.005, box = 120) → `trajectory_100k.dat` (4 frames,
   not committed), `energy_100k.dat`, `t100k.dat`.

4. `../../../hyperlink_analyze.py` scores min and 100k with the same code
   path for octa42m and octa42m_x (`--parent-only` for the parent):
   `metrics.json`, `metrics_100k.json`, `analysis_min.txt`,
   `analysis_100k.txt`, `dynamics_100k.csv` / `.png`, `comparison.csv`.

5. `c.top` writes each strand as a contiguous block with indices increasing
   3'→5' inside the block (the tacoxDNA / `../octa42m/min.top` convention).
   The scaffold is block 1: the same 3,846 nts, sequence and backbone
   connectivity as `../octa42m/min.top`.
