# TALOS 6HB cube designs (automated wireframe generator)

These are the automatically routed 6HB cube designs produced by **TALOS**
(Hyungmin Jun, MIT), which superseded the hand-rolled junction attempts in
`../hand-rolled/`. TALOS uses its own scaffold/junction algorithms; the
sequence CSV, caDNAno JSON and CanDo CNDO files are from the official
source, built here with a gfortran compatibility patch.

**Status: topologically and energetically promising, but dynamic
validation is not clean and the cube snapshots are NOT cleared for
ordering.** See `../README.md` first.

## Designs generated

| Name | Edge | Edge length | Scaffold | Staples |
| --- | --- | --- | --- | --- |
| D1 | 42 bp (2 turns) | 14.28 nm | 2,904 nt (M13) | 72 |
| D2 | 63 bp (3 turns) | 21.42 nm | 4,416 nt (M13) | 113 |
| D3 | 84 bp (4 turns) | 28.56 nm | 5,928 nt (M13) | 144 |

Source files for each are in `sources/` (CNDO, caDNAno JSON, sequence
CSV). D4/D5 were not generated here: TALOS assigns 7,440 / 8,952 nt
scaffolds (ss8064 / lambda), which are not our M13 supply.

The scaffold rows are one M13mp18 sequence segment starting at base 1629
of the NEB corrected record (verified against `scadnano.m13()`), so the
unused M13 bases form a single loop-out. Staple sequences are unique and
fully complementary to the scaffold route.

## Files per design (`D1/`, `D2/`, `D3/`)

- `c.top`, `c.dat` — tacoxDNA (CanDo converter) initial configuration.
- `min.dat` — oxDNA minimization (10,000 steps, CPU).
- `final.dat` — last saved frame of the 300 K production run (D1 full
  2x10^6 steps; D2/D3 were stopped early during the same run).
- `input_min.txt`, `input_relax.txt` — the exact inputs used.
- `talos_designed_pairs.txt` — 1-based base-index pairs in tacoxDNA order.
- `energy_min.dat` / `energy_final.dat` — not retained; re-run to
  regenerate. `trajectory_*` likewise.

## Validation results

After minimization (tacoxDNA conversion + oxDNA minimization):

| Design | Designed pairs | Occupancy | CNDO dNode centroid RMSD |
| --- | --- | --- | --- |
| D1 | 2,904 | 100.0% | 0.10 nm mean / 0.28 nm max |
| D2 | 4,416 | 100.0% | 0.10 nm mean / 0.32 nm max |
| D3 | 5,928 | 100.0% | 0.09 nm mean / 0.31 nm max |

After the 300 K production runs (D1 full 2e6 steps; D2 1.8e6; D3 1.3e6):

| Design | Occupancy | dNode RMSD, mean / max |
| --- | --- | --- |
| D1 | 99.3% | 3.94 / 11.64 nm |
| D2 | 99.4% | 4.95 / 79.97 nm (max is a PBC unwrap outlier) |
| D3 | 99.6% | 5.30 / 15.86 nm |

So the designs are topologically sound and minimize correctly, but the
oxDNA 300 K dynamics expand/breathe well beyond the CNDO target (while
keeping most Watson–Crick pairs). The shape is not validated as rigid
at room temperature in this model. Next steps: test in CanDo (the
native elastic model), check sensitivity to salt/temperature, and if
ordering is desired, use the measured geometry as a flexible-envelope
bound. Do not treat the old order-table snapshots as released.

## Reproducing

Build TALOS (Linux/gfortran) once:

```sh
cd prototypes/cube/talos
TALOS_SRC=/path/to/TALOS-build ./build_talos.sh
```

The patch `talos-gfortran.patch` fixes VMS/Intel Fortran extensions,
enables the caDNAno/CanDo outputs, and disables the multi-GB Tecplot
file. It was tested with gfortran 13.

Generate a design, then convert and simulate (examples in `D1/`):

```sh
TALOS_SRC=/path/to/TALOS ./run_talos.sh 1 /tmp/talos_D1_out
# convert the CNDO with tacoxDNA's CanDo_oxDNA.py, copy .top/.oxdna
python tacoxDNA/src/CanDo_oxDNA.py /tmp/talos_D1_out/*_16_CNDO.cndo -b 100
# minimization, then relax with input_min.txt / input_relax.txt in D1/
```

`talos_analyze.py <base> <top> <conf>` reports occupancy and
PBC-aware CNDO dNode centroid RMSD; `<base>` is the path without the
`_16_CNDO.cndo` suffix. It is used to produce the numbers above.
