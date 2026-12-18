# TALOS cube networks — iteration log

| Directory | Cells | Shared faces | Vertices / edges | Scaffold | Staples | Status |
| --- | --- | --- | --- | --- | --- | --- |
| `domino211/` | 2 (2×1×1) | 1 face (4 edges) | 12 / 20 | 5,000 nt M13 | 120 | min 100% pairs; 100k & 2e6 relax |
| `domino211m/` | 2 (2×1×1), mitered | 1 face | 12 / 20 | 6,200 nt M13 | 148 | min 100% pairs; 100k relax |
| `slab221/` | 4 (2×2×1) | 4 faces | 18 / 32 | 7,896 nt ss8064 | 192 | design only (not M13-compatible) |
| — | 8 (2×2×2) | 12 faces | 26 / 48 | 11,760 nt (lambda) | 288 | TALOS output measured, not stored |
| — | nested cube (TALOS #43) | — | 16 / 32 | 13,552 nt (lambda) | 336 | TALOS output measured, not stored |

Key numbers: 42-bp 6HB edges cost ~250 nt of scaffold each. M13 (7,249 nt)
fits 12 edges (one cube) or 20 edges (domino), so 2×1×1 is the largest
shared-face cube network that fits M13.  A 2×2×1 slab needs 7,896 nt and
therefore the standard 8,064-nt p8064 scaffold; 2×2×2 or nested cubes need
a lambda-scale scaffold (>11 kb) and are not practical as a next step.

The `domino211` and `domino211m` directories are outputs of
`../network_pipeline.py`; see `../README.md` for the full method and the
300 K dynamics comparison.  `slab221/sources/` holds the TALOS design
files only (caDNAno JSON, CNDO, sequence CSV).
