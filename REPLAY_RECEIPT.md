# Release replay receipt

Version 0.1.0-candidate, DOI 10.5281/zenodo.24763828. Replayed by the Evidence Press publisher on
2 December 2026 from a fresh copy of the approved candidate, with the package root as working directory.
Environment and comparison policy: [ENVIRONMENT.txt](ENVIRONMENT.txt).

## Runs

| Run | Command | Programs | Explicit checks | Sum of program times | Peak resident memory |
|---|---|---:|---:|---:|---:|
| Normal | `python3 -I -B run_checks.py --out-dir NEW` | 8, all exit 0 | 2,728 | 25.5 s | 176 MB |
| Optimized | `python3 -I -B -O run_checks.py --out-dir NEW` | 8, all exit 0 | 2,728 | 29.2 s | 176 MB |

The interpreter (CPython 3.11.14) and package versions were printed inside the run; each program's
`receipt.json` records `optimization_level` 0 or 1 respectively. All nine generated scientific files
(seven JSON files, `capacity_simulation.csv` and `overlap_floor.pdf`) are byte-identical to the shipped
files in both runs (`compare_outputs.py RUN --exact`).

## Negative controls

Each altered copy was run under normal and optimized Python and had to exit 1 with no success receipt:

- `verify_four_boundary.py` expecting two isolated four-cycles instead of one: rejected (`AssertionError`), both modes.
- `verify_general_observer.py` with +0.1 added to the 1,000,000-draw Hermitian sample mean: rejected, both modes.
- `compare_outputs.py` given a run with one constant altered by about 3e-9 relative: rejected.

## Scope

These runs show reproducibility of finite checks, identities and seeded numerical evidence in the recorded
environment. They are not a proof certificate: the universal and asymptotic claims rest on the written proofs.
After the replay only the title-page DOI line, the rebuilt PDF (identical text apart from the DOI line) and
release records changed; programs and results are byte-identical to the replayed candidate.
GitHub Actions repeats the replay on Linux on every push ([replay.yml](.github/workflows/replay.yml)).
