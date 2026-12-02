# Research map

## Question and status

Anonymous, unrefereed candidate, version 0.1.0-candidate, DOI 10.5281/zenodo.24763828. [README.md](README.md) introduces the problem;
[ASSURANCE.md](ASSURANCE.md) states the assurance and interpretation boundaries.
[observer.pdf](observer.pdf) is the complete paper, built from
[observer.tex](observer.tex) and four input files.

## Claims and proof locations

- Surface measure, four-boundary coefficient, classical sector density, mixture,
  floor and normalization choices: [observer.tex](observer.tex), Sections 2–4.
- General Hermitian density integral: [general.tex](general.tex).
- Trace-normalised reference state and determinant moments: [purity.tex](purity.tex).
- Necessary-and-sufficient uniform criterion, same-purity separation, Hermitian
  extension and finite-heavy-weight proposition: [capacity.tex](capacity.tex).
- Haar-code comparison and explicitly Gaussian thermal probes: [transfer.tex](transfer.tex).

## Executable evidence

[run_checks.py](run_checks.py) runs the suite in a new output directory.
[verification_support.py](verification_support.py) supplies explicit checks and
receipts. Package versions are in [versions.txt](versions.txt).

| Program | Shipped result | Evidence scope |
|---|---|---|
| [verify_observer_overlap.py](verify_observer_overlap.py) | [overlap_benchmarks.json](overlap_benchmarks.json), [overlap_floor.pdf](overlap_floor.pdf) | Numerical density integration, formula evaluation and sampling |
| [verify_general_observer.py](verify_general_observer.py) | [general_observer_benchmarks.json](general_observer_benchmarks.json) | Three-variable quadrature and Hermitian samples |
| [verify_observer_purity.py](verify_observer_purity.py) | [purity_benchmarks.json](purity_benchmarks.json) | Reference moments and samples |
| [verify_capacity.py](verify_capacity.py) | [capacity_simulation.csv](capacity_simulation.csv) | Finite same-purity examples |
| [verify_surface_and_thermal.py](verify_surface_and_thermal.py) | [surface_and_thermal.json](surface_and_thermal.json) | Exact repeated-label moments through order eight; numerical thermal trace |
| [verify_four_boundary.py](verify_four_boundary.py) | [four_boundary_exact.json](four_boundary_exact.json) | Separately implemented exact four-boundary counting and symbolic genus identity |
| [verify_finite_spikes.py](verify_finite_spikes.py) | [finite_spike_benchmarks.json](finite_spike_benchmarks.json) | Finite two-factor examples and extremal-angle identities |
| [verify_analytic_benchmarks.py](verify_analytic_benchmarks.py) | [analytic_benchmarks.json](analytic_benchmarks.json) | Exact equal-purity algebra and numerical constants |

[compare_outputs.py](compare_outputs.py) compares a new run with these shipped
results (exact on the recorded macOS environment; floats within 1e-9 relative on
Linux CI, [replay.yml](.github/workflows/replay.yml)).

## Release records

- [REVIEW_SUMMARY.md](REVIEW_SUMMARY.md): internal AI-assisted review, objections and resolutions.
- [RESEARCH_GATES.json](RESEARCH_GATES.json): contributions, searches, sources read, limitations.
- [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md) and [ENVIRONMENT.txt](ENVIRONMENT.txt): release replay.
- [refs.bib](refs.bib): bibliography; [MANIFEST.sha256](MANIFEST.sha256): file hashes.

The full bibliographic references and local source-to-formula comparisons are in
the manuscript. No finite test establishes the universal probability limits.
Original code is [MIT](LICENSE-CODE); original prose and results are [CC0](LICENSE).
