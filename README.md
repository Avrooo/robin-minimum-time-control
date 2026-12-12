# Minimum-time Robin boundary control

**Code and numerical results accompanying AMO manuscript V2**

**Author:** Sakib Shahrear Avro — The University of Texas at El Paso

This repository accompanies the manuscript *Global minimum-time bilinear Robin boundary control of the heat equation under monotonicity and rate constraints*. It contains the computational evidence for the one-dimensional heat equation with a time-dependent Robin coefficient, coefficient and rate bounds, and a non-increasing boundary trace.

The archived results include a globally least backward-Euler control recursion, an exhaustive finite-grid comparison, reduced-space SQP comparisons, joint grid refinement, positive-margin recovery and interval-based residual certificates. All inputs are synthetic mathematical initial states; no external data are needed. No physical experiments are claimed.

## Contents

| Path | Description |
|---|---|
| `code/` | Original V2 numerical scripts and a new archived-schedule verification entry point |
| `results/` | Original V2 CSVs (24 refinement runs, 18 SQP runs, 12 recovery runs, two certificate summaries and their exact schedules) |
| `figures/` | Three original V2 vector figures |
| `verification/` | Original computational logs and V2 scalar-check log; packaging test log |
| `docs/` | Data dictionary, certificate method, release checklist and availability statement |
| `reproduce.py` | Isolated reproducibility runner |
| `verify_archive.py` | SHA-256 checks, row counts, rational knots and scalar certificate checks |
| `CITATION.cff`, `.zenodo.json` | Citation and deposit metadata |

## Getting started

The packaging checks were run with Python 3.13.5. The pinned direct dependency versions are in `requirements.txt`.

```bash
python -m venv .venv
# Linux/macOS:
source .venv/bin/activate
# Windows PowerShell instead: .venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python verify_archive.py
python reproduce.py smoke
```

## Reproduce the numerical results

Run the following from the repository root. The runner copies code and input data into a fresh `runs/` directory, so archived results are never overwritten. The exhaustive smoke test is quick; complete mesh and replay tests and interval certification may be substantially slower.

```bash
python reproduce.py greedy       # refinement, BDF replay, exhaustive search, SQP
python reproduce.py margin       # 12 positive-margin recovery cases
python reproduce.py certificate --rate both  # certify the exact archived rational schedules
python reproduce.py figures      # regenerate the three figures from archived data
python reproduce.py all          # all of the above, except the redundant smoke check
```

The `certificate` task reuses the original interval implementation, with candidate generation replaced by reading the exact archived rational knots. It does **not** constitute an independent implementation. To regenerate candidate schedules instead, copy the three `AMO07`–`AMO09` scripts to a scratch folder and execute `python AMO09_continuum_certificate.py --R 1 --eps .02 --modes 2048 --sub 32` (repeat for R=3). Do not run those original scripts directly in the archived results directory if you intend to preserve the outputs.

See [the data dictionary](docs/data-dictionary.md) for file-to-manuscript mapping and column definitions. The original certificate method and assumptions are in [certificate-method.txt](docs/certificate-method.txt).

## Archived results and scope

| Quantity | Archived value |
|---|---:|
| Exhaustive schedules / feasible | 210 / 84 |
| SQP starts matching the discrete greedy solution | 18 / 18 |
| Recovery tests with positive sampled active decay | 11 / 12 |
| R=1 certificate: completion time / positive decay lower bound | 0.2675 / 0.01272239 |
| R=3 certificate: completion time / positive decay lower bound | 0.206 / 0.00896955 |

For R=1, the certified upper bound and the actuator lower bound differ by approximately 0.739% relative to the lower bound. Numerical replays and discrete monotonicity alone do not establish continuum admissibility. The two certificates apply only to the archived two-mode initial profile at the specified rate limits and depend on the interval-arithmetic implementation and analytical assumptions. One sampled margin test failed; the failure remains in the archived data. The interval implementation has not been independently reproduced with a different validated arithmetic library. `verify_archive.py` checks arithmetic consistency, not the mathematical proofs or PDE residual enclosures.

## Citation and archiving

See `CITATION.cff` for the software citation. After publishing a GitHub release, archive it through Zenodo and cite the version-specific DOI. The initial release tag suggested for this V2 companion package is `v1.0.0`. No DOI or GitHub URL is asserted before it exists. See [release checklist](docs/release-checklist.md).

## License and publication status

A public distribution license must be selected by the author before deposit. No license grant is made in this preparation package. The manuscript and its third-party structural reference are not distributed here. This repository is a research reproducibility companion, not a claim of journal acceptance or independent peer verification.
