# Stage 12: adaptive finite-parameter budgets and uniform relative limits

New research records are written primarily in English. Historical records
remain unchanged. This directory is a research archive, not a manuscript.

- [Results](results_summary.md): generated from the retained interval bounds.
- [Uniform remainder argument](uniform_remainder.md): compact-parameter
  uniform relative $o(1)$, conditional on the earlier analytic inputs;
  no explicit algebraic rate is claimed.
- [Methods and scope](methods.md): adaptive positive budgets, original
  midpoint functional, and the full-shell BV obstruction.
- `results/complete_grid.csv`: all 103 updated complete geometric budgets.
- `results/validation.json`: machine-readable claims, limitations, and runtime.
- `results/audit.json`: partition, exclusion, hash, and kernel audit.

## Reproduction

The recorded environment is CPython 3.14 with python-flint 0.9.0; package
versions are retained in `results/environment.json`. Stage 12 preloads the
active environment's libraries so that historical local CPython-3.12 vendor
trees cannot override them, including in spawned worker processes.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r research/stage12/requirements.txt
.venv/bin/python research/stage12/reproduce.py --audit
```

Full reproduction writes only stage-12 results and uses the retained stage-11
archive as its starting partition:

```sh
.venv/bin/python research/stage12/reproduce.py --full
```

This reruns new adaptive tube exclusions for all 103 cases, resumes three
complete low-order covers, refines the original cap and azimuthal-average
integrals with new Kerr evaluations, computes the symmetric geometric
midpoint functional, and repeats independent MP80 checks. Allow several
minutes to tens of minutes, depending on interval subdivision and CPU.
The archived input kernels are not rewritten. The audit replays every new
necessary-width exclusion and checks complete partitions; it does not
recompute every expensive cap kernel or independently prove analytic inputs.

## Files

| File | Role |
|---|---|
| `refine_tubes.py` | Prioritized subdivision of charged/fallback main rectangles and whole-complement tubes |
| `refine_low_orders.py` | Resume complete two-dimensional complement covers for cases 0, 1, 4 |
| `refine_functionals.py` | New cap BV and azimuthal-average leaf evaluations, with retained-parent constraints |
| `intersect_functionals.py` | Common-partition intersection diagnostic; no material gain in this archive |
| `midpoint_functional.py` | Complete symmetric absolute-deviation integral, with certified all-phase fallback |
| `validate_kernels.py` | Independent MP80/scalar density and speed regression in the new environment |
| `audit_results.py` | Exclusion replay, complete partitions, positive sums, and immutable-input hashes |
| `finalize.py` | Outward summary, updated grid, figure, and artifact manifest |

## Remaining research

Many intervals remain broad. The original full-shell cap BV functional and
the midpoint functional on the entire complementary shell are not certified.
A hybrid full-shell discrepancy bound charges that complement geometrically.
The qualitative uniform relative limit does not supply a practical error
constant or a new power-law remainder. Establishing one requires estimates
on growing label windows, not fitting the finite grid.
