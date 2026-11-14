# Stage 13: cancel phase dependence in the midpoint predictor

This stage improves a finite-parameter certificate for the exact geometric
midpoint predictor. New research records are in English.

- [Results](results_summary.md)
- [Derivation and limits](methods.md)
- [Machine-readable bounds](results/midpoint_density.json)
- [Audit](results/audit.json)

Use the stage-12 Python environment and dependency pins:

```sh
.venv/bin/python research/stage13/reproduce.py --full
.venv/bin/python research/stage13/reproduce.py --audit
```

Full mode recomputes 3072 retained midpoint leaves using the finite-time
derivative kernel, repeats twelve algebraic/scalar diagnostics, audits full
label coverage and sixteen selected derivative replays, and generates the
English summary and hashes. Historical results remain read-only inputs.
Audit mode does not recompute all expensive kernels or independently prove
the retained event-root certificates.

The six inconclusive derivative balls retain their original bounds. A tight
bound for the predictor is not asserted to be a tight bound for the original
absolute-deviation functional. The uniform qualitative remainder argument
of stage 12 is unchanged; no new asymptotic exponent is claimed.
