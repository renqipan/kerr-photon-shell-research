# Stage 2: actual scattering and section measure

See [the derivation and scope](第二阶段研究记录.md).

This stage uses exact critical recentering and the canonical incoming section at
`R=10`, `M=E=1`. The window is `Y in [0,10]`, scaled positive angular-momentum
offset `delta in (0,1]`. Results concern actual continuous polar-half-period
durations. The phase-averaged integer turning-count leading limit is derived in
the record. These are not fixed-observer image fluxes or a global-dominance proof.

From the repository root, using the Python 3.12 environment documented in the
root README:

```sh
.venv/bin/python research/stage2/run_stage2.py
```

Dependencies are shared with `research/stage1/requirements.txt`. An existing
local `stage1/vendor` is used if present; dependencies and caches are not tracked.
The stage-one numerical modules are used for common angular conventions.

- `scattering_measure.py`: exact recentering, stable simple root near a double
  root, exact/cubic durations, inverse widths, section measures.
- `run_stage2.py`: comparison with the full potential, 55/75-digit checks,
  inverse-map and logarithmic-slope checks, quadrature convergence, independent
  Hamiltonian orbits, matching data and figure.
- `results/validation.json`: executed validation and scope.
- `results/section_measure_scaling.csv`: full-quartic numerical results.
- `results/finite_radius_matching.csv`: analytic outer-tail correction.
- `results/hamilton_checks.csv`: orbit-duration and actual turning-count checks.
- Other CSV files record inverse widths, high-precision values and tail behavior.

`run_stage2.py --postprocess` recomputes only matching predictions from the saved
measure table. A normal run executes all checks. The original scalar `Z` from
stage one is not used to generate any stage-two measure or scattering duration.
