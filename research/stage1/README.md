# Stage 1: reproducible critical-shell measure calculations

This stage implements exact critical Kerr shell quantities, independently checks
their symplectic density, and investigates a **defined exponential tilt** of that
density. It does not compute the physical near-critical image-slice volume,
escape probability, or observed flux. A separate script begins the actual
scattering-duration calculation. See [the research record](阶段研究记录.md).

Use **Python 3.12**. The research snapshot was validated with CPython 3.12;
compiled libraries installed for that version cannot be loaded by Python 3.14.

From the repository root, create an isolated environment and reproduce:

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r research/stage1/requirements.txt
.venv/bin/python research/stage1/run_stage1.py
.venv/bin/python research/stage1/extremal_branches.py
.venv/bin/python research/stage1/scattering_map.py
```

Alternatively, install `requirements.txt` into another Python 3.12 environment or
into `research/stage1/vendor`. The scripts automatically prepend that vendor
directory if present. The local vendor directory and caches are excluded from
Git; a fresh clone needs to install the dependencies.

Code:

- `kerr_shell.py`: exact critical parameters, angular periods, pullback density,
  instability rate, and full-shell/limiting tilted integrals.
- `run_stage1.py`: independent consistency checks, arbitrary-precision checks,
  parameter scans, CSV outputs and scientific figures.
- `extremal_branches.py`: separate far/throat limiting integrals and their
  large-weight coefficients.
- `scattering_map.py`: actual continuous polar-phase duration for three specified
  scattering families; the integer image-order problem remains open.

Every random check uses a fixed seed. `run_stage1.py --plots-only` redraws figures
from the saved CSV; it does not rerun validation. A normal run performs validation
before writing the plots. Figures are labeled in English to avoid font portability
problems. Numerical quadrature error estimates are not physical-model errors.

Important outputs in `results/`:

- `validation.json`: executed consistency checks and their limits.
- `hod_reproduction.csv`, `schwarzschild_reproduction.csv`: known limits.
- `local_density_scaling.csv`: the critical density and growth rate.
- `joint_scaling.csv`: full-shell integrals compared with the limiting function.
- `precision_checks.csv`: SciPy double precision versus mpmath 45 and 60 digits.
- `limiting_asymptotics.csv`: small/large scaled-weight limits.
- `extremal_branch_coefficients.csv`: separate limiting contributions.
- `quadratic_validity.csv`: why a quadratic radial approximation is not uniform.
- `actual_scattering_map.csv`: exact radial quadrature, cubic prediction and
  leading outer matching term for the specified scattering families.
- `scaling_checks.json`: numerical endpoint-asymptotic and convergence checks.
- `joint_scaling.png`, `conditional_distribution.png`: verified figures.

Primary references and the convention audit are recorded in the research record.
The standard shell density is a reproduction, not a novelty claim. Priority of
the diagnostic joint-limit analysis has not been established exhaustively.
