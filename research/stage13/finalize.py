"""English report and hashes; decimal endpoints are rounded outward."""
from bootstrap import *
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
from importlib.metadata import version
import platform

def endpoint(value,low=False):
    x=arb(value).lower() if low else arb(value).upper();m,e=x.man_exp()
    with localcontext() as c:
        c.prec=130;c.rounding=ROUND_FLOOR if low else ROUND_CEILING
        z=Decimal(int(m))*Decimal(2)**int(e)
        if not z:return '0'
        return str(z.quantize(Decimal(10)**(z.adjusted()-10),rounding=c.rounding))
def interval(lo,hi):return f'[{endpoint(lo,True)}, {endpoint(hi)}]'

def main():
    r=load(OUT/'midpoint_density.json');audit=load(OUT/'audit.json');assert audit['all_passed']
    old=load(STAGE12/'results/midpoint_l256_t8.json')
    width=arb(r['midpoint_upper'])-arb(r['midpoint_lower'])
    ratio=width/(arb(r['inherited_product_upper'])-arb(r['inherited_product_lower']))
    environment=dict(python=platform.python_version(),precision_bits=160,packages={n:version(n) for n in ['python-flint','numpy','scipy','mpmath']})
    dump(OUT/'validation.json',dict(bounds=r,audit=audit,scalar_validation=load(OUT/'density_validation.json'),environment=environment,
        claims=dict(complete_midpoint_predictor_interval=True,complete_geometric_posterior_error=True,
        new_original_midpoint_deviation_bound=False,original_full_shell_BV=False,new_uniform_asymptotic_rate=False),
        inherited_product_width_reduction_fraction=1-number(ratio)))
    report=f'''# Stage 13 results: midpoint prediction after exact phase cancellation

The exact critical benchmark has $\\kappa=10^{{-3}}$, $n=20$, $R_o=30$,
$R_s=10$, $w\\le0.01$, and declared fold coordinate $Z\\in[0,24]$.
The independent geometric interval includes the complete shell.

| Quantity | Certified interval or upper bound (sr) |
|---|---|
| Exact declared-main midpoint predictor $M_D$ | {interval(r['midpoint_lower'],r['midpoint_upper'])} |
| Complete geometric single-order area | {interval(r['full_geometry_lower'],r['full_geometry_upper'])} |
| Error of the exact predictor $\\lvert\\Omega-M_D\\rvert$ | {endpoint(r['exact_predictor_error_upper'])} |
| Reported scalar center $m$ | {endpoint(r['reported_center'])} |
| Error of the reported scalar $\\lvert\\Omega-m\\rvert$ | {endpoint(r['reported_center_error_upper'])} |

The error bound for the exact midpoint predictor is **{100*number(r['exact_predictor_relative_error_upper']):.6g}%**
of the positive geometric lower bound. The distinct scalar-center prediction
has a bound of **{100*number(r['reported_center_relative_error_upper']):.6g}%**. Its value is selected solely from
the midpoint enclosure; it is not fitted or shifted toward the geometric
interval.

## What changed

The exact identity $A=B\\Phi_t=-Gw/E_v$ removes the shared source-phase
derivative before interval evaluation. The new kernel integrates the finite
radial-time derivative only. It uses the existing validated midpoint roots
and recomputes the fold inversion and event derivative.

The whole domain contains {r['original_leaves']} midpoint leaves across both polar signs.
{r['new_time_derivative_leaves']} new evaluations give strictly negative derivative balls. Six
inconclusive balls retain the original product bounds; no leaf is omitted.
The midpoint interval width decreases by **{100*(1-number(ratio)):.5g}%** against the
independently reconstructed inherited $B\\Phi_t$ product interval.

Stage 12 supplied a much wider 118.415% upper bound for the same exact
predictor error through the absolute-deviation functional. The new bound
uses independent complete-area and midpoint intervals. It **does not** imply
that the original absolute-deviation functional $E_{{\\mathrm{{mid}},D}}$ is at most
{100*number(r['exact_predictor_relative_error_upper']):.6g}%: integration may cancel deviations before
an absolute value is taken. That original functional retains its stage-12
bound. The original full-shell BV functional and a new explicit uniform
asymptotic power-law remainder also remain open.

## Validation and reproduction

The audit verifies complete nonoverlapping label coverage, all retained root
trial inequalities, positive sums, exact binary density balls and input
hashes. It replays sixteen selected finite-time derivative integrals.
Twelve point checks compare the new density with the original interval
density and the exact $B\\Phi_t$ product, and with retained independent scalar
references. Their maximum scalar midpoint relative difference is
{load(OUT/'density_validation.json')['max_independent_scalar_relative_difference']:.6g}; scalar values do not define any
certified bound. Historical root proofs are reused, not independently
re-isolated in this stage.

See [the derivation](methods.md), [machine-readable bounds](results/midpoint_density.json),
[audit](results/audit.json), and [reproduction instructions](README.md).

## Next research step

Contract the six inconclusive derivative boxes and the dominant positive
widths using narrower root/label rectangles. For the original absolute
deviation, retain pairing of $t$ with $1-t$ before intervalization, or derive
validated second-event-derivative bounds. An observable prediction-error
certificate cannot replace those functional estimates or a theorem on
growing windows.
'''
    (HERE/'results_summary.md').write_text(report)
    files=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json' and not p.name.endswith('_execution.txt')]
    dump(OUT/'artifact_manifest.json',dict(sha256={str(p.relative_to(HERE)):digest(p) for p in sorted(files)},stage12_manifest_sha256=digest(STAGE12/'results/artifact_manifest.json')))
    print(json.dumps(dict(relative_predictor_error=number(r['exact_predictor_relative_error_upper']),relative_scalar_error=number(r['reported_center_relative_error_upper']),audit_passed=True),indent=2))

if __name__=='__main__':main()
