"""Generate English result summary, plot, runtime, and artifact hashes."""
from stage18_common import *
import platform,flint,numpy,scipy,mpmath,matplotlib
import math
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def directed(value,digits=12,lower=False):
    """Readable outward decimal, checked against the actual Arb endpoint."""
    value=arb(value);endpoint=value.lower() if lower else value.upper()
    f=math.nextafter(number(endpoint),-math.inf if lower else math.inf)
    with localcontext() as dc:
        dc.prec=60;d=Decimal.from_float(f);unit=Decimal(1).scaleb(d.adjusted()-digits)
        result=format(d.quantize(unit,rounding=ROUND_FLOOR if lower else ROUND_CEILING),f'.{digits}e')
    assert arb(result)<=endpoint if lower else arb(result)>=endpoint
    return result


if __name__=='__main__':
    v=load(OUT/'validation.json');a=load(OUT/'audit.json');assert a['all_passed']
    f,c,cap,g=v['functionals'],v['complement'],v['cap_budget'],v['grid']
    for p in sorted((OUT/'peano').glob('*.json')):
        raw=p.read_bytes();data=gzip.compress(raw,compresslevel=9,mtime=0);assert gzip.decompress(data)==raw
        p.with_suffix('.json.gz').write_bytes(data);p.unlink()
    dump(OUT/'runtime.json',dict(python=platform.python_version(),python_flint=flint.__version__,numpy=numpy.__version__,scipy=scipy.__version__,
        mpmath=mpmath.__version__,matplotlib=matplotlib.__version__,arb_precision_bits=flint.ctx.prec,python_executable=sys.executable,
        provenance='Isolated stage16 venv; earlier stage artifacts read-only.'))
    fig,axs=plt.subplots(1,3,figsize=(13,3.7),layout='constrained')
    values=[100*number(load(S17/'results/functional_summary.json')['relative_over_geometry_lower']),100*number(f['relative_over_geometry_lower'])]
    axs[0].bar(['17','18'],values,color=['#7096b3','#17665e'])
    axs[0].set(xlabel='Research stage',ylabel='Original main functional / geometry lower (%)',title='Complete benchmark main domain',ylim=(0,3.6))
    for i,x in enumerate(values):axs[0].text(i,x+.05,f'{x:.4f}%',ha='center')
    vals=[number(cap['old_complement_geometry_upper'])/1e-16,number(cap['complete_complement_cap_discrepancy_upper'])/1e-16]
    axs[1].bar(['Previous geometric fee','New hybrid fee'],vals,color=['#7096b3','#17665e'])
    axs[1].set(ylabel='Complement error upper (1e-16 sr)',title='Stationary-safe composition',ylim=(0,3.5))
    for i,x in enumerate(vals):axs[1].text(i,x+.06,f'{x:.4f}',ha='center')
    axs[2].barh(['Archived strip records'],[g['finite_C3_strips']],color='#17665e',label='Finite C3')
    axs[2].barh(['Archived strip records'],[g['archived_gaps']],left=[g['finite_C3_strips']],color='#c38d4b',label='Explicit geometric gaps')
    axs[2].set(xlabel='Strip count',title='103 canonical atlases; physical gaps retained');axs[2].legend(loc='lower center',fontsize=8)
    fig.savefig(OUT/'research_progress.png',dpi=180);plt.close(fig)
    model=load(OUT/'model_constants.json');jets=load(OUT/'normalized_jet_constants.json');tr=load(OUT/'transport.json')
    note=f'''# Stage 18 results

Exact critical benchmark: $\\kappa=10^{{-3}}$, $n=20$, $i=i_*$,
$R_o=30$, $R_s=10$, $w\\le0.01$. The original main is $Z\\in[0,24]$.
Values below are rounded; exact directed interval endpoints are stored
in the linked certificates.

| Quantity | Certified result |
|---|---:|
| Original main midpoint-functional upper | {directed(f['original_midpoint_deviation_upper'])} sr |
| Same upper / full geometry lower | {directed(100*arb(f['relative_over_geometry_lower']),6)}% |
| Reduction from stage 17 | {100*number(f['reduction_from_stage17_fraction']):.6f}% |
| Complete-phase convex prefix, both signs | $Z\\le2.25$ |
| Positive-sign convex prefix | $Z\\le2.26171875$ |
| Contiguous inner-sheet common-fold coverage | $0\\le Z\\lesssim {number(decode(c['common_fold_label_upper_exact'])):.10f}$ |
| Common-fold original-functional upper on that inner sheet | {directed(c['contiguous_inner_fold_sheet_original_upper'])} sr |
| New complementary common-label functional upper | {directed(c['transported_original_functional_upper'])} sr |
| Moving-boundary area charge | {directed(c['moving_boundary_area_upper'])} sr |
| Complete complementary geometry upper | {directed(cap['complete_complement_geometry_upper'])} sr |
| Complete complementary cap discrepancy upper | {directed(cap['complete_complement_cap_discrepancy_upper'])} sr |
| Improvement over the previous complete complementary fee | {cap['complete_complement_cap_error_improvement_factor']:.6f} times |
| Whole-shell hybrid cap discrepancy upper | {directed(cap['whole_shell_cap_discrepancy_upper'])} sr |
| Actual source fraction interval | [{number(cap['source_fraction_lower']):.12f}, {number(cap['source_fraction_upper']):.12f}] |

The main improvement uses complete phase-weighted Peano covers and
whole-group convex geometry-minus-midpoint bounds. There are
{a['curvature']['complete_new_C3_boxes']:,} fresh sharp C3 boxes;
{a['Peano']['exact_rational_Peano_slabs']:,} rational Peano slabs are
replayed. All 512 parent choices remain disjoint complete covers.
The inherited exact midpoint predictor still has its distinct
approximately 1.66349% stage-16 complete-area error certificate.

The new direct ordinary-label bands connect the exact $Z=24$ main
interface through $x=1.1$ to $x=1.7$. They contain 50,176 phase boxes
and 784 midpoint root boxes, each proved on a physical-label halo.
A separate 16,384-box negative-event-slope cover excludes extra
branches. Certified common-label transport includes its midpoint
and moving-boundary charges; maximum displacement is
{tr['max_inverse_displacement']:.6e}, and maximum relative Jacobian
error is {tr['max_relative_jacobian_error']:.6e}.
This supplies the **same original functional on a larger inner
sheet**, not on the outer turning sheet or the full shell.

For the physical cap budget, the new direct cover and inherited
stationary annulus replace 215 wholly covered old complementary
ledger cells. Every partially covered cell retains its positive fee.
The retained geometric fee is
{directed(cap['remaining_geometry_upper'])} sr.
No division by source phase speed occurs. The complete physical cap
budget combines this complement with the inherited main BV bound;
its main term still dominates. This finite hybrid composition does
not assert finiteness of the divergent full-shell inverse-phase BV
functional.

## 103-case curvature inventory

All {g['finite_C3_strips']:,} archived **certified** strips have finite
algebraic C3 majorants, with no new C3-inconclusive strips. The
{g['archived_gaps']:,} archived geometric fallback records remain
explicit original-functional gaps. There are
{len(g['complete_canonical_C3_cases'])} complete **canonical** C3 cases:
{', '.join(map(str,g['complete_canonical_C3_cases']))}.
Physical outside-strip exclusions are not inferred from this atlas
result. All-103 complete physical main curvature is still open.
The majorants prioritize finite coverage; many remain too coarse
to improve the numerical integral.

## Quantitative asymptotic ingredients and limits

[The quantitative review](quantitative_review.md) proves the stronger
model phase-slope bound $\\Psi_v/J_v\\ge c_\\Phi/R^3$ with
$c_\\Phi\\ge {directed(decode(model['polynomial_phase_slope_prefactor_lower_exact']),lower=True)}$.
The root-normalized ordinary coefficient jets have the explicit
relative error constant
$C_\\epsilon\\le {directed(decode(jets['relative_coefficient_error_over_S_exact']))}$
for $S\\le2^{{-20}}$, through three log-width derivatives.
The corresponding conservative radial perturbation prefactor is
{number(decode(jets['relative_radial_perturbation_prefactor_exact'])):.6f}.

On the fixed ordinary window $1/8\\le X\\le64$, normalized two-leg
radial-time C3 errors are bounded by approximately
0.318831 at $\\kappa=10^{{-24}}$, 0.027431 at $10^{{-27}}$ and
0.002699 at $10^{{-30}}$. These are radial-time errors, not relative
area or source errors. The constants are explicit but conservative.
Critical-label drift, angular/screen factors, complete functional
tails and an explicit positive leading-coefficient minimum are
still needed. No effective full-shell exponent, amplitude or
threshold is claimed. The conditional $\\kappa^{{1/6}}$ target in
the review has unverified additional hypotheses.

## Verification and reproduction

The [audit](results/audit.json) replays all new algebraic C3 bounds,
phase roots, completeness slopes, label-transport witnesses,
rational Peano envelopes and selected-cover assembly. Costly sharp
C3 jets receive 22 deterministic spot replays. Independent MP80
diagnostics comprise 22 majorant cases, six normalized exact-root
comparisons and four positive-integral model checks.
The {a['inputs']['stage16_files_unchanged']} stage-16 and
{a['inputs']['stage17_files_unchanged']} stage-17 input hashes are
unchanged. The audit does not independently re-prove the inherited
analytic identities or the full uniform asymptotic theorem.

See [methods](methods.md), [validation](results/validation.json),
[input inventory](results/input_inventory.json), and
[Chinese reproduction instructions](README.md). Runtime is Python
{platform.python_version()}, python-flint {flint.__version__},
160-bit Arb. Large Peano metadata are packed losslessly.

![Certified research progress](results/research_progress.png)
'''
    (HERE/'results_summary.md').write_text(note)
    files=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json']
    hashes={str(p.relative_to(HERE)):digest(p) for p in sorted(files)}
    dump(OUT/'artifact_manifest.json',dict(stage=18,files=len(hashes),sha256=hashes,scope='Stage18 only; excludes this manifest and Python bytecode.'))
    print('finalized stage18',len(hashes),'artifacts',flush=True)
