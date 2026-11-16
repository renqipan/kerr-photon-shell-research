"""Outward result summary, progress figure, runtime and lossless manifests."""
from stage20_common import *
import platform,flint,numpy,scipy,mpmath,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
helpers=module('stage18_outward_helpers',S18/'finalize.py');directed=helpers.directed


if __name__=='__main__':
    audit=load(OUT/'audit.json');assert audit['all_passed'] and audit['subsequent_theory']['pure_v_component_window_growth_polynomial']
    v=load(OUT/'validation.json');main=v['functionals'];full=v['whole_shell_functional'];cap=v['cap_budget'];lead=v['leading_lower']
    v['audit_all_passed']=True;v['physical_coverage']=load(OUT/'physical_summary.json');v['pure_v_growing_window']=load(OUT/'growing_window.json');dump(OUT/'validation.json',v)
    for p in sorted((OUT/'peano').glob('*.json')):
        raw=p.read_bytes();data=gzip.compress(raw,compresslevel=9,mtime=0);assert gzip.decompress(data)==raw
        p.with_suffix('.json.gz').write_bytes(data);p.unlink()
    dump(OUT/'runtime.json',dict(python=platform.python_version(),python_flint=flint.__version__,numpy=numpy.__version__,scipy=scipy.__version__,
        mpmath=mpmath.__version__,matplotlib=matplotlib.__version__,arb_precision_bits=flint.ctx.prec,series_order=4,python_executable=sys.executable))
    fig,axs=plt.subplots(1,3,figsize=(12.7,3.9),layout='constrained');colors=['#8aa8bf','#7096b3','#17665e']
    ratios=[100*number(load(s/'results/functional_summary.json')['relative_over_geometry_lower']) for s in [S18,S19]]+[100*number(main['relative_over_geometry_lower'])]
    axs[0].bar(['18','19','20'],ratios,color=colors);axs[0].axhline(2,color='#9b6548',lw=1,ls='--')
    axs[0].set(title='Original main functional',xlabel='Research stage',ylabel='Upper / positive geometry lower (%)',ylim=(0,2.9))
    for i,r in enumerate(ratios):axs[0].text(i,r+.04,f'{r:.4f}%',ha='center',fontsize=9)
    bv=[number(load(S12/'results/cap_refined_s512.json')['BV_upper'])/1e-10,number(cap['main_BV_upper'])/1e-10]
    axs[1].bar(['19 retained','20'],bv,color=colors[1:]);axs[1].set(title='Dominant main cap BV',ylabel='Certified upper (1e-10 sr)',ylim=(0,1.2))
    for i,r in enumerate(bv):axs[1].text(i,r+.02,f'{r:.5f}',ha='center',fontsize=9)
    oldlead=decode(load(S19/'results/leading_lower.json')['critical_leading_coefficient_lower_exact']);newlead=decode(lead['critical_leading_coefficient_lower_exact'])
    axs[2].bar(['19','20'],[number(oldlead),number(newlead)],color=colors[1:]);axs[2].set(yscale='log',ylim=(1e-30,1e-8),title='Uniform model coefficient lower',xlabel='Research stage',ylabel='Positive lower bound, critical family')
    fig.savefig(OUT/'research_progress.png',dpi=180);plt.close(fig)
    note=f'''# Stage 20 results

Completed on 2026-11-16. Research baseline: `f864ca4`, including the
[stage-19 research assessment](../research_assessment_stage19.md).
The numerical baseline remains `376d8ad`. Historical research is read-only.
Upper/lower inequalities below use outward decimal rounding.

## Finite benchmark

$\\kappa=10^{{-3}}$, $n=20$, $i=i_*$, $R_o=30$, $R_s=10$,
$w\\le0.01$, main $Z\\in[0,24]$.

| Quantity | Certified result |
|---|---:|
| Original main midpoint-functional upper | {directed(main['original_midpoint_deviation_upper'])} sr |
| Same upper / positive geometry lower | {directed(100*arb(main['relative_over_geometry_lower']),6)}% |
| Reduction from stage 19 | approximately {100*number(main['reduction_from_stage19_fraction']):.6f}% |
| Both-sign complete-phase convex prefix | $Z\\le2.42431640625$ |
| Negative-sign convex prefix | $Z\\le2.46533203125$ |
| Full-shell original midpoint-functional upper | {directed(full['whole_shell_original_functional_upper'])} sr |
| Full-shell upper / geometry lower | {directed(100*arb(full['relative_over_geometry_lower']),6)}% |
| Main original cap BV upper | {directed(cap['main_BV_upper'])} sr |
| Main BV reduction | approximately {100*number(cap['main_BV_reduction_from_stage19_fraction']):.6f}% |
| Main azimuth-average interval | [{directed(cap['main_average_lower'],lower=True)}, {directed(cap['main_average_upper'])}] sr |
| Full-shell hybrid cap discrepancy upper | {directed(cap['whole_shell_cap_discrepancy_upper'])} sr |
| Full physical source fraction | [{directed(cap['source_fraction_lower'],lower=True)}, {directed(cap['source_fraction_upper'])}] |
| Retained complementary cap discrepancy upper | {directed(cap['complete_complement_cap_discrepancy_upper'])} sr |
| Retained residual complementary geometric fee | {directed(cap['remaining_geometry_upper'])} sr |

There are 49,152 new sharp C3 boxes, 480 complete sign groups, and
94,112 exact rational Peano slabs. All 512 original parent choices are
disjoint complete covers. Signed interval-Newton contraction closes
gaps in the convex frontier; previously certified isolated intervals
then extend the negative-sign contiguous prefix further.

The BV refinement has 511 successful splits from 512 requests and
28,427 final cells. One failed radial-jet split retains its parent.
All 1,022 new retained child evaluations are independently replayed.
The main BV term still dominates the cap error. The complementary
budget is inherited without new tightening. The full-source fraction
remains broad; a smaller geometric functional does not imply percent
accuracy for the physical finite-cap fraction.

The original full-shell functional sums physical roots on each fold
sheet and extends the density by zero outside its phase-dependent
support. Its turning contribution includes both area and isolated
midpoint mass. The inherited approximately 1.66349% exact-midpoint
predictor certificate is a separate quantity. No full-shell inverse
source-phase BV finiteness is asserted.

## Complete declared physical mains

All **103 of 103 declared physical main domains** now have complete
original-functional control. The 253,333 canonical rectangles retain
their stage-18/19 C3 certificates; all **681,744** new exterior leaves
are excluded with fresh replay and exact binary partition checks.
No failed exclusion is silently dropped or charged as a finite C3 leaf.
The proof uses fixed-$x$ time monotonicity and full-box period/phase
bounds, never monotonicity of $N=\\Lambda/T$.

[Each physical-main functional upper](results/physical_functionals.json)
is recorded. The 103 shell complements and declaration-rounding
collars remain separate. These results do not certify 103 full-shell
original functionals or a continuous parameter theorem.

## Quantitative theory advanced beyond the interrupted audit

The critical model coefficient is uniformly at least
**{directed(newlead,lower=True)}** on $1\\le s\\le6$, $|\\nu|\\le1$,
improving the earlier positive lower by approximately
{lead['improvement_factor']:.6e}. The proof uses strict interval model-time
brackets on 64 disjoint tiles rather than sampled coefficient minima.

Period and normalized cancelled-screen critical log-width derivatives
now have explicit constants through order three. A further 144-cube
certificate transmits the critical label drift to all three radial
coefficients through order three. For example, the third normalized
critical-minus-frozen derivative of $A$ is at most $173.131822\\,w/h$.
It composes with the inherited ordinary model comparison as
$L_j S+M_jw/h$, on the common small-parameter domain stated in
[the quantitative proof](quantitative_progress.md).
An explicit sufficient window threshold bounds these components by
$b^2[L_j(2R^2+4\\sqrt D)+M_jD]$, proving polynomial growth for these
pure log-width pieces. It does not control the complete window error.

For the fixed physical far region $x\\ge0.1$, a continuous interval-spin
certificate gives

$$
\\mathcal E_{{\\rm far}}\\le227e^{{-0.306n}}\\ \\mathrm{{sr}},
\\qquad n\\ge64,\\quad0<\\kappa\\le10^{{-9}},\\quad
|i-i_*|\\le10^{{-6}}.
$$

Area and isolated midpoint trace are bounded separately, with coarea
handling the turning and support boundaries. No division by source
azimuth velocity occurs. Combining this with the improved model
coefficient yields the explicit component estimate

$$
\\frac{{\\mathcal E_{{\\rm far}}}}{{\\kappa^2C(s,\\nu)}}
\\le4\\times10^{{-101}}\\kappa^{{1/6}},\\qquad
1\\le n\\kappa^{{1/3}}\\le6,\\quad|\\nu|\\le1,\\quad
0<\\kappa\\le10^{{-9}}.
$$

An exact 1,001-term positive Taylor comparison verifies the exponential
constant used here. This is a usable power, amplitude and threshold
for the **fixed far component**, not the complete remainder.
The inner/intermediate growing-window tails, mixed derivatives,
integrated time/event inversion and finite-spin leading-coefficient
error remain open. The full-shell $\\kappa^{{1/6}}$ target stays conditional.

## Verification

All new exterior exclusions, BV children, phase envelopes, rational
Peano integrals and selected-cover assemblies are checked. Expensive
sharp C3 quadrature jets have 50 deterministic spot replays; they are
not all re-integrated by the audit. There are 21 independent MP80 cases:
five model quartic integrals, six critical prefactors, four far-chart
radial integrals and six moving radial C3 roots. Stage-18 and stage-19
manifests retain 1,733 and 2,445 unchanged files respectively.

Early failed pilot logs are diagnostic history, not passing proof
inputs. See [audit](results/audit.json), [validation](results/validation.json),
[methods](methods.md), [quantitative proof](quantitative_progress.md),
[input inventory](results/input_inventory.json) and
[proof dependencies](proof_dependencies.md), with
[Chinese reproduction instructions](README.md). Peano metadata are
packed losslessly; runtime versions are recorded separately.

![Stage 20 research progress](results/research_progress.png)
'''
    (HERE/'results_summary.md').write_text(note)
    paths=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json']
    hashes={str(p.relative_to(HERE)):digest(p) for p in sorted(paths)}
    dump(OUT/'artifact_manifest.json',dict(stage=20,files=len(hashes),sha256=hashes,scope='Stage20 only; excludes this manifest and Python bytecode. Diagnostic logs are retained but are not passing certificate inputs.'))
    print('finalized stage20',len(hashes),'artifacts',flush=True)
