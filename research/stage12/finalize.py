"""Outward summaries of complete budgets; English research reports."""
from common import *
import csv,platform
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING
from importlib.metadata import version

def endpoint(value,lower=False):
    x=arb(value).lower() if lower else arb(value).upper();m,e=x.man_exp()
    with localcontext() as c:
        c.prec=130;c.rounding=ROUND_FLOOR if lower else ROUND_CEILING
        x=Decimal(int(m))*Decimal(2)**int(e)
        if not x:return '0'
        unit=Decimal(10)**(x.adjusted()-9)
        return str(x.quantize(unit,rounding=c.rounding))
def pair(lo,hi):return f'[{endpoint(lo,True)}, {endpoint(hi)}]'

def main():
    old=list(csv.DictReader((PREV/'results/complete_grid.csv').open()));combined=[]
    for i,row in enumerate(old):
        r=load(OUT/f'tubes_{i:03d}.json');lower=arb(row['full_lower']).lower();main=min(arb(row['main_upper']).upper(),arb(r['main_upper']).upper())
        tail=min(arb(row['complement_upper']).upper(),arb(r['complement_upper']).upper());source=f'tubes_{i:03d}.json'
        p=OUT/f'omissions/low_order_{i:03d}.json'
        if p.exists() and arb(load(p)['chosen_upper']).upper()<tail:tail=arb(load(p)['chosen_upper']).upper();source=str(p.relative_to(OUT))
        upper=(main+tail).upper();error=((upper-lower)/(upper+lower)).upper()
        combined.append(dict(case_index=i,**{k:row[k] for k in ['kappa','n','observer','nu','scaled_n']},
            main_lower=str(lower),main_upper=str(main),complement_upper=str(tail),full_lower=str(lower),full_upper=str(upper),
            midpoint_relative_error_upper=str(error),true_relative_error_for_midpoint_upper=str(((upper-lower)/(2*lower)).upper()),
            old_main_upper=row['main_upper'],old_complement_upper=row['complement_upper'],old_midpoint_relative_error_upper=row['midpoint_relative_error_upper'],
            main_upper_improvement_factor=number(arb(row['main_upper'])/main),complement_upper_improvement_factor=number(arb(row['complement_upper'])/tail),complement_source=source))
    with (OUT/'complete_grid.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,fieldnames=list(combined[0]));w.writeheader();w.writerows(combined)
    cap=load(OUT/'cap_refined_s512.json');base=load(PREV/'results/validation.json')['BV'];mid=load(OUT/'midpoint_l256_t8.json')
    ml=arb(mid['midpoint_lower']).lower();mu=arb(mid['midpoint_upper']).upper()
    mid['reported_interval_center']=str((ml+mu)/2)
    mid['reported_center_full_shell_error_upper']=str((arb(mid['full_shell_midpoint_prediction_error_upper']).upper()+(mu-ml)/2).upper())
    environment=dict(python=platform.python_version(),platform=platform.platform(),flint_precision_bits=160,
                     packages={n:version(n) for n in ['python-flint','numpy','scipy','mpmath','matplotlib']})
    dump(OUT/'environment.json',environment)
    stats=dict(cases=103,main_upper_bounds_improved=sum(r['main_upper_improvement_factor']>1.000001 for r in combined),
               complement_upper_bounds_improved=sum(r['complement_upper_improvement_factor']>1.000001 for r in combined),
               maximum_main_improvement_factor=max(r['main_upper_improvement_factor'] for r in combined),
               maximum_complement_improvement_factor=max(r['complement_upper_improvement_factor'] for r in combined),
               normalized_halfwidth_below_1_percent=sum(number(r['midpoint_relative_error_upper'])<.01 for r in combined),
               normalized_halfwidth_below_10_percent=sum(number(r['midpoint_relative_error_upper'])<.1 for r in combined))
    bv_reduction=1-number((arb(cap['BV_upper'])-arb(cap['BV_lower']))/(arb(base['BV_upper'])-arb(base['BV_lower'])))
    av_reduction=1-number((arb(cap['average_upper'])-arb(cap['average_lower']))/(arb(base['average_upper'])-arb(base['average_lower'])))
    validation=dict(stage=12,grid=stats,critical_cap=cap,geometric_midpoint=mid,
        BV_enclosure_width_reduction_fraction=bv_reduction,azimuthal_average_width_reduction_fraction=av_reduction,
        claims=dict(all_103_complete_geometric_budgets_retained=True,new_cap_Kerr_evaluations=True,
            original_declared_main_midpoint_functional_certified=True,full_shell_midpoint_prediction_error_budget=True,
            uniform_relative_o1_argument_under_prior_analytic_inputs=True,explicit_uniform_powerlaw_rate=False,
            original_full_shell_BV_functional_certified=False,original_complement_midpoint_functional_certified=False,
            all_103_intervals_narrow=False,manuscript_included=False),
        audit=load(OUT/'audit.json'),environment=environment,independent_physics=load(OUT/'physics_validation.json'),
        limitations=['Qualitative uniform-limit proof uses retained stage-9 domination and compact Kerr/phase asymptotics; it is not an independent proof of all earlier analytic inputs.',
                     'Certified midpoint deviation uses conservative practical slopes and retained fallback majorants; actual width is reported.',
                     'A hybrid full-shell source error is not the original BV functional on the full shell.',
                     'Finite-parameter certificates supply no explicit uniform asymptotic power-law rate.'])
    dump(OUT/'validation.json',validation)
    text=f'''# Stage 12 results

This stage refines complete finite-parameter budgets and records a qualitative
uniform relative-limit argument. It does not complete the original full-shell
BV functional or a new explicit power-law relative remainder.

## All 103 geometric budgets

- {stats['main_upper_bounds_improved']} main upper bounds and {stats['complement_upper_bounds_improved']} complement upper bounds improve by more than one part per million.
- Maximum upper-bound reduction factors: {stats['maximum_main_improvement_factor']:.6g} (main) and {stats['maximum_complement_improvement_factor']:.6g} (complement).
- Complete intervals with normalized half-width below 1%: {stats['normalized_halfwidth_below_1_percent']}; below 10%: {stats['normalized_halfwidth_below_10_percent']}.
- All positive lower bounds are inherited certified bounds. No upper-bound improvement is promoted to a new lower bound.
- Cases 0, 1, 4 each resume a complete 64,000-leaf low-order complement cover to 72,000 leaves, retaining all crossings and the zero-width strip.

The normalized half-width is $(U-L)/(U+L)$. Relative error with respect to the
unknown true area instead uses $(U-L)/(2L)$ for the reported interval midpoint.
Both are saved in [the complete grid](results/complete_grid.csv). Many intervals
remain broad.

## Original cap BV and azimuthal average

Exact critical inclination, $\\kappa=10^{{-3}}$, $n=20$, $R_o=30$, $R_s=10$,
cap radius $0.4$, $w\\le0.01$, declared near-branch $Z\\in[0,24]$:

| Quantity | Certified enclosure (sr unless dimensionless) |
|---|---|
| Original cap BV functional on the declared main | {pair(cap['BV_lower'],cap['BV_upper'])} |
| Azimuthally averaged main source area | {pair(cap['average_lower'],cap['average_upper'])} |
| Complete true cap-source area, with full geometric complement | {pair(cap['source_lower'],cap['source_upper'])} |
| Complete source fraction | {pair(cap['fraction_lower'],cap['fraction_upper'])} |

{cap['successful_splits']} successful binary replacements use {cap['new_Kerr_cells']}
new Kerr cell evaluations. The BV enclosure width falls by **{100*bv_reduction:.4g}%**
and the average-integral width by **{100*av_reduction:.4g}%**, compared with stage 11.
Historical-cover intersection alone gives no material improvement. All
unsuccessful replacements retain their parent certificates.

## Geometric midpoint functional

The original symmetric absolute-deviation functional on the complete declared
critical event chart is enclosed by
**{pair(mid['functional_lower'],mid['functional_upper'])} sr**.
The main-domain midpoint predictor is enclosed by
**{pair(mid['midpoint_lower'],mid['midpoint_upper'])} sr**.
Adding the entire complementary geometric budget gives a full-shell predictor
error upper bound of **{endpoint(mid['full_shell_midpoint_prediction_error_upper'])} sr**,
or **{100*number(mid['error_over_positive_geometry_lower_upper']):.6g}%** of the retained
positive full geometric lower bound.

That bound compares the exact predictor $M_D$ with the exact area. If the
center of the reported $M_D$ enclosure is used as a numerical prediction,
its enclosure half-width must also be added; the resulting error upper
bound is **{endpoint(mid['reported_center_full_shell_error_upper'])} sr**.

This is a certificate of the actual absolute-deviation functional, with
{mid['leaves']} complete leaves. It is not the 0.46% half-width certificate of
the separate stage-11 geometric-area interval. Conservative derivative
enclosures and all-phase fallback majorants may make this functional bound
much wider than the numerical midpoint prediction's actual error.

## Uniform remainder and full-shell control

[The analytic argument](uniform_remainder.md) establishes a uniform relative
$o(1)$ limit on compact positive scaled-order and specified observer parameter
families, under the earlier single-order domination and compact Kerr inputs.
The proof uses uniform compact inversion, a common integrable envelope, and
a strictly positive minimum leading coefficient. It provides no explicit
power or practical-spin constant.

The exact full-shell source-discrepancy budget is the declared-main BV
budget plus the entire complementary geometric area. This controls the
full-shell discrepancy without identifying that hybrid budget with the
original full-shell BV functional. The latter, and the complementary
midpoint functional, remain open. Phase-sign or stationary-phase control
is required; finite geometric area alone is insufficient.

## Validation and limits

The archive audit replays every new necessary-width exclusion, checks full
binary partitions and positive sums, and verifies retained input hashes.
Twenty-four independent MP80 phase-derivative and scalar density/speed checks
pass in the recorded python-flint 0.9.0 environment. These finite-difference
checks are implementation diagnostics, not mathematical derivative bounds.
The audit also counts {validation['audit']['inherited_sign_records_needing_kernel_replay']}
early inherited leaves whose printed sign balls are too wide for a strict
sign replay. Their original validated-run assertions and unchanged hashes
are retained; their expensive kernels were not independently recomputed.
New leaf evaluations store separate positive endpoint witnesses. Twelve
independent polar ODE rays and four complete Hamilton rays pass event counts
and endpoint checks in this environment.
No new radiation-transfer or moving-source model is introduced.

![Retained and refined certified bounds](results/refinement_comparison.png)
'''
    (HERE/'results_summary.md').write_text(text)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    fig,axes=plt.subplots(1,3,figsize=(13,3.7),constrained_layout=True)
    axes[0].plot(range(103),[number(r['old_midpoint_relative_error_upper']) for r in combined],'.',label='Stage 11',ms=3)
    axes[0].plot(range(103),[number(r['midpoint_relative_error_upper']) for r in combined],'.',label='Stage 12',ms=3)
    axes[0].set(yscale='log',xlabel='Case index',ylabel='Certified normalized half-width');axes[0].legend()
    axes[1].plot(range(103),[r['main_upper_improvement_factor'] for r in combined],'.',label='Main',ms=3)
    axes[1].plot(range(103),[r['complement_upper_improvement_factor'] for r in combined],'.',label='Complement',ms=3)
    axes[1].set(yscale='log',xlabel='Case index',ylabel='Upper-bound reduction factor');axes[1].legend()
    for j,(lo,hi,label) in enumerate([('BV_lower','BV_upper','Original BV'),('average_lower','average_upper','Azimuthal average')]):
        for offset,value,color in [(-.12,base,'C0'),(.12,cap,'C1')]:
            L,U=number(value[lo]),number(value[hi]);axes[2].errorbar(j+offset,(L+U)/2,yerr=(U-L)/2,fmt='o',color=color,capsize=3)
    axes[2].set_xticks([0,1],['Original BV','Azimuthal average']);axes[2].set(yscale='log',ylabel='Certified enclosure (sr)')
    fig.savefig(OUT/'refinement_comparison.png',dpi=180);plt.close(fig)
    ignored={'artifact_manifest.json','audit_execution.txt','finalize_execution.txt'}
    files=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name not in ignored]
    dump(OUT/'artifact_manifest.json',dict(sha256={str(p.relative_to(HERE)):digest(p) for p in sorted(files)},
          baseline_manifest_sha256=digest(PREV/'results/artifact_manifest.json')))
    print(json.dumps(dict(grid=stats,BV_width_reduction=bv_reduction,average_width_reduction=av_reduction,midpoint=mid),indent=2))

if __name__=='__main__':main()
