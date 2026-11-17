"""Outward summaries, standalone figure and stage-only artifact inventory."""
from stage24_common import *
import platform,flint,numpy,scipy,mpmath,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
directed=module('stage24_decimal_helpers',S18/'finalize.py').directed


if __name__=='__main__':
    a=load(OUT/'audit.json');assert a['all_passed']
    for section in ['constants','diagnostics']:
        for p,h in a[section]['certificate_sha256'].items():assert digest(ROOT/p)==h
    from assess_scope import calculate
    dump(OUT/'scope_assessment.json',calculate())
    v=load(OUT/'validation.json');c=v['cap_budget'];f=v['whole_shell_functional'];opt=v['geometric_uniform_theorem'];coeff=v['source_leading_coefficient']
    assert v['scope']['external_review_deferred_by_user'] and not v['scope']['research_scope_frozen']
    dump(OUT/'runtime.json',dict(python=platform.python_version(),python_flint=flint.__version__,numpy=numpy.__version__,scipy=scipy.__version__,
        mpmath=mpmath.__version__,matplotlib=matplotlib.__version__,arb_precision_bits=flint.ctx.prec,
        closure_diagnostics_decimal_digits=100,other_scalar_diagnostics_decimal_digits=80,python_executable=sys.executable))
    prior=load(S23/'results/validation.json');colors=['#7b9bb5','#21685c']
    fig,ax=plt.subplots(1,3,figsize=(13,4),layout='constrained')
    thresholds=[decode(prior['geometric_uniform_theorem']['kappa_threshold_lower_exact'])]+[decode(r['kappa_threshold_lower_exact']) for r in opt['records']]
    xx=[number(q.log()/arb(10).log()) for q in thresholds]
    ax[0].barh(['Stage 23','24: 25% target','24: 10% target','24: 1% target'],[q+100 for q in xx],left=-100,color=[colors[0]]+[colors[1]]*3)
    ax[0].set(title='Geometric theorem domain',xlabel='log10(kappa threshold)',xlim=(-100,0))
    for i,q in enumerate(xx):ax[0].text(q+1,i,f'{q:.2f}',va='center')
    for i,cap in enumerate([prior['cap_budget'],c]):
        lo=number(cap['main_average_lower'])*1e10;hi=number(cap['main_average_upper'])*1e10;mid=(lo+hi)/2
        ax[1].errorbar(i,mid,yerr=[[mid-lo],[hi-mid]],fmt='o',capsize=8,color=colors[i])
        lo=100*number(cap['source_fraction_lower']);hi=100*number(cap['source_fraction_upper']);mid=(lo+hi)/2
        ax[2].errorbar(i,mid,yerr=[[mid-lo],[hi-mid]],fmt='o',capsize=8,color=colors[i])
    ax[1].set(title='Main azimuth-average enclosure',ylabel='Area / 1e-10 sr',xticks=[0,1],xticklabels=['23','24'],ylim=(5,7.5))
    ax[2].set(title='Actual finite-source interval',ylabel='Source fraction (%)',xticks=[0,1],xticklabels=['23','24'],ylim=(0,6))
    fig.savefig(OUT/'research_progress.png',dpi=180);plt.close(fig)
    metrics=[
        ('Main cap BV upper',directed(c['main_BV_upper'])+' sr'),
        ('Main azimuth-average interval',f"[{directed(c['main_average_lower'],lower=True)}, {directed(c['main_average_upper'])}] sr"),
        ('Inherited complement cap discrepancy',directed(c['complete_complement_cap_discrepancy_upper'])+' sr'),
        ('Residual geometric fee, already in complement',directed(c['remaining_geometry_upper'])+' sr'),
        ('Whole-shell hybrid cap discrepancy upper',directed(c['whole_shell_cap_discrepancy_upper'])+' sr'),
        ('Actual finite-source area interval',f"[{directed(c['whole_shell_source_lower'],lower=True)}, {directed(c['whole_shell_source_upper'])}] sr"),
        ('Actual finite-source fraction interval',f"[{directed(100*arb(c['source_fraction_lower']),6,lower=True)}%, {directed(100*arb(c['source_fraction_upper']),6)}%]"),
        ('Unchanged original full-shell functional upper',directed(f['whole_shell_original_functional_upper'])+' sr'),
        ('Unchanged original upper / geometry lower',directed(100*arb(f['relative_over_geometry_lower']),6)+'%'),
        ('Unchanged both-sign full-phase convex prefix',str(min(v['functionals']['complete_phase_convex_prefix_by_sign'].values()))),
        ('Symmetric BV estimator fraction-width floor',directed(100*arb(v['source_uncertainty']['symmetric_BV_estimator_fraction_width_floor']),6,lower=True)+' percentage points')]
    metrics='\n'.join(f'| {k} | {z} |' for k,z in metrics)
    windowrows='\n'.join(f"| {100*number(r['target_relative_upper']):g}% | {r['relative_amplitude']} | {directed(decode(r['kappa_threshold_lower_exact']),lower=True)} | {directed(decode(r['common_relative_upper_at_threshold_exact']))} | {r['r_at_threshold']} |" for r in opt['records'])
    p=coeff['polar_cap_factor_exact'];p0=f"[{directed(decode(coeff['polar_cap_factor_lower_exact']),lower=True)}, {directed(decode(coeff['polar_cap_factor_upper_exact']))}]"
    lower=directed(decode(coeff['source_leading_coefficient_lower_exact']),lower=True)
    finite=v['new_finite_shell'];full=directed(finite['whole_shell_original_functional_upper']);comp=directed(finite['complement_original_functional_upper'])
    text=r'''# Stage 24 results: effective thresholds, finite source and representative support

Completed on 2026-11-17, based on commit 6c91730. Stages 1–23 remain
immutable. Printed bounds are rounded outward. External independent
review is deferred at the user's request. The project is not frozen.

## 1. The tail bottleneck is substantially reduced

This round does not extend the fixed-window inverse tables. The
unchanged old-rate tail code already passes at minimum radius 20,
while its specific small-width assertion fails at 16. Radius 64 was
therefore unnecessarily restrictive. Replacing $n-1\ge n/2$ by
$n-1\ge0.999n$ on $\kappa\le10^{-9}$ improves the certified exponential
rate from about 1.133811 to more than 2.2653544452. The complete root
graph, event-slope and screen certificate passes at minimum radius 10.
This is a certified usable radius, not a proof of the smallest possible one.

A positive leading-quartic moment improves the model clock denominator
prefactor by more than 401.59. Continuous positive polynomial
majorants now cover every $R\ge32$ in the listed common domain, with
$K_1\le97504.254$ and $K_2\le2004924.615$ in the relative density error
$K_1R^2b+K_2R^6b^2$. The optional absolute inverse C3 domain remains
$R\ge64$ and is not needed in this argument.

Using core/tail ratio $8/5$ and an affine growing window gives these
certified tradeoffs. The search does not claim global optimality.

| Target upper at threshold | Amplitude $A$ | Lower usable $\kappa$ threshold | Certified common relative upper there | Tail radius there |
|---:|---:|---:|---:|---:|
{{WINDOWS}}

On the same physical shell and critical family $|\nu|\le1$,
$1\le n\kappa^{1/3}\le6$, each row proves internally

$$
\left|\frac{G_\kappa}{\kappa^2C}-1\right|,\quad
\left|\frac{M_\kappa}{\kappa^2C}-1\right|,\quad
\frac{\mathcal E_\kappa}{\kappa^2C}\le A\kappa^{1/6}
$$

throughout its threshold domain. The 25-percent target row improves
the stage 23 threshold by more than $10^{67}$ and reduces the amplitude
from 2,605,571 to 7,175. Its verified upper is about 19.758 percent;
the target is not substituted for the actual error bound. The threshold
is still far below the practical benchmark $\kappa=10^{-3}$.

At this row the core comparison contributes about 95 percent of the
error sum; the first clock guard uses about 18.32 percent of its limit.
The active bottleneck has moved toward the clock/density comparison
constants. The [proof](threshold_proof.md) and
[continuous certificate](results/optimized_window.json) specify all
guards, root/support correspondence and same-model tail conventions.
These are geometric results, not an explicit finite-source power rate.

## 2. A positive finite-source leading coefficient

For the static equatorial cap with radius 0.4, the new internal compact
fast-azimuth argument, followed by the full positive tail bound, gives
the qualitative uniform complete-single-order limit

$$
A_{\kappa,\mathrm{cap}}/\kappa^2
=p_{0.4}C(s,\nu)+o(1),\qquad s=n\kappa^{1/3}.
$$

The cap factor is certified in {{P0}}, containing the independent
MP80 value 0.03919701704723115695. Multiplying by the inherited positive
geometric lower gives $C_{\mathrm{cap}}\ge{{CMIN}}$.
The 2,048-slab quadrature removes the polar cap-edge square root
analytically and bounds the complete second derivative on every slab.
The factor agrees with the earlier stage 7 broad-band value; its new
application to a complete single integer order follows from the
[compact selection proof](source_limit.md), not restriction of a
two-dimensional weak-limit theorem.

Six validated physical BV phase derivatives at $\kappa=10^{-6},10^{-9},
10^{-12}$, both critical offsets, agree with the independent leading
positive integral ratio. These are compact point diagnostics, not a
global source-rate proof. An explicit full-shell source exponent,
amplitude and threshold still require quantitative growing-window
azimuth/selector and boundary estimates. A source-weighted isolated
midpoint is not asserted to have this leading coefficient.

## 3. Practical source interval and its dominant limitation

The benchmark remains $\kappa=10^{-3}$, $n=20$, $i=i_*$, radii 10 and
30, $w\le0.01$, main $0\le Z\le24$. The original geometric functional
and convex coverage are inherited without improvement this round.

| Quantity | Certified result |
|---|---:|
{{METRICS}}

All 1,024 BV refinements succeed; the complete main now has 30,984
leaves. Each of the 2,048 new children is replayed, including the eight
polar-average phase slabs when nonzero. The average interval width
decreases by more than 11.8198 percent, while the BV upper decreases
by about 0.216657 percent. The source fraction remains broad.

The reported width floor applies only to the present symmetric
average-plus/minus-BV enclosure even with exact integrals. It is not
irreducible physical uncertainty. Further shared-box/edge refinement
is useful, but direct source oscillation cancellation is needed to
go beyond that estimator's floor. The
[ranked parent contributions](results/uncertainty_budget.json) and
[methods](methods.md) locate the remaining refinable dependencies.

The main BV, inherited complement discrepancy and residual geometric
fee are reported separately. The fee is already in the complement
and is not added twice. Geometric functional percentages are not
finite-source relative precisions.

## 4. Representative ordinary inclination and low order

Case 6, $\kappa=10^{-3},n=12,i=60^\circ$, now has complete same-native-label
original-functional control: full upper {{FULL}} sr, of which the
complement area-plus-midpoint charge is {{COMP}} sr. This bound remains
conservative. The full 192-tile complement replay checks 3,456 roots
and 24,576 period-aware slope boxes. Its inner visible collar reaches
below $2\kappa$, while the outer inverse requires a bracket extending
beyond 2.7. A 50-degree edge template cannot be carried over unchanged.

Width cutoff tests on the complete declared mains of cases 0, 1 and 6
show that $w=0.01$ truncation is inactive there. Cases 0 and 1 are
low-order $n=7$ at 75 and 85 degrees; 101 and 39 fresh cutoff/slope
boxes settle overbroad canonical root enclosures. Their shell
complements remain open. All 103 declared physical mains and rounded
inclusions remain inherited complete; seven full shells are complete,
cases 3, 5, 6, 10, 12, 17 and 24, leaving 96 complements. The
[per-case inventory](results/shell_completion.json) preserves original
references and sources. Finite coverage is not a continuous-family proof.

## 5. Verification and next scientific decisions

The [internal audit](results/audit.json) recomputes all new continuous
constants, cap quadrature and cutoff certificates, validates the clock
triangle and adaptive root-graph partitions, replays every new finite
root/slope and BV child, and checks the immutable prior manifests and
direct Git-blob inputs. There are 19 independent high-precision point
diagnostics: six MP100 full-phase geometric comparisons, four MP80
tail points, three MP80 finite densities and six exact interval/MP80
source-speed comparisons, plus the independent MP80 cap-factor check.
These checks are distinct from the analytic proof, proof-assistant
verification and external mathematical review.

The [completion assessment](completion_assessment.md) recommends focused
continuation: quantitative source selection, oscillation bounds beyond
the BV floor, tighter clock/density constants at fixed useful accuracy,
and representative complements only where they affect a scientific
claim. No new fixed inverse table is required. The finite methods
manuscript and the uniform effective theory retain separate acceptance
criteria. External review is deferred this round; no manuscript is
submitted and no automatic scope freeze is imposed.

![Certified thresholds and finite-source enclosures](results/research_progress.png)
'''
    for k,z in dict(WINDOWS=windowrows,P0=p0,CMIN=lower,METRICS=metrics,FULL=full,COMP=comp).items():text=text.replace('{{'+k+'}}',z)
    (HERE/'results_summary.md').write_text(text)
    paths=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json']
    hashes={str(p.relative_to(HERE)):digest(p) for p in sorted(paths)}
    dump(OUT/'artifact_manifest.json',dict(stage=24,files=len(hashes),sha256=hashes,
        scope='Stage 24 only, excluding this manifest and bytecode. Prior stages are immutable. External review deferred.'))
    print('finalized stage24',len(hashes),'artifacts',flush=True)
