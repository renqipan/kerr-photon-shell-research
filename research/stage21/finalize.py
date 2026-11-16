"""Outward English summary, runtime, figure and lossless artifact inventory."""
from stage21_common import *
import platform,flint,numpy,scipy,mpmath,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
helpers=module('stage18_decimal_helpers',S18/'finalize.py');directed=helpers.directed


if __name__=='__main__':
    a=load(OUT/'audit.json');assert a['all_passed'] and a['constants']['actual_window_membership']
    for name,h in a['constants']['certificate_sha256'].items():assert digest(ROOT/name)==h
    v=load(OUT/'validation.json');assert v['scope']['event_window_membership'] and not v['scope']['finite_parameter_leading_error']
    f,c,full=v['functionals'],v['cap_budget'],v['whole_shell_functional'];tail=v['radial_growing_tail'];inv=v['event_inverse'];bv=load(OUT/'main_bv.json')
    v['audit_all_passed']=True;v['known_full_shell_original_functional_cases']=[3,10,17];dump(OUT/'validation.json',v)
    for p in sorted((OUT/'peano').glob('*.json')):
        raw=p.read_bytes();data=gzip.compress(raw,compresslevel=9,mtime=0);assert gzip.decompress(data)==raw
        p.with_suffix('.json.gz').write_bytes(data);p.unlink()
    dump(OUT/'runtime.json',dict(python=platform.python_version(),python_flint=flint.__version__,numpy=numpy.__version__,scipy=scipy.__version__,
        mpmath=mpmath.__version__,matplotlib=matplotlib.__version__,arb_precision_bits=flint.ctx.prec,total_Taylor_degree=3,python_executable=sys.executable))
    old=load(S20/'results/validation.json');fig,axs=plt.subplots(1,3,figsize=(12.6,3.8),layout='constrained');colors=['#7096b3','#17665e']
    values=[100*number(old['functionals']['relative_over_geometry_lower']),100*number(f['relative_over_geometry_lower'])]
    axs[0].bar(['20','21'],values,color=colors);axs[0].set(title='Original benchmark main functional',ylabel='Upper / positive geometry lower (%)',xlabel='Research stage',ylim=(0,2.1))
    for i,z in enumerate(values):axs[0].text(i,z+.03,f'{z:.4f}%',ha='center')
    bvs=[number(old['cap_budget']['main_BV_upper'])/1e-10,number(c['main_BV_upper'])/1e-10]
    axs[1].bar(['20','21'],bvs,color=colors);axs[1].set(title='Dominant main cap BV',ylabel='Certified upper (1e-10 sr)',xlabel='Research stage',ylim=(0,1.15))
    for i,z in enumerate(bvs):axs[1].text(i,z+.02,f'{z:.6f}',ha='center')
    axs[2].bar(['20','21'],[1,3],color=colors);axs[2].set(title='Complete-shell original functionals',ylabel='Certified finite cases',xlabel='Research stage',ylim=(0,4),yticks=[0,1,2,3,4])
    axs[2].text(0,1.12,'case 17',ha='center');axs[2].text(1,3.12,'cases 3, 10, 17',ha='center')
    fig.savefig(OUT/'research_progress.png',dpi=180);plt.close(fig)
    shellrows='\n'.join(f"| {r['case']} | {r['n']} | {directed(r['whole_shell_original_functional_upper'])} sr | {directed(r['complement_original_functional_upper'])} sr |" for r in v['new_full_shell_cases'])
    text=f'''# Stage 21 results

Completed on 2026-11-16, based on research commit `28b5c97`.
Stages 1–20 remain immutable. Printed inequalities use outward rounding.

## Finite benchmark and source budget

The benchmark is $\\kappa=10^{{-3}}$, $n=20$, $i=i_*$, $R_o=30$,
$R_s=10$, $w\\le0.01$, main $0\\le Z\\le24$.

| Quantity | Certified result |
|---|---:|
| Original main midpoint-functional upper | {directed(f['original_midpoint_deviation_upper'])} sr |
| Same upper / positive geometry lower | {directed(100*arb(f['relative_over_geometry_lower']),6)}% |
| Reduction from stage 20 | approximately {100*number(f['reduction_from_stage20_fraction']):.6f}% |
| Full-shell original midpoint-functional upper | {directed(full['whole_shell_original_functional_upper'])} sr |
| Full-shell upper / geometry lower | {directed(100*arb(full['relative_over_geometry_lower']),6)}% |
| Both-sign complete-phase convex prefix | $Z\\le2.48583984375$ |
| Negative-sign convex prefix | $Z\\le2.50634765625$ |
| Original main cap BV upper | {directed(c['main_BV_upper'])} sr |
| BV reduction from stage 20 | approximately {100*number(c['main_BV_reduction_from_stage20_fraction']):.6f}% |
| Main azimuth-average interval | [{directed(c['main_average_lower'],lower=True)}, {directed(c['main_average_upper'])}] sr |
| Full-shell hybrid cap discrepancy upper | {directed(c['whole_shell_cap_discrepancy_upper'])} sr |
| Actual physical source fraction | [{directed(c['source_fraction_lower'],lower=True)}, {directed(c['source_fraction_upper'])}] |
| Retained complementary cap discrepancy upper | {directed(c['complete_complement_cap_discrepancy_upper'])} sr |
| Retained residual geometric charge | {directed(c['remaining_geometry_upper'])} sr |

There are 35,328 new sharp C3 boxes, 468 complete sign groups and
68,771 exact rational Peano slabs. All 512 parent covers remain complete
and disjoint. The BV run requests 512 splits; {bv['successful_splits']} succeed,
one failed split retains its parent, and {bv['cells']:,} final leaves cover
the full main. All 1,022 new retained child evaluations are replayed.
The source interval remains broad. The complementary benchmark budget
is unchanged; its smallness is not reported as a new total-accuracy gain.
The retained approximately 1.66349% exact-midpoint-predictor certificate
is a separate posterior quantity.

## Physical coverage beyond the benchmark

All 103 declarations are proved contained in their already complete
physical-main atlases. There is no additional uncovered declaration
rounding collar. Existing main overcoverage and old charges are retained.

The two new low-order full-shell original-functional certificates are:

| Case | $n$ | Full-shell upper | Complement area-plus-midpoint charge |
|---:|---:|---:|---:|
{shellrows}

Both have $\\kappa=10^{{-3}}$, $i=i_*$, $R_o=30$, $R_s=10$.
Their bounds are conservative, especially at $n=7$. All 32,768 new
period-aware slope boxes and 2,488 root enclosures are replayed.
They use the same zero-extended, root-summed common-fold original
functional. Positive geometry and isolated midpoint mass charge the
complement; no inverse source-phase velocity or uncharged relabeling
is used. Known complete full-shell original-functional cases are now
3, 10 and 17. The other 100 shell complements remain open, despite
all 103 declared physical mains being complete.

## Mixed coefficients, time and event inversion

A 144-cube interval certificate bounds every mixed radial coefficient
derivative through total order three. It uses exact regular root vector
fields and implicit critical-potential reversion with
$\\Theta_u/h\\ge8$. Six independent MP80 cases check the mixed orders.

The finite two-leg time includes its differentiated moving endpoints.
Absolute mixed time bounds and the pure-width comparison

$$
|\\Lambda_{{\\rm critical}}^{{(j)}}-\\Lambda_{{\\rm frozen}}^{{(j)}}|
\\le\\frac wh(T_j\\Lambda_\\infty+F_j),\\qquad j=1,2,3
$$

are explicit; $T_j\\le(2.192774,23.720642,275.633667)$.
Mixed finite-parameter differences from the aligned leading model
have not yet been substituted for these absolute bounds.

A global physical inequality gives the necessary event tube
$w\\le989157765\\,b^4$, $b=\\kappa^{{1/3}}$. It uses the inherited analytic
global radial comparison and a fresh $T\\ge\\pi/12$ bound, not a
leading-model root proposal. In the reference window $R=64$ and
this $D$, the mixed inverse certificate gives
$-E_v\\ge{directed(decode(inv['negative_event_v_lower_times_b_exact']),lower=True)}/b$
for $\\kappa\\le{directed(decode(inv['kappa_threshold_lower_exact']),lower=True)}$.
All $|\\partial_Z^p\\partial_t^q\\log w|\\le I_{{pq}}b^q$ through total
degree three, and corresponding width-relative derivatives, have
explicit amplitudes. They are large and do not imply practical-spin
precision. The common domains and denominator bounds are stated in
[the quantitative note](quantitative_progress.md).

## A complete growing-window tail component

For the critical family $1\\le nb\\le6$, $|\\nu|\\le1$, the inner
radial tail $x\\le b^2/R$ is invisible for $R\\ge3$. On
$b^2R^2\\le x\\le0.1$, a 293-box root graph yields a relative-width
exponential envelope and separately bounds geometric mass and the
isolated midpoint trace. Combining this with the fixed-far tail gives

$$
\\frac{{\\mathcal E_{{\\rm outside}}}}{{\\kappa^2C(s,\\nu)}}
\\le {directed(decode(tail['combined_with_fixed_far_relative_amplitude_upper_exact']),6)}
\\kappa^{{1/6}},\\qquad
0<\\kappa\\le {directed(decode(tail['kappa_threshold_lower_exact']),10,lower=True)}.
$$

Here $R(b)=\\log(1/b)/c$, $c\\ge1.1338110441053$.
The high-width complement is empty by the global necessary tube,
and every uncharged event is proved inside the common analytic
window. The same geometric tail also controls bounded circular-cap
and azimuth-average weights. This normalization is by the geometric
model coefficient, not by an asserted finite-source leading term.

The threshold is exceptionally small. The relative tail upper at its
threshold is at most
{directed(decode(tail['relative_radial_tail_upper_at_threshold_exact']))}.
Using the decreasing polynomial-exponential envelope improves the
power amplitude by more than eleven orders compared with a global
polynomial majorant. This closes a genuine growing-window tail input;
it **does not close the full-shell leading-coefficient remainder**.
Finite-spin critical recentering, aligned mixed model differences and
the final coefficient expansion error remain open. The full-shell
relative $\\kappa^{{1/6}}$ target therefore stays conditional.

## Verification and paper scope

All new root, BV, Peano, partition and selected-cover obligations are
checked. Expensive sharp C3 integrals have 36 deterministic spot
replays; they are not all re-integrated by the audit. There are 18
independent MP80 cases: six mixed roots, four finite-time/inverse
slopes, four intermediate tails and four new finite-shell densities.
The earlier 103 physical-main proofs are immutable inputs.

See [audit](results/audit.json), [validation](results/validation.json),
[finite methods](methods.md), [quantitative proof](quantitative_progress.md),
[paper scope and dependencies](paper_scope.md),
[Chinese reproduction instructions](README.md) and
[input inventory](results/input_inventory.json). Peano metadata are
packed losslessly. Early failed logs are diagnostic history and are
not passing inputs. Independent mathematical review and a literature
novelty review are still required before manuscript claims are finalized.

![Research progress](results/research_progress.png)
'''
    (HERE/'results_summary.md').write_text(text)
    paths=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json']
    hashes={str(p.relative_to(HERE)):digest(p) for p in sorted(paths)}
    dump(OUT/'artifact_manifest.json',dict(stage=21,files=len(hashes),sha256=hashes,scope='Stage21 only; excludes this manifest and bytecode. Diagnostic logs are not passing proof inputs.'))
    print('finalized stage21',len(hashes),'artifacts',flush=True)
