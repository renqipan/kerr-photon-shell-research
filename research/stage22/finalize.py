"""Outward result report, reproducibility information and artifact inventory."""
from stage22_common import *
import platform,flint,numpy,scipy,mpmath,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
helpers=module('stage22_decimal_helpers',S18/'finalize.py');directed=helpers.directed


if __name__=='__main__':
    audit=load(OUT/'audit.json');assert audit['all_passed']
    for name,h in audit['constants']['certificate_sha256'].items():assert digest(ROOT/name)==h
    v=load(OUT/'validation.json');f=v['functionals'];c=v['cap_budget'];full=v['whole_shell_functional'];bv=load(OUT/'main_bv.json')
    assert not v['scope']['uniform_full_shell_relative_power'] and v['known_full_shell_cases']==[3,5,10,17,24]
    for p in sorted((OUT/'peano').glob('*.json')):
        raw=p.read_bytes();packed=gzip.compress(raw,compresslevel=9,mtime=0);assert gzip.decompress(packed)==raw
        p.with_suffix('.json.gz').write_bytes(packed);p.unlink()
    dump(OUT/'runtime.json',dict(python=platform.python_version(),python_flint=flint.__version__,numpy=numpy.__version__,scipy=scipy.__version__,
        mpmath=mpmath.__version__,matplotlib=matplotlib.__version__,arb_precision_bits=flint.ctx.prec,total_Taylor_degree=3,python_executable=sys.executable))
    old=load(S21/'results/validation.json');fig,ax=plt.subplots(1,3,figsize=(12.8,3.8),layout='constrained');colors=['#6e94b0','#21695c']
    vals=[100*number(old['whole_shell_functional']['relative_over_geometry_lower']),100*number(full['relative_over_geometry_lower'])]
    ax[0].bar(['21','22'],vals,color=colors);ax[0].set(title='Full-shell benchmark original functional',ylabel='Upper / geometry lower (%)',xlabel='Research stage',ylim=(0,2))
    labels=[directed(100*arb(old['whole_shell_functional']['relative_over_geometry_lower']),6),directed(100*arb(full['relative_over_geometry_lower']),6)]
    for i,x in enumerate(vals):ax[0].text(i,x+.035,f'{float(labels[i]):.6f}%',ha='center')
    vals=[number(old['cap_budget']['main_BV_upper'])/1e-10,number(c['main_BV_upper'])/1e-10]
    ax[1].bar(['21','22'],vals,color=colors);ax[1].set(title='Main circular-cap BV',ylabel='Certified upper (1e-10 sr)',xlabel='Research stage',ylim=(0,1.15))
    for i,x in enumerate(vals):ax[1].text(i,x+.02,f'{x:.6f}',ha='center')
    ax[2].bar(['21','22'],[3,5],color=colors);ax[2].set(title='Finite original-functional shells',ylabel='Complete cases',xlabel='Research stage',ylim=(0,6),yticks=range(7))
    fig.savefig(OUT/'research_progress.png',dpi=180);plt.close(fig)
    shellrows='\n'.join(f"| {r['case']} | {r['n']} | {'50 degrees' if r['case']==5 else 'critical'} | {directed(r['whole_shell_original_functional_upper'])} | {directed(r['complement_original_functional_upper'])} |" for r in v['finite_shells'])
    invrows=[]
    for r in load(OUT/'inverse_constants.json')['records']:
        q=r['inverse'];invrows.append(f"| {q['R']} | {q['D']} | {directed(decode(q['kappa_threshold_lower_exact']),lower=True)} | {directed(decode(q['negative_event_v_lower_times_b_exact']),lower=True)} |")
    eventrows=[]
    for r in load(OUT/'event_comparison.json')['records']:
        eventrows.append(f"| {r['R']} | {directed(decode(r['common_kappa_threshold_exact']),lower=True)} | {directed(decode(r['density_relative_error_b_coefficient_exact']))} | {directed(decode(r['density_relative_error_b_squared_coefficient_exact']))} |")
    prefix=f['complete_phase_convex_prefix_by_sign'];common=min(prefix.values())
    text=f'''# Stage 22 results

Completed on 2026-11-17, based on commit `0a3d07b`.
Stages 1–21 are immutable. Printed inequalities are rounded outward.

## Finite benchmark

The critical benchmark remains $\\kappa=10^{{-3}}$, $n=20$, $i=i_*$,
$R_o=30$, $R_s=10$, $w\\le0.01$, with main $0\\le Z\\le24$.

| Quantity | Certified result |
|---|---:|
| Original main midpoint-functional upper | {directed(f['original_midpoint_deviation_upper'])} sr |
| Full-shell same-label original functional | {directed(full['whole_shell_original_functional_upper'])} sr |
| Full-shell upper / positive geometry lower | {directed(100*arb(full['relative_over_geometry_lower']),6)}% |
| Full-shell reduction from stage21 | approximately {100*number(full['reduction_from_stage21_fraction']):.6f}% |
| Complete-phase convex prefix, both signs | $Z\\le{common}$ |
| Negative / positive sign prefix | {prefix['-1']} / {prefix['1']} |
| Original main cap BV upper | {directed(c['main_BV_upper'])} sr |
| Main BV reduction from stage21 | approximately {100*number(c['main_BV_reduction_from_stage21_fraction']):.6f}% |
| Main azimuth-average interval | [{directed(c['main_average_lower'],lower=True)}, {directed(c['main_average_upper'])}] sr |
| Retained complement cap discrepancy | {directed(c['complete_complement_cap_discrepancy_upper'])} sr |
| Retained residual geometric fee | {directed(c['remaining_geometry_upper'])} sr |
| Whole-shell hybrid cap discrepancy | {directed(c['whole_shell_cap_discrepancy_upper'])} sr |
| Actual finite-source fraction | [{directed(c['source_fraction_lower'],lower=True)}, {directed(c['source_fraction_upper'])}] |

The residual fee is already included in the inherited complementary
budget; it is not added twice. The true finite-source interval remains
broad. The geometric-functional percentage is not a finite-source
relative-accuracy certificate. The older exact-midpoint-predictor
certificate remains a distinct posterior quantity.

There are {audit['curvature']['complete_new_C3_boxes']:,} new complete C3
boxes, {audit['Peano']['exact_rational_Peano_slabs']:,} exact rational
Peano slabs and {audit['Peano']['complete_sign_groups']} complete sign
groups. All 512 parent covers are complete and disjoint. All new C3
boxes are individually convex; old gaps still limit the global prefix.
The BV refinement requests 512 splits, accepts {bv['successful_splits']},
retains one failed parent and finishes with {bv['cells']:,} leaves.
Every one of the 1022 retained new children is freshly replayed.

## More complete finite shells

| Case | $n$ | Observer | Full-shell upper (sr) | Complement area-plus-midpoint charge (sr) |
|---:|---:|---|---:|---:|
{shellrows}

All four rows have $\\kappa=10^{{-3}}$. Cases 3 and 10 improve their
stage21 complement charges by approximately 4.868117% and 7.211981%.
Cases 5 and 24 are new. The ordinary case 5 is intentionally conservative;
its bound is much larger than its declared-main bound and is not
presented as useful percent-level accuracy.

Each case preserves its inherited original reference label. For case 5
this is $u=\\log(x/b^2)$; inner and outer fold charts charge only positive
area and isolated midpoint mass. The critical cases retain the common
fold reference. No absolute functional is silently transported through
a phase-dependent label change. All necessary-width periods, slope
partitions and accepted root contractions are freshly replayed.

Known complete original-functional shells are now 3, 5, 10, 17 and 24.
The other 98 shell complements remain open. All 103 physical mains and
declaration inclusions remain complete inherited inputs, with no new
uncovered declaration-rounding fee. See the
[case-by-case inventory](results/shell_completion.json).

## Finite-parameter progress

The actual-event necessary width coefficient is bootstrapped inside
the window from 989157765 to 1395. The original coarse entry guard is
retained. Complete inverse tables give $-E_v\\ge m/b$:

| $R$ | Necessary $D$ | Common $\\kappa$ threshold (lower) | $m$ (lower) |
|---:|---:|---:|---:|
{chr(10).join(invrows)}

The 144-cube mixed coefficient certificate now bounds finite differences
from the leading cubic model at matched $X,\\delta$. Positive kernel
interpolation gives mixed finite-time differences; an explicit sextic
gap and both moving endpoint tails are included. Critical value
recentering includes width and inclination remainders.

For existing physical event roots, the remaining screen/period factors
and bounded phase/integer offsets are included in recentered root,
clock-slope and density comparisons. With $b=\\kappa^{{1/3}}$, the local
density error is at most $K_1b+K_2b^2$:

| $R$ | Common $\\kappa$ threshold (lower) | $K_1$ (upper) | $K_2$ (upper) |
|---:|---:|---:|---:|
{chr(10).join(eventrows)}

These large amplitudes do not imply practical-spin precision. The table
is for three fixed windows; it is not a growing-window polynomial
majorant. The clock denominator is distinguished from the source-azimuth
phase denominator. Four independent MP80 diagnostics check matched-X
mixed differences, and four more check recentered roots, full clocks and
screen densities inside the stated comparison domain. Nine independent
finite midpoint-density diagnostics cover the four finite shells.

The complete growing-window tail and positive leading lower bound from
stage21 remain available. What is still missing is a complete
phase/support/root-count correspondence, recentered mixed C3 composition,
a combined growing-window constant majorant and the integrated leading
coefficient expansion with matched model tails. Consequently **no full
uniform relative exponent, amplitude and threshold are certified here**.
The complete-shell $\\kappa^{{1/6}}$ goal remains conditional.

## Audit and manuscript preparation

The audit checks every new C3 box and width partition, every Peano slab,
all selected covers, every new BV leaf and all new finite-shell roots.
There are {audit['curvature']['costly_sharp_jet_spot_replays']} deterministic
re-integrations of expensive C3 jets, rather than re-integration of all
65,536 boxes. All theory constants are recalculated. The immutable inputs
include {sum(audit['inputs']['immutable_manifest_files'].values()):,} older
manifest entries and {audit['inputs']['direct_git_blob_files']:,} direct
Git-blob dependencies. Peano metadata are packed losslessly.

Five arXiv metadata/abstract records are archived for targeted literature
positioning. This is not a full-text novelty review. The proof review is
internal, supported by independent scalar implementations; external
mathematical review remains required. The finite-methods manuscript and
the effective uniform theory retain separate completion criteria.

See [quantitative derivation](quantitative_progress.md),
[finite methods](methods.md), [proof chain and literature](paper_scope.md),
[audit](results/audit.json), [Chinese reproduction guide](README.md) and
[runtime](results/runtime.json).

![Research progress](results/research_progress.png)
'''
    (HERE/'results_summary.md').write_text(text)
    paths=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json']
    hashes={str(p.relative_to(HERE)):digest(p) for p in sorted(paths)}
    dump(OUT/'artifact_manifest.json',dict(stage=22,files=len(hashes),sha256=hashes,scope='Stage22 only; excludes this manifest and bytecode. External diagnostic logs are not proof inputs.'))
    print('finalized stage22',len(hashes),'artifacts',flush=True)
