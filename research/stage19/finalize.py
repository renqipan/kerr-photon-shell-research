"""Lossless packing, outward summaries, runtime and stage19 artifact hashes."""
from stage19_common import *
import platform,flint,numpy,scipy,mpmath,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
previous=module('finalize18_helpers',S18/'finalize.py');directed=previous.directed


if __name__=='__main__':
    audit=load(OUT/'audit.json');assert audit['all_passed'];grid=load(OUT/'grid_recovery_summary.json');v=load(OUT/'validation.json')
    main=v['functionals'];cap=v['cap_budget'];full=v['whole_shell_functional'];crit=load(OUT/'critical_constants.json');lead=load(OUT/'leading_lower.json')
    for p in sorted((OUT/'peano').glob('*.json')):
        raw=p.read_bytes();packed=gzip.compress(raw,compresslevel=9,mtime=0);assert gzip.decompress(packed)==raw;p.with_suffix('.json.gz').write_bytes(packed);p.unlink()
    dump(OUT/'runtime.json',dict(python=platform.python_version(),python_flint=flint.__version__,numpy=numpy.__version__,scipy=scipy.__version__,mpmath=mpmath.__version__,matplotlib=matplotlib.__version__,arb_precision_bits=flint.ctx.prec,python_executable=sys.executable))
    v['grid_recovery']=grid;v['leading_critical_coefficient_lower_exact']=lead['critical_leading_coefficient_lower_exact'];v['angular_screen_constants']=load(OUT/'angular_screen_constants.json');v['audit_all_passed']=True;dump(OUT/'validation.json',v)
    fig,axs=plt.subplots(1,3,figsize=(12.6,3.8),layout='constrained')
    old=load(S18/'results/validation.json');ratios=[100*number(old['functionals']['relative_over_geometry_lower']),100*number(main['relative_over_geometry_lower'])]
    axs[0].bar(['18','19'],ratios,color=['#7096b3','#17665e']);axs[0].set(xlabel='Research stage',ylabel='Main original functional / geometry lower (%)',title='Complete critical main',ylim=(0,3))
    for j,r in enumerate(ratios):axs[0].text(j,r+.04,f'{r:.4f}%',ha='center')
    fees=[number(old['cap_budget']['complete_complement_cap_discrepancy_upper'])/1e-17,number(cap['complete_complement_cap_discrepancy_upper'])/1e-17]
    axs[1].bar(['18','19'],fees,color=['#7096b3','#17665e']);axs[1].set(xlabel='Research stage',ylabel='Complement cap error upper (1e-17 sr)',title='Whole complement, stationary-safe')
    for j,r in enumerate(fees):axs[1].text(j,r+.08,f'{r:.4f}',ha='center')
    axs[2].bar(['Recovered','Remaining'],[grid['recovered_parent_gaps'],grid['remaining_parent_gaps']],color=['#17665e','#c38d4b'])
    axs[2].set(ylabel='Archived parent-gap count',title='Canonical gap recovery\nPhysical exclusions checked separately')
    for j,r in enumerate([grid['recovered_parent_gaps'],grid['remaining_parent_gaps']]):axs[2].text(j,r+350,f'{r:,}',ha='center')
    fig.savefig(OUT/'research_progress.png',dpi=180);plt.close(fig)
    text=f'''# Stage 19 results

Exact finite benchmark: $\\kappa=10^{{-3}}$, $n=20$, $i=i_*$,
$R_o=30$, $R_s=10$, $w\\le0.01$. Earlier artifacts are immutable.
Readable upper/lower inequalities use outward decimal rounding.

| Quantity | Certified result |
|---|---:|
| Original main midpoint-functional upper | {directed(main['original_midpoint_deviation_upper'])} sr |
| Same upper / positive geometry lower | {directed(100*arb(main['relative_over_geometry_lower']),6)}% |
| Reduction from stage 18 | approximately {100*number(main['reduction_from_stage18_fraction']):.6f}% |
| Both-sign complete-phase convex prefix | $Z\\le2.27490234375$ |
| Positive-sign convex prefix | $Z\\le2.42431640625$ |
| Full-shell original midpoint-functional upper | {directed(full['whole_shell_original_functional_upper'])} sr |
| Same full-shell upper / geometry lower | {directed(100*arb(full['relative_over_geometry_lower']),6)}% |
| Retained complementary geometric fee | {directed(cap['remaining_geometry_upper'])} sr |
| Complete complementary cap discrepancy upper | {directed(cap['complete_complement_cap_discrepancy_upper'])} sr |
| Complementary discrepancy reduction from stage 18 | approximately {100*number(cap['reduction_from_stage18_fraction']):.6f}% |
| Complete complementary azimuth-average interval | [{directed(cap['complete_complement_average_lower'],lower=True)}, {directed(cap['complete_complement_average_upper'])}] sr |
| Average interval width improvement | approximately {cap['complement_average_interval_width_improvement_factor']:.6f} times |
| Complete physical-shell hybrid cap discrepancy upper | {directed(cap['whole_shell_cap_discrepancy_upper'])} sr |
| Recovered original archived gap parents | {grid['recovered_parent_gaps']:,} of 42,166 |
| Remaining archived gap parents | {grid['remaining_parent_gaps']:,} |
| Complete canonical C3 cases | {grid['complete_canonical_cases']} of 103 |
| Fresh complete declared physical-main proofs | cases 5 and 38 |

## Main and full-shell functionals

The main refinement contains 38,400 fresh sharp C3 boxes and 600
complete sign groups. All 512 selected parents retain disjoint
complete covers; 70,704 exact rational Peano slabs are replayed.
This original absolute-functional bound differs from the inherited
approximately 1.66349% exact-midpoint-predictor error certificate.

The original functional is now covered on the entire physical shell
of this benchmark. The outer monotone sheet uses the same common
fold label and pays its phase and midpoint transport errors. A new
192-tile outer fold chart reaches the visible edge $Z=0$ without a
singular numerical quotient. Its original-functional upper is
{directed(full['outer_visible_edge_chart_upper'])} sr, and its
isolated midpoint-mass upper is
{directed(full['outer_edge_midpoint_mass_upper'])} sr.

The remaining turning strip is charged by its ordinary geometric
mass **plus its midpoint mass**, using coarea and zero extension
of each sheet density outside its phase-dependent support. The
turning charge is {directed(full['turning_original_functional_upper'])}
sr. This is the natural full-shell extension that sums all physical
event roots on each fold sheet; it agrees with the original regular
chart density. It is not the divergent inverse-source-phase BV
functional. See [the definition and proof](methods.md).

## Completeness correction and complementary budget

The old annulus argument used a fixed-$x$ radial-time monotonicity
theorem as if it also implied monotonicity of $N=\\Lambda/T$.
The [inherited diagnostic](results/inherited_period_diagnostic.json)
records the missing period comparison and is explicitly not a
passing input. This stage repairs the implication using full-band
period bounds, wider necessary-event slabs, and fresh negative
event slopes: 24,576 ordinary boxes plus 49,152 outer-fold boxes.
No monotonicity of $N$ is assumed in the new completeness proof.

The bridge has 128 refined radial tiles and 128 phases per sign.
The first complementary ledger cells are clipped to actual uncovered
physical support after a signed interval-Newton contraction of the
main interface. Every remaining positive piece retains a geometric
fee. The original stage-18 fee was approximately
$4.32757\\times10^{{-17}}$ sr. The large complementary improvement
has only a small effect on the whole source budget, whose inherited
main BV term still dominates.

## Grid recovery and physical scope

Subdivision in log width succeeds where radial-label subdivision
alone failed. Every unresolved leaf remains recorded; no geometric
fallback is silently converted to a midpoint or C3 certificate.
There are {grid['new_C3_child_strips']:,} new C3 child strips.
The [grid replay](results/grid_recovery_summary.json) checks every
recovered root rectangle and algebraic C3 field, and all exact
parent partitions. Complete **canonical** coverage does not imply
physical outside-strip exclusion.

Cases 5 and 38 have fresh complete declared physical-main C3
certificates: all 2,048 rectangles per case and every outside-strip
exclusion are replayed, with a two-dimensional coverage check.
The fine critical-benchmark main remains complete from earlier
stages. All-103 complete physical-main certification is still open.

## Explicit asymptotic ingredients

At fixed critical fold label, the log-label drift through order
three obeys $|\\partial_v^j\\log x|\\le U_jw/h$ with outward bounds
$(U_1,U_2,U_3)\\le(0.4351411900,0.4355119484,0.4362547261)$ on the
stated compact blow-up cube. A sufficient growing-window condition
is $b^2\\max(R^2,D,1)\\le2^{{-10}}$. The isolated drift estimate has
a concrete threshold; it is not a full relative-area threshold.

For the critical leading model family $1\\le s\\le6$, $|\\nu|\\le1$,
the coefficient minimum is explicitly at least
{directed(decode(lead['critical_leading_coefficient_lower_exact']),lower=True)}.
It is conservative. Relative zeroth period/screen errors have explicit
constants 2.374149034 and 8.838928168; their first critical log-width
derivatives have constants 2.376166788 and 8.846440242 times $w/h$.
[The quantitative note](quantitative_progress.md) derives these
results and states their parameter domains.
Mixed radial derivatives, higher angular/screen derivatives, event-inverse
constants and uniform growing-window tails remain to be quantified.
The conditional $\\kappa^{{1/6}}$ target remains conditional; no
effective full-shell exponent, practical amplitude or threshold
is claimed.

## Verification

All new ordinary and outer-fold root boxes, necessary-width slope
boxes, phase-curvature envelopes, exact Peano integrals, label
transports and selected-cover assemblies are replayed. Costly
sharp C3 jets receive 39 deterministic spot replays. Fresh MP80
checks include six implicit critical derivatives and four outer
radial/screen computations, plus 22 inherited independent MP80
majorant-reference checks. Stage-16, 17 and 18 input manifests
retain 665, 1,516 and 1,733 unchanged hashes respectively.

See [audit](results/audit.json), [validation](results/validation.json),
[methods](methods.md), [input inventory](results/input_inventory.json)
and [Chinese reproduction instructions](README.md). Runtime:
Python {platform.python_version()}, python-flint {flint.__version__},
160-bit Arb. Peano metadata are packed losslessly.

![Research progress](results/research_progress.png)
'''
    (HERE/'results_summary.md').write_text(text)
    paths=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json']
    hashes={str(p.relative_to(HERE)):digest(p) for p in sorted(paths)}
    dump(OUT/'artifact_manifest.json',dict(stage=19,files=len(hashes),sha256=hashes,scope='Stage19 only; excludes this manifest and Python bytecode.'))
    print('finalized stage19',len(hashes),'artifacts',flush=True)
