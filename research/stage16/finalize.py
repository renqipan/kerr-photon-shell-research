"""English result summary, scientific plot, runtime and own artifact manifest."""
from stage16_common import *
import platform,flint,numpy,scipy,mpmath,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import csv


if __name__=='__main__':
    v=load(OUT/'validation.json');f=v['functionals'];c=v['complement'];g=v['grid'];lat=c['stationary_safe_cap_budget'];audit=load(OUT/'audit.json')
    assert audit['all_passed'] and load(OUT/'ordinary_validation.json')['all_passed'] and load(OUT/'phase_limit_validation.json')['all_passed']
    runtime=dict(python=platform.python_version(),python_executable=sys.executable,python_flint=flint.__version__,
        numpy=numpy.__version__,scipy=scipy.__version__,mpmath=mpmath.__version__,matplotlib=matplotlib.__version__,
        arb_precision_bits=flint.ctx.prec,platform=platform.platform(),
        library_paths={name:mod.__file__ for name,mod in [('flint',flint),('numpy',numpy),('scipy',scipy),('mpmath',mpmath),('matplotlib',matplotlib)]},
        note='Isolated stage16 python-flint 0.9.0; pre-existing Python3.12 scientific dependencies were reused by the isolated environment. Historical result archives were not modified.')
    dump(OUT/'runtime.json',runtime)
    old=list(csv.DictReader((S15/'results/complete_grid.csv').open()));new=list(csv.DictReader((OUT/'complete_grid.csv').open()))
    gl=arb(load(S13/'results/midpoint_density.json')['full_geometry_lower']).lower()
    rel=[]
    for stage in [14,15,16]:
        p=ROOT/f'research/stage{stage}/results/functional_summary.json' if stage!=14 else ROOT/'research/stage14/results/validation.json'
        r=load(p);rel.append(100*number(arb(r['original_midpoint_deviation_upper'])/gl))
    fig,axs=plt.subplots(1,2,figsize=(11,3.8),layout='constrained')
    axs[0].bar(['14','15','16'],rel,color=['#94a3b8','#4f83ad','#17665e'])
    axs[0].set(xlabel='Research stage',ylabel='Original midpoint bound / geometry lower (%)',title='Critical benchmark, complete main domain')
    for j,x in enumerate(rel):axs[0].text(j,x+.06,f'{x:.3f}%',ha='center',fontsize=9)
    axs[0].set_ylim(0,max(rel)*1.16)
    axs[1].plot(range(103),[100*number(r['enclosure_radius_over_center_upper']) for r in old],'.',label='Stage 15',color='#94a3b8',ms=5)
    axs[1].plot(range(103),[100*number(r['enclosure_radius_over_center_upper']) for r in new],'.',label='Stage 16',color='#17665e',ms=3)
    axs[1].axhline(50,color='#9b3c3c',lw=.8,ls='--');axs[1].legend(frameon=False)
    axs[1].set(xlabel='Archived parameter case',ylabel='Full enclosure halfwidth / center (%)',title='103 geometric covers; 53 remain above 50%',ylim=(0,103))
    fig.savefig(OUT/'refinement_progress.png',dpi=180);plt.close(fig)
    percent=lambda x:100*number(x)
    summary=f'''# Stage 16 results

The critical benchmark is $\\kappa=10^{{-3}}$, $n=20$, $i=i_*$,
$R_o=30$, $R_s=10$, $w\\le0.01$, main domain $0\\le Z\\le24$.
The 103-case geometry grid and the five-case curvature patches have
separate scopes. The numbers below are rounded descriptions; the Arb
balls and exact binary witnesses are the certificates.

| Quantity | Stage 16 |
|---|---:|
| Exact midpoint predictor $M_D$ | [1.5830350047E-8, 1.6038302011E-8] sr |
| Exact predictor error / full geometry lower | {percent(f['midpoint']['exact_predictor_relative_error_upper']):.6f}% |
| Original main midpoint functional upper | {number(f['original_midpoint_deviation_upper']):.12e} sr |
| Same functional / full geometry lower | {percent(f['original_midpoint_deviation_over_geometry_lower_upper']):.6f}% |
| Reduction of original bound from stage 15 | {percent(f['reduction_from_stage15_fraction']):.6f}% |
| Complete-phase convexity, both signs | $0\\le Z\\le0.75$ |
| Stationary-safe cap-minus-average upper, $1.9\\le x\\le2.1$ | {number(lat['chosen_cap_discrepancy_upper']):.12e} sr |
| Improvement over stage-15 annulus geometry bound | {lat['improvement_factor']:.6f} times |
| Original midpoint functional, expanded $1.7\\le x\\le2.3$ | {number(c['annulus_midpoint_upper']):.12e} sr |

The new midpoint interval has 7,168 leaves. The earlier reported scalar
and its approximately 1.00908% error bound are retained because the new
interval center has a slightly worse bound. This scalar is distinct from
the exact midpoint predictor and the original absolute-deviation functional.

The main computation replays 24,576 Bernstein boxes and adds 6,144 C3
boxes on complete event strips. The expanded complementary annulus has
2,176 finite C3 boxes. Another 8,192 event-slope boxes on the complete
necessary $19\\le N\\le21$ slab exclude additional event branches.
The cap-support enclosure replays all 32,768 cells, retaining every
active or inconclusive charge. Its azimuth-average interval is
approximately [{number(lat['average_lower']):.9e}, {number(lat['average_upper']):.9e}] sr.
Neither this interval nor the stationary-safe discrepancy bound is a
calculation of the actual phase-resolved cap area.

Relative to stage 15, {g['main_bounds_improved']} main and
{g['complement_bounds_improved']} complement upper bounds improve on
the complete 103-case geometric grid. Maximum improvement factors are
{g['max_main_improvement_factor']:.6f} and
{g['max_complement_improvement_factor']:.6f}. Three low-order
complements contain 112,000 leaves each. The full geometric enclosure
halfwidth/center ranges from {100*g['relative_enclosure_radius_min']:.6f}%
to {100*g['relative_enclosure_radius_max']:.6f}%;
{g['cases_above_fifty_percent']} cases remain above 50%.

Fourteen selected full-phase label patches in cases 0, 1, 4, 6, 89
add 896 finite C3 boxes. This does not certify complete-main curvature
for these five cases or all 103 cases. The three low-order complements
improve over stage 15 by factors 1.046321, 1.063083, and 1.189300.

## Analytic advance and its boundary

[Growing-window proof draft](growing_windows.md) gives an explicit
$C^3$ radial perturbation bound, an exponential lower bound for model
widths on expanding windows, tame exponential growth bounds for exact
constants, and a logarithmic-window globalization argument. Relative
to the inherited stage-9 domination theorem, it proves existence of a
positive relative power remainder for geometric single-order area and
the azimuth-averaged cap. A further tame positive near-shell
source-phase estimate and a hybrid geometric complementary charge
give a proof draft for the actual fixed-azimuth cap as well.
It gives no useful numerical exponent,
amplitude, or benchmark-spin accuracy certificate.

The original inverse-phase BV expression remains divergent on the
certified stationary annulus. The new cap-support functional avoids
that denominator. The original midpoint functional is still not
enclosed on the entire far complement. This does not obstruct the hybrid
physical-area proof draft, which uses its own valid geometric tail.
The existence-of-a-power theorem is analytic and depends on the
explicitly cited inherited lemmas; a useful finite-spin full-shell
cap certificate and independently checked effective constants remain open.

## Verification and reproducibility

All {load(OUT/'grid/tube_audit.json')['replayed_necessary_width_exclusions']:,}
new necessary-width exclusions and
{load(OUT/'grid/tube_audit.json')['adaptive_binary_splits']:,} adaptive
binary splits pass replay. All 336,000 low-order leaves have complete
binary-tree audits. Every Bernstein and cap-support box is replayed;
selected expensive derivative integrals are recomputed. Independent
MP80 checks cover 16 critical rays and six ordinary-label rays,
including the annulus endpoints and $\\kappa=10^{{-7}},n=862$.
Six additional MP80 finite-phase/model comparisons check the near-shell
phase convention, positive speed, and model derivative lower-bound formula.
These scalar checks are diagnostics, not coverage proofs.

Historical tracked files are unchanged. Of 1,217 historical manifest
entries, one is an explicitly verified LF/CRLF hash discrepancy in the
stage-12 CSV; no historical data was rewritten. Stage 15 has no tracked
artifact manifest, so its 1,084 tracked files are inventoried directly.
Runtime: Python {runtime['python']}, python-flint {runtime['python_flint']},
{runtime['arb_precision_bits']}-bit Arb. See [audit](results/audit.json),
[runtime](results/runtime.json), and [input inventory](results/input_inventory.json).

![Certified finite-parameter refinements](results/refinement_progress.png)

The plot visualizes saved certificates; it supplies no additional proof.
'''
    (HERE/'results_summary.md').write_text(summary)
    paths=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json']
    manifest={str(p.relative_to(HERE)):digest(p) for p in sorted(paths)}
    dump(OUT/'artifact_manifest.json',dict(stage=16,sha256=manifest,files=len(manifest),
        hash_scope='This stage only, excludes the manifest itself and Python bytecode. Historical provenance is in input_inventory.json.'))
    print('finalized stage16',len(manifest),'artifacts',flush=True)
