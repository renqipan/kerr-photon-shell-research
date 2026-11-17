"""Outward report, manuscript, figure and reproducible artifact inventory."""
from stage23_common import *
import platform,flint,numpy,scipy,mpmath,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
helper=module('stage23_decimal_helpers',S18/'finalize.py');directed=helper.directed


if __name__=='__main__':
    a=load(OUT/'audit.json');assert a['all_passed']
    for path,h in a['constants']['certificate_sha256'].items():assert digest(ROOT/path)==h
    v=load(OUT/'validation.json');assert not v['scope']['research_scope_frozen']
    from assess_scope import calculate
    assessment=calculate();dump(OUT/'scope_assessment.json',assessment)
    from manuscript import generate
    generate()
    for p in sorted((OUT/'peano').glob('*.json')):
        raw=p.read_bytes();packed=gzip.compress(raw,compresslevel=9,mtime=0);assert gzip.decompress(packed)==raw
        p.with_suffix('.json.gz').write_bytes(packed);p.unlink()
    dump(OUT/'runtime.json',dict(python=platform.python_version(),python_flint=flint.__version__,numpy=numpy.__version__,scipy=scipy.__version__,
        mpmath=mpmath.__version__,matplotlib=matplotlib.__version__,arb_precision_bits=flint.ctx.prec,total_Taylor_degree=3,closure_diagnostics_decimal_digits=200,python_executable=sys.executable))
    c=v['cap_budget'];f=v['whole_shell_functional'];p=v['geometric_uniform_theorem'];prior=load(S22/'results/validation.json')
    fig,ax=plt.subplots(1,3,figsize=(13,3.9),layout='constrained');colors=['#769bb5','#21685c']
    percent=[100*arb(prior['whole_shell_functional']['relative_over_geometry_lower']),100*arb(f['relative_over_geometry_lower'])]
    heights=[number(x) for x in percent];ax[0].bar(['22','23'],heights,color=colors)
    ax[0].set(title='Critical full-shell original functional',ylabel='Upper / geometry lower (%)',ylim=(0,1.9),xlabel='Research stage')
    for i,x in enumerate(heights):ax[0].text(i,x+.035,f'{float(directed(percent[i],6)):.6f}%',ha='center')
    shells=[load(S22/'results/complement_005.json'),load(OUT/'complement_005.json')];heights=[number(x['whole_shell_original_functional_upper']) for x in shells]
    ax[1].bar(['22','23'],heights,color=colors);ax[1].set(yscale='log',ylim=(1e-7,6e-4),title='Ordinary case 5: full-shell upper',ylabel='Certified upper (sr, logarithmic)',xlabel='Research stage')
    for i,x in enumerate(heights):ax[1].text(i,x*1.25,directed(shells[i]['whole_shell_original_functional_upper'],3),ha='center')
    for i,cap in enumerate([prior['cap_budget'],c]):
        lo=100*number(cap['source_fraction_lower']);hi=100*number(cap['source_fraction_upper']);mid=(lo+hi)/2
        ax[2].errorbar(i,mid,yerr=[[mid-lo],[hi-mid]],fmt='o',capsize=8,color=colors[i])
    ax[2].set(xticks=[0,1],xticklabels=['22','23'],ylim=(0,6),title='Actual finite-source interval remains broad',ylabel='Source fraction (%)',xlabel='Research stage')
    fig.savefig(OUT/'research_progress.png',dpi=180);plt.close(fig)
    rows=[
        ('Original main functional upper',directed(f['original_main_upper'])+' sr'),
        ('Original full-shell functional upper',directed(f['whole_shell_original_functional_upper'])+' sr'),
        ('Full-shell upper / positive geometry lower',directed(100*arb(f['relative_over_geometry_lower']),6)+'%'),
        ('Full-shell reduction from stage22',f"approximately {100*number(f['reduction_from_stage22_fraction']):.6f}%"),
        ('Both-sign complete-phase convex prefix',str(min(v['functionals']['complete_phase_convex_prefix_by_sign'].values()))),
        ('Negative / positive convex prefix',str(v['functionals']['complete_phase_convex_prefix_by_sign']['-1'])+' / '+str(v['functionals']['complete_phase_convex_prefix_by_sign']['1'])),
        ('Main cap BV upper',directed(c['main_BV_upper'])+' sr'),
        ('Main azimuth-average interval',f"[{directed(c['main_average_lower'],lower=True)}, {directed(c['main_average_upper'])}] sr"),
        ('Inherited complement cap discrepancy',directed(c['complete_complement_cap_discrepancy_upper'])+' sr'),
        ('Inherited residual geometric fee',directed(c['remaining_geometry_upper'])+' sr'),
        ('Full-shell hybrid cap discrepancy',directed(c['whole_shell_cap_discrepancy_upper'])+' sr'),
        ('Actual finite-source fraction',f"[{directed(c['source_fraction_lower'],lower=True)}, {directed(c['source_fraction_upper'])}]")
    ]
    metrics='\n'.join(f'| {k} | {z} |' for k,z in rows)
    shellrows='\n'.join(f"| {r['case']} | {r['n']} | {'50 degrees' if r['case'] in [5,12] else 'critical'} | {directed(r['whole_shell_original_functional_upper'])} | {directed(r['complement_original_functional_upper'])} |" for r in v['finite_shells'])
    source=r"""# Stage 23 results and research-completion assessment

Completed on2026-11-17, based on commit0a92b14. Stages1–22 remain
immutable. Printed inequalities are rounded outward. The analytic proof
is internally audited; an external mathematical report has not been received.

## Finite benchmark and source budget

The benchmark remains $\kappa=10^{-3}$, $n=20$, $i=i_*$, radii10 and30,
$w\le0.01$, main $0\le Z\le24$.

| Quantity | Certified result |
|---|---:|
{{METRICS}}

The residual fee is already part of the complementary budget and is
not added twice. The true-source interval remains broad. A geometric
functional percentage is not a finite-source relative precision.

There are {{BOXES}} new C3 boxes, {{SLABS}} exact rational Peano slabs
and {{GROUPS}} complete sign groups. All512 parent covers remain complete
and disjoint. Of512 BV split requests,511 succeed and one retains its
parent; all1022 newly retained child evaluations are replayed. The final
main BV cover has29,960 leaves. Costly C3 integrals have {{SPOTS}}
deterministic spot re-integrations, rather than re-integration of every box.

## Six finite original-functional shells

| Case | $n$ | Observer | Full-shell upper (sr) | Complement area-plus-midpoint charge (sr) |
|---:|---:|---|---:|---:|
{{SHELLS}}

Case5 improves its previous full-shell upper by approximately97.991199%.
It uses a narrower certified inner fold collar while preserving the
native logarithmic radial reference. Case12, at ordinary inclination
50 degrees and $n=20$, is new. Cases3 and10 are further tightened.
Auxiliary fold charts charge positive area and isolated midpoint mass,
not an uncharged change of the absolute functional.

Together with inherited cases17 and24, six full shells are complete.
All103 physical mains and declaration inclusions remain inherited
complete; the other97 shell complements are open. The ordinary and
low-order bounds remain conservative. The finite table is not a
continuous inclination-family theorem. See the
[per-case inventory](results/shell_completion.json).

## The geometric full-shell comparison chain

The new proof establishes one near event root per sign and phase on a
common phase-independent core, using model time levels $s\pm1/4$,
finite trial residuals and a negative clock slope at every possible
root. Additional outer roots are retained in a positive residual.
Its area and midpoint trace include boundary and turning contributions.
Fatou's lemma, applied to fixed-window pointwise root convergence,
gives the tail of the same leading model coefficient without assuming
the integrated expansion.

The continuous window majorants are

$$
|\log(\delta_\kappa/\delta_0)|\le L_1Rb+L_2R^5b^2,\qquad
|\rho_\kappa/(b^6a_0)-1|\le K_1R^2b+K_2R^6b^2,
$$

with $b=\kappa^{1/3}$ and explicit constants for every $R\ge64$ in
the common domain. Recentered radial/time mixed C3 differences and
polynomial absolute inverse C3 bounds are also supplied. Relative C3
differences of the complete event-root map are not claimed and are
not a hidden prerequisite of the geometric theorem.

Let $C(s,\nu)=2P_*\int\delta_s/(-J_{0,v})\,dZ$ and $s=nb$.
For the repository physical shell with radii10 and30, $w\le0.01$,
$|\nu|\le1$, integer $n$ with $1\le nb\le6$, the internally proved result is

$$
\left|\frac{G_\kappa}{\kappa^2C}-1\right|,\quad
\left|\frac{M_\kappa}{\kappa^2C}-1\right|,\quad
\frac{\mathcal E_\kappa}{\kappa^2C}
\ \le2605571\,\kappa^{1/6},
\qquad 0<\kappa\le2.8687126243\times10^{-95}.
$$

$G$ is full-shell single-order geometric area, $M$ is its same-label
isolated midpoint mass, and $\mathcal E$ is the original zero-extended
functional. This closes the integrated **geometric** coefficient error.
It proves no source-weighted leading coefficient. The positive model
lower, same-reference tail, all domain guards, exponent absorption and
exact threshold are recorded in
[the certificate](results/polynomial_closure.json) and
[complete proof](closure_proof.md).

The threshold is extremely conservative and does not apply to the
practical benchmark. The largest local comparison guard uses less than
$6.31\times10^{-17}$ of its allowed limit there: the inherited tail
cutoff and chosen window growth dominate the present threshold.
This identifies a concrete direction for further applicability research.

## Verification, manuscript and decision about further research

All new finite-shell roots and necessary-slab slopes, BV children,
Peano partitions and selected covers pass replay. There are six
independent MP200 full-phase corner diagnostics inside the theorem
domain, four MP80 recentered C3 cases with extra fourth-total-order
leading-time checks, and ten MP80 finite midpoint-density diagnostics.
The numerical audit checks constants and partitions; it is not a
proof-assistant verification of the analytic argument or an external review.

The [finite-methods working manuscript](finite_methods_draft.md),
[full-text comparison of five papers](literature_comparison.md) and
[external review packet](external_review_packet.md) are prepared.
No manuscript has been submitted and no external report is marked complete.

**The project is not automatically frozen.** The current evidence favors
focused continuation and review: verify the new geometric proof externally,
investigate the threshold's tail bottleneck, study the finite-source
coefficient and uncertainty, and choose ordinary/low-order coverage tests
that can change a scientific claim. Manuscript preparation can proceed
alongside those questions. Completion is assessed from the science and
review evidence, not a fixed round count, global convexity or a mandatory
all103 small-error target. See the
[assessment](closure_plan.md) and [quantitative evidence](results/scope_assessment.json).

![Research progress and remaining source uncertainty](results/research_progress.png)
"""
    values=dict(METRICS=metrics,SHELLS=shellrows,BOXES=f"{a['curvature']['complete_new_C3_boxes']:,}",SLABS=f"{a['Peano']['exact_rational_Peano_slabs']:,}",GROUPS=a['Peano']['complete_sign_groups'],SPOTS=a['curvature']['costly_sharp_jet_spot_replays'])
    for k,z in values.items():source=source.replace('{{'+k+'}}',str(z))
    for first,last in [('on2026','on 2026'),('commit0a','commit 0a'),('Stages1','Stages 1'),('radii10','radii 10'),('and30','and 30'),('All512','All 512'),('Of512','Of 512'),('requests,511','requests, 511'),('all1022','all 1022'),('has29','has 29'),('Case5','Case 5'),('approximately97','approximately 97'),('Case12','Case 12'),('Cases3','Cases 3'),('and10','and 10'),('cases17','cases 17'),('and24','and 24'),('All103','All 103'),('other97','other 97'),('all103','all 103')]:source=source.replace(first,last)
    (HERE/'results_summary.md').write_text(source)
    paths=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json']
    hashes={str(p.relative_to(HERE)):digest(p) for p in sorted(paths)}
    dump(OUT/'artifact_manifest.json',dict(stage=23,files=len(hashes),sha256=hashes,scope='Stage23 only; excludes this manifest and bytecode. Temporary literature PDFs and diagnostic logs are not redistributed artifacts.'))
    print('finalized stage23',len(hashes),'artifacts',flush=True)
