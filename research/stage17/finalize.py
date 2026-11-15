"""Pack verbose witnesses, generate English results, and hash this stage."""
from stage17_common import *
import platform,flint,numpy,scipy,mpmath,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


if __name__=='__main__':
    v=load(OUT/'validation.json');a=load(OUT/'audit.json');points=load(OUT/'point_validation.json')
    assert a['all_passed'] and points['all_passed'];f=v['functionals'];c=v['complement'];middle=c['stationary_annulus'];full=c['full']
    # Preserve the exact original bytes through lossless packing.
    for p in sorted((OUT/'peano').glob('*.json')):
        raw=p.read_bytes();data=gzip.compress(raw,compresslevel=9,mtime=0);assert gzip.decompress(data)==raw
        p.with_suffix('.json.gz').write_bytes(data);p.unlink()
    dump(OUT/'runtime.json',dict(python=platform.python_version(),python_flint=flint.__version__,numpy=numpy.__version__,
        scipy=scipy.__version__,mpmath=mpmath.__version__,matplotlib=matplotlib.__version__,arb_precision_bits=flint.ctx.prec,
        python_executable=sys.executable,provenance='Same isolated arithmetic environment as stage16; all historical outputs read-only.'))
    plot=plt.figure(figsize=(11,3.8),layout='constrained');axs=plot.subplots(1,2)
    values=[]
    for stage in [15,16]:values.append(100*number(load(ROOT/f'research/stage{stage}/results/functional_summary.json')['original_midpoint_deviation_over_geometry_lower_upper']))
    values.append(100*number(f['relative_over_geometry_lower']))
    axs[0].bar(['15','16','17'],values,color=['#94a3b8','#4f83ad','#17665e'])
    axs[0].set(xlabel='Research stage',ylabel='Original main functional / geometry lower (%)',title='Critical benchmark: entire main domain',ylim=(0,max(values)*1.17))
    for i,x in enumerate(values):axs[0].text(i,x+.035,f'{x:.3f}%',ha='center',fontsize=9)
    prior=load(S16/'results/latitude_x8_w256.json');oldlo,oldhi=number(prior['average_lower']),number(prior['average_upper'])
    newlo,newhi=number(middle['average_lower']),number(middle['average_upper'])
    for i,(lo,hi) in enumerate([(oldlo,oldhi),(newlo,newhi)]):
        axs[1].plot([i,i],[lo/1e-27,hi/1e-27],lw=9,color=['#4f83ad','#17665e'][i],solid_capstyle='butt')
        axs[1].scatter([i],[(lo+hi)/2/1e-27],color='white',s=18,zorder=3)
    axs[1].set(xticks=[0,1],xticklabels=['Stage 16','Stage 17'],ylabel='Azimuth-average interval (1e-27 sr)',
        title='Stationary annulus: 1.9 <= x <= 2.1',xlim=(-.7,1.7),ylim=(0,oldhi/1e-27*1.1))
    plot.savefig(OUT/'refinement_progress.png',dpi=180);plt.close(plot)
    text=f'''# Stage 17 results

The exact critical benchmark remains $\\kappa=10^{{-3}}$, $n=20$,
$i=i_*$, $R_o=30$, $R_s=10$, $w\\le0.01$. The main fold-label
domain is $0\\le Z\\le24$. Numerical descriptions below are rounded;
the Arb balls and binary witnesses are the actual certificates.

| Quantity | Stage 17 |
|---|---:|
| Original main midpoint functional upper | {number(f['original_midpoint_deviation_upper']):.12e} sr |
| Same upper / positive full geometry lower | {100*number(f['relative_over_geometry_lower']):.6f}% |
| Reduction from stage 16 | {100*number(f['reduction_from_stage16_fraction']):.6f}% |
| Both-sign complete-phase convexity | $0\\le Z\\le1.5$ |
| Ordinary-label original functional, $1.7\\le x\\le2.3$ | {number(full['midpoint_deviation_upper']):.12e} sr |
| Improvement for the same complementary functional/domain | {full['midpoint_improvement_factor']:.6f} times |
| Stationary-safe discrepancy, $1.9\\le x\\le2.1$ | {number(middle['cap_error_upper']):.12e} sr |
| Discrepancy improvement from stage 16 | {middle['cap_upper_improvement_factor']:.6f} times |
| Azimuth-average interval on that stationary annulus | [{number(middle['average_lower']):.10e}, {number(middle['average_upper']):.10e}] sr |
| Reduction in average interval width | {middle['average_interval_width_reduction_factor']:.6f} times |

The complete main bound uses phase-local Peano curvature weights and
whole-convex-group geometry-minus-midpoint bounds. All 512 canonical
parents retain an exact complete cover; the outer positive charges are
not discarded. There are {a['curvature']['complete_new_C3_boxes']:,}
new C3 boxes and {a['Peano']['replayed_phase_curvature_boxes']:,}
replayed phase-curvature boxes, including inherited boxes.
The exact midpoint predictor is not recomputed: its approximately
1.66349% complete geometric error bound from stage 16 is retained.
The 3.07446% quantity above is a different, original absolute-functional bound.

The complementary calculation uses 192 radial intervals, 64 phase
intervals per sign, and 384 additional midpoint roots. All
{a['annulus']['replayed_uniform_event_root_boxes']:,} root boxes pass
strict mean-value existence and uniqueness tests. Its complete
$19\\le N\\le21$ necessary slab excludes additional branches by
the inherited stage-16 certificate.

The full $1.7\\le x\\le2.3$ annulus has geometric area approximately
[{number(full['geometry_lower']):.10e}, {number(full['geometry_upper']):.10e}] sr
and azimuth-average interval
[{number(full['average_lower']):.10e}, {number(full['average_upper']):.10e}] sr.
On $1.9\\le x\\le2.1$, the actual cap area is indirectly bounded by
[0, {number(middle['cap_area_upper']):.10e}] sr uniformly in source azimuth.
This follows from the average/discrepancy inequalities; it is not direct
integration of the phase-resolved indicator or a full-shell cap certificate.

## Analytic contribution and scope

[The method](methods.md) proves the phase-local Peano inequality with
kernel $K(t)=\\tfrac12\\min(t,1-t)^2$. Exact rational integration of
this kernel removes a substantial all-phase supremum overestimate.
[The transport note](label_transport.md) supplies an explicit counterexample
to invariance of the absolute midpoint functional under phase-dependent
relabeling, and a quantitative $BV$ transport-error inequality.
Thus the fold-label main and ordinary-label complementary functionals
are reported separately. A single full-shell original functional still
requires certified chart-transition and far-region control.

The stage-16 uniform geometric/finite-cap power-remainder proof draft
is retained with its inherited assumptions. This stage supplies neither
an effective exponent nor a useful uniform amplitude. The complete
103-case geometry grid is also retained: 53 wide cases and all-103
complete-main curvature certification remain open.

An experimental following-scale time map did not certify its 16 broad
pilot boxes. It is not used in any new bound; the validated fixed-scale
hyperbolic kernel supplies every fresh C3 certificate.

## Verification

The audit replays every new uniform root, phase enclosure, and
{a['Peano']['exact_rational_Peano_slabs']:,} exact rational Peano slabs.
It checks all complete C3 partitions and selected expensive jets,
all disjoint chosen parent covers, and convex geometry-minus-midpoint
witnesses. Sixteen independent MP80 critical references and two
independent ordinary midpoint-density references pass, together with
exact Peano normalization checks. These scalar diagnostics do not
replace the interval proof. All {a['inputs']['stage16_files_unchanged']}
stage-16 artifact hashes remain unchanged.

See [validation](results/validation.json), [audit](results/audit.json),
[input inventory](results/input_inventory.json), and
[Chinese reproduction instructions](README.md). Large Peano metadata
is losslessly gzip-compressed; its original JSON bytes are verified
before replacement. Runtime is Python {platform.python_version()},
python-flint {flint.__version__}, 160-bit Arb.

![Certified refinements](results/refinement_progress.png)
'''
    (HERE/'results_summary.md').write_text(text)
    paths=[p for p in HERE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.name!='artifact_manifest.json']
    hashes={str(p.relative_to(HERE)):digest(p) for p in sorted(paths)}
    dump(OUT/'artifact_manifest.json',dict(stage=17,files=len(hashes),sha256=hashes,scope='Stage17 only; excludes this manifest and Python bytecode.'))
    print('finalized stage17',len(hashes),'artifacts',flush=True)
