"""Disjoint cap composition and full-shell original midpoint functional."""
from stage19_common import *
from outer_chart import inverse,ordinary_scene,zmax


def direct_cover():
    keys=['geometry_lower','geometry_upper','average_lower','average_upper','cap_error_upper'];old=load(S17/'results/complement_summary.json')['full'];total={k:arb(old[k]) for k in keys}
    cut=decode(load(OUT/'complement_ledger.json')['direct_cover_cut_exact'])
    paths=[OUT/f'phase_bridge/label_{i:03d}.json' for i in range(128)]
    paths += [S18/f'results/bridge_x200_t64/label_{i:03d}.json' for i in range(32,200)]
    paths += [S18/f'results/inner_x192_t64/label_{i:03d}.json' for i in range(192)]
    for idx,p in enumerate(paths):
        m=load(p)
        if idx:
            for s in m['signs']:
                for k in keys:total[k]+=arb(s[k])
        else:
            length=decode(m['x_high_exact'])-cut;assert length>0
            for r in rows(p.with_name(p.stem+'_cells.jsonl.gz')):
                A,beta=decode(r['A_exact']),decode(r['beta_exact']);measure=length*(decode(r['t_high_exact'])-decode(r['t_low_exact']));av=positive_product(A,beta/arb.pi())*measure
                total['geometry_lower']+=(A.lower()*measure).lower();total['geometry_upper']+=(A.upper()*measure).upper()
                total['average_lower']+=max(arb(0),av.lower());total['average_upper']+=av.upper()
                if not beta.is_zero():total['cap_error_upper']+=(A.upper()*(1-beta.lower()/arb.pi())*measure).upper()
    return {k:v.lower() if k.endswith('lower') else v.upper() for k,v in total.items()}


def cap():
    G=direct_cover();ledger=load(OUT/'complement_ledger.json');R=arb(ledger['remaining_geometry_upper']).upper();old=load(S18/'results/full_cap_budget.json')
    compgeom=(G['geometry_upper']+R).upper();compD=(G['cap_error_upper']+R).upper();sourceU=min(compgeom,(G['average_upper']+G['cap_error_upper']+R).upper())
    prior=load(S12/'results/cap_refined_s512.json');critical=load(S11/'results/validation.json')['critical'];BV=arb(prior['BV_upper']).upper()
    Glo=arb(critical['main_lower']).lower();Ghi=(arb(critical['main_upper']).upper()+compgeom).upper()
    avgU=min((arb('.4')/arb.pi()*compgeom).upper(),(G['average_upper']+arb('.4')/arb.pi()*R).upper())
    sourceL=(arb(prior['average_lower']).lower()-BV+max(arb(0),(G['average_lower']-G['cap_error_upper']).lower())).lower()
    wholeU=(arb(prior['average_upper']).upper()+BV+sourceU).upper()
    result=dict(whole_shell_hybrid_cap_budget=True,whole_shell_inverse_phase_BV=False,covered={k:str(v) for k,v in G.items()},remaining_geometry_upper=str(R),
        complete_complement_geometry_upper=str(compgeom),complete_complement_cap_discrepancy_upper=str(compD),
        complete_complement_average_lower=str(G['average_lower']),complete_complement_average_upper=str(avgU),
        complement_average_interval_width_improvement_factor=number((arb(old['complete_complement_average_upper'])-arb(old['complete_complement_average_lower']))/(avgU-G['average_lower'])),
        reduction_from_stage18_fraction=str((1-compD/arb(old['complete_complement_cap_discrepancy_upper'])).lower()),
        whole_shell_cap_discrepancy_upper=str((BV+compD).upper()),whole_shell_source_lower=str(sourceL),whole_shell_source_upper=str(wholeU),
        source_fraction_lower=str((sourceL/Ghi).lower()),source_fraction_upper=str((wholeU/Glo).upper()),
        necessity_certificate='ordinary_completeness.json; uses full-band period bounds and fixed-x Lambda monotonicity')
    dump(OUT/'full_cap_budget.json',result);return result


def functional():
    assert load(OUT/'ordinary_completeness.json')['all_passed'] and load(OUT/'outer_completeness.json')['all_passed']
    tr=load(OUT/'chart_transport.json');old=load(S18/'results/transport.json');newinner=arb(0);outer=arb(0)
    for t in tr['tiles']:
        target='inner' if t['band']=='bridge' else 'outer'
        amount=sum((arb(s['common_fold_original_functional_upper']) for s in t['signs']),arb(0))
        if target=='inner':newinner+=amount
        else:outer+=amount
    for t in old['tiles']:
        if t['band']=='bridge' and t['index']<32:continue
        newinner+=sum((arb(s['common_fold_original_functional_upper']) for s in t['signs']),arb(0))
    turningG=turningM=arb(0)
    for i in range(40):
        m=load(OUT/f'phase_turning/label_{i:03d}.json');dx=decode(m['x_high_exact'])-decode(m['x_low_exact'])
        for s in m['signs']:
            turningG+=arb(s['geometry_upper']);turningM+=(decode(s['midpoint']['A_exact']).upper()*dx).upper()
    # For any nonnegative sheet-restricted pushforward density rho,
    # E(rho)<=int rho dt dZ + int rho(Z,1/2)dZ. Coarea converts these
    # two masses into the ordinary area and midpoint masses above.
    turning=(turningG+turningM).upper();far=farG=farM=arb(0)
    for i in range(192):
        for s in load(OUT/f'outer_fold/label_{i:03d}.json')['signs']:
            far+=arb(s['original_functional_upper']);farG+=arb(s['geometry_upper']);farM+=arb(s['midpoint_mass_upper'])
    sc=ordinary_scene();last=load(OUT/'phase_outer/label_099.json');aa,bb=decode(last['halo_low_exact']),decode(last['halo_high_exact']);far_last=load(OUT/'outer_fold/label_191.json');interfaces=[]
    rr=rows(OUT/'outer_fold/label_191_cells.jsonl.gz')
    for sign in [-1,1]:
        values=[r for r in rr if r['sign']==sign]+[next(s['midpoint'] for s in far_last['signs'] if s['sign']==sign)]
        w=B.interval(min(decode(r['w_exact']).lower() for r in values),max(decode(r['w_exact']).upper() for r in values));x=inverse(sc,zmax(),w)
        assert aa.lower()<=x.lower() and x.upper()<=bb.upper();interfaces.append(dict(sign=sign,w_exact=encode(w),x_exact=encode(x),inside_outer_halo=True))
    main=arb(load(OUT/'functional_summary.json')['original_midpoint_deviation_upper']);total=(main+newinner.upper()+outer.upper()+turning+far.upper()).upper()
    result=dict(whole_shell_original_midpoint=True,whole_shell_inverse_phase_BV=False,original_main_upper=str(main),common_inner_complement_upper=str(newinner.upper()),
        common_outer_monotone_upper=str(outer.upper()),outer_visible_edge_chart_upper=str(far.upper()),outer_edge_geometry_upper=str(farG.upper()),outer_edge_midpoint_mass_upper=str(farM.upper()),turning_area_upper=str(turningG.upper()),
        turning_midpoint_mass_upper=str(turningM.upper()),turning_original_functional_upper=str(turning),whole_shell_original_functional_upper=str(total),
        relative_over_geometry_lower=str((total/arb(load(S13/'results/midpoint_density.json')['full_geometry_lower']).lower()).upper()),
        outer_interfaces=interfaces,turning_physical_cover=['1.699999','1.800001'],
        definition='Sum over polar signs and physical fold sheets. Each fold-label density sums all physical event roots, and is extended by zero outside its phase-dependent support. The turning charge uses coarea and midpoint mass, not an inverse-phase velocity.',
        uniform_asymptotic_functional_tail_certified=False,full_shell_effective_power_remainder=False)
    dump(OUT/'full_functional.json',result);return result


if __name__=='__main__':
    c=cap();f=functional();main=load(OUT/'functional_summary.json');critical=load(OUT/'critical_constants.json')
    result=dict(stage=19,functionals=main,cap_budget=c,whole_shell_functional=f,critical_drift=critical,
        scope=dict(all_103_physical_main_C3=False,uniform_effective_exponent=False,uniform_effective_amplitude=False,uniform_effective_threshold=False))
    dump(OUT/'validation.json',result);print(json.dumps(dict(main=main['original_midpoint_deviation_upper'],convex=main['complete_phase_convex_prefix_by_sign'],cap=c,full_functional=f),indent=2))
