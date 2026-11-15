"""Complete necessary-N exclusions using time monotonicity and full-band T.

The inherited monotonicity theorem concerns Lambda, not N=Lambda/T.
An endpoint N check alone cannot be propagated through the whole width
band. This verifier supplies the missing full-band period comparison.
"""
from stage19_common import *
from phase_annulus import scene


def replay(path):
    sc=scene();m=load(path);records=[]
    for c in m['charts']:
        x=decode(c['x_exact']);lo,hi=decode(c['log_low_exact']),decode(c['log_high_exact'])
        Tfull=B.angular_base(sc.k,x,B.interval(0,arb('.01')).nonnegative_part())['T'];assert Tfull>0
        ll=B.N_meanvalue(sc.k,x,lo.exp())*B.angular_base(sc.k,x,lo.exp())['T']
        hh=B.N_meanvalue(sc.k,x,hi.exp())*B.angular_base(sc.k,x,hi.exp())['T']
        low=(ll.lower()/Tfull.upper()).lower();high=(hh.upper()/Tfull.lower()).upper()
        passed=bool(low>21 and high<19)
        records.append(dict(index=c['index'],full_band_period_exact=encode(Tfull),low_width_N_lower_exact=encode(low),high_width_N_upper_exact=encode(high),sufficient_exclusion=passed))
    return dict(source=str(path.relative_to(ROOT)),source_sha256=digest(path),all_passed=all(r['sufficient_exclusion'] for r in records),charts=records,
        time_monotonicity_scope='Lambda at fixed x; no monotonicity of N is assumed')


if __name__=='__main__':
    regions=[replay(S18/'results/inner_completeness.json'),replay(S16/'results/annulus_completeness.json')]
    result=dict(all_passed=all(r['all_passed'] for r in regions),regions=regions,used_in_final_budget=False,
        resolution='Superseded by fresh wider necessary-N slabs in ordinary_completeness.json.')
    dump(OUT/'inherited_period_diagnostic.json',result);print('inherited period diagnostic',[(r['source'],r['all_passed']) for r in regions],flush=True)
