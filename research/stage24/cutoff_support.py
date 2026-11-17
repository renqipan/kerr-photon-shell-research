"""Certify inactive width truncation on selected ordinary physical mains."""
from stage24_common import *
from physical_atlas import canonical
from event_charts import Scene
from practical_slopes import jacobian
import csv


def calculate():
    table=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()));reports=[];wc=arb('.01')
    for case in [0,1,6]:
        sc=Scene(table[case]);rr,sources=canonical(case);proofs=[];inherited=0
        def check(r,a,b,path=''):
            u=B.interval(arb(a),arb(b));x=sc.eps*u.exp()
            phase=B.event_field(sc.k,x,wc,sc.angle,r['sign'])[0]-(sc.n+(r['sign']>0)-arb('.5'))
            if not phase.upper()<0:
                assert len(path)<12,(case,r['canonical_id'],path,str(phase))
                m=(a+b)/2;return check(r,a,m,path+'0')+check(r,m,b,path+'1')
            lo,hi=arb(r['rectangle_low']).lower(),arb(r['rectangle_high']).upper();assert lo<wc<hi
            slopes=[]
            try:
                for j in range(16):
                    wl=lo+(hi-lo)*j/16;wh=lo+(hi-lo)*(j+1)/16
                    m,_,_,_=jacobian(sc,u,B.interval(wl,wh),float(x.mid()),r['sign']);assert m>0
                    slopes.append(dict(width_index=j,lower_exact=encode(wl),upper_exact=encode(wh),negative_event_slope_lower_exact=encode(m)))
            except (ValueError,AssertionError,ZeroDivisionError,OverflowError):
                assert len(path)<12,(case,r['canonical_id'],path)
                m=(a+b)/2;return check(r,a,m,path+'0')+check(r,m,b,path+'1')
            return [dict(canonical_id=r['canonical_id'],path=path,label_low_hex=a.hex(),label_high_hex=b.hex(),cutoff_phase_upper_exact=encode(phase.upper()),slopes=slopes)]
        for r in rr:
            if arb(r['rectangle_high']).upper()<=wc:inherited+=1;continue
            assert arb(r['rectangle_low']).lower()<wc
            proofs+=check(r,float.fromhex(r['low_hex']),float.fromhex(r['high_hex']))
        reports.append(dict(case=case,observer=table[case]['observer'],n=int(float(table[case]['n'])),canonical_strips=len(rr),
            inherited_below_cutoff_strips=inherited,cutoff_tested_strips=len(rr)-inherited,proofs=proofs,width_cutoff_active_on_declared_main=False,
            source_sha256={str(p.relative_to(ROOT)):digest(p) for p in sources}))
        print('width cutoff support case',case,'retained below',inherited,'fresh strips',len(rr)-inherited,'new boxes',len(proofs),flush=True)
    return dict(all_passed=True,cases=reports,scope='Full native declared mains only. Cases0/1 shell complements remain open. A canonical enclosure extending above .01 is not evidence of an active physical truncation. The event at .01 lies before phase zero and the canonical event is decreasing through the containing rectangle.',
        ordinary_complete_shell_case6=True,additional_complete_shell_cases_0_1=False)


if __name__=='__main__':dump(OUT/'cutoff_support.json',calculate())
