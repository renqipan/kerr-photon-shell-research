"""Exclude extra event branches outside the stationary-annulus root strips.

N is monotone on the inherited full width band. Since q_minus is in
[0,1/2] and q_plus in [1/2,1], order n implies n-1 <= N <= n+1.
Certify a larger N slab and E_v<0 everywhere inside it, for both signs.
This proves completeness, not just existence of one canonical root branch.
"""
from stage16_common import *
from types import SimpleNamespace
from scipy.optimize import brentq
from practical_slopes import jacobian
import time


def run(parts=64,width_parts=64):
    start=time.monotonic();k=arb('.001');eps=(k.log()*2/3).exp();angle=(2*arb(3).sqrt()-3).sqrt().acos()
    scene=SimpleNamespace(k=k,eps=eps,angle=angle,n=20,fold=False)
    mono_path=S11/'results/time_monotonicity_wide_k0.001.json';mono=load(mono_path);assert mono['certified']
    rr=[];charts=[]
    for i in range(parts):
        a=arb('1.7')+arb('.6')*i/parts;b=arb('1.7')+arb('.6')*(i+1)/parts;x=B.interval(a.lower(),b.upper())
        assert x.lower()>=arb(mono['x_low']).upper() and x.upper()<=arb(mono['x_high']).lower()
        # Verify the observer initial phases on the entire declared band.
        ad=B.angular(k,x,B.interval(0,arb('.01')).nonnegative_part(),angle)
        assert ad['qminus'].lower()>=0 and ad['qminus'].upper()<=arb('.5')
        def proposal(xx,target):
            return brentq(lambda v:float(B.N_meanvalue(k,xx,arb(float(v)).exp()).mid())-target,-90,-20,xtol=1e-10)
        low=min(proposal(xx.mid(),21) for xx in [a,b]);high=max(proposal(xx.mid(),19) for xx in [a,b]);padding=.2
        for _ in range(10):
            ll=arb(float(low-padding));hh=arb(float(high+padding))
            left=B.N_meanvalue(k,x,ll.exp())-21;right=B.N_meanvalue(k,x,hh.exp())-19
            if left>0 and right<0:break
            padding*=2
        else:raise ValueError('Necessary N slab did not close')
        assert hh.exp()<arb('.01')
        charts.append(dict(index=i,x_low_exact=encode(a),x_high_exact=encode(b),x_exact=encode(x),log_low_exact=encode(ll),log_high_exact=encode(hh),
            low_N_minus_21_exact=encode(left),high_N_minus_19_exact=encode(right),qminus_on_full_band_exact=encode(ad['qminus'])))
        grid=[ll]+[(ll+(hh-ll)*j/width_parts).mid() for j in range(1,width_parts)]+[hh]
        for j,(lo,hi) in enumerate(zip(grid[:-1],grid[1:])):
            w=B.interval(lo.exp().lower(),hi.exp().upper())
            for sign in [-1,1]:
                mw,_,xx,Mv=jacobian(scene,(x/eps).log(),w,float(x.mid()),sign);assert mw>0
                rr.append(dict(chart=i,width_index=j,sign=sign,log_low_exact=encode(lo),log_high_exact=encode(hi),x_exact=encode(xx),w_exact=encode(w),
                    slope_lower_exact=encode(mw),slope_upper_exact=encode(Mv)))
        if i%16==0:print('complete annulus',i,'slope boxes',len(rr),'seconds',round(time.monotonic()-start,1),flush=True)
    with gzip.open(OUT/'annulus_completeness_boxes.jsonl.gz','wt',newline='\n') as stream:
        for r in rr:stream.write(json.dumps(r)+'\n')
    result=dict(all_passed=True,annulus=['1.7','2.3'],n=20,band=['0','.01'],charts=charts,parts=parts,width_parts=width_parts,slope_boxes=len(rr),
        full_width_N_monotonicity_source=str(mono_path.relative_to(ROOT)),source_sha256=digest(mono_path),elapsed_seconds=time.monotonic()-start,
        conclusion='All physical order-20 branches on the annulus lie in this N slab. Strict negative event derivatives there exclude additional roots; the endpoint-certified canonical t=0,1 strips contain the whole single-order set.')
    dump(OUT/'annulus_completeness.json',result);print('annulus completeness passed',len(rr),flush=True)


if __name__=='__main__':run()
