"""Full-band period-aware exclusion and negative slopes on all ordinary tiles."""
from stage19_common import *
from phase_annulus import scene
from practical_slopes import jacobian
from scipy.optimize import brentq
import time


def run(parts=192,width_parts=64):
    sc=scene();source=S11/'results/time_monotonicity_wide_k0.001.json';assert load(source)['certified']
    charts=[];rr=[];start=time.monotonic()
    for i in range(parts):
        a=arb('.45')+arb('1.86')*i/parts;b=arb('.45')+arb('1.86')*(i+1)/parts;x=B.interval(a.lower(),b.upper())
        ad=B.angular(sc.k,x,B.interval(0,arb('.01')).nonnegative_part(),sc.angle);Tfull=ad['T'];assert Tfull>0 and ad['qminus'].lower()>=0 and ad['qminus'].upper()<=arb('.5')
        def propose(xx,target):return brentq(lambda v:number(B.N_meanvalue(sc.k,xx,arb(float(v)).exp()))-target,-180,-20)
        lc=min(propose(xx.mid(),21) for xx in [a,b]);hc=max(propose(xx.mid(),19) for xx in [a,b]);padding=.2
        for _ in range(12):
            lo,hi=arb(float(lc-padding)),arb(float(hc+padding));wl,wh=lo.exp(),hi.exp()
            lamlo=B.N_meanvalue(sc.k,x,wl)*B.angular_base(sc.k,x,wl)['T'];lamhi=B.N_meanvalue(sc.k,x,wh)*B.angular_base(sc.k,x,wh)['T']
            lower=(lamlo.lower()/Tfull.upper()).lower();upper=(lamhi.upper()/Tfull.lower()).upper()
            if lower>21 and upper<19:break
            padding*=2
        else:raise ValueError('Full-band period exclusion failed')
        assert hi.exp()<arb('.01')
        charts.append(dict(index=i,x_low_exact=encode(a),x_high_exact=encode(b),x_exact=encode(x),log_low_exact=encode(lo),log_high_exact=encode(hi),
            full_band_period_exact=encode(Tfull),full_band_qminus_exact=encode(ad['qminus']),low_width_N_lower_exact=encode(lower),high_width_N_upper_exact=encode(upper)))
        grid=[lo]+[(lo+(hi-lo)*j/width_parts).mid() for j in range(1,width_parts)]+[hi]
        for j,(l,h) in enumerate(zip(grid[:-1],grid[1:])):
            w=B.interval(l.exp().lower(),h.exp().upper())
            for sign in [-1,1]:
                m,_,_,Mv=jacobian(sc,(x/sc.eps).log(),w,float(x.mid()),sign);assert m>0
                rr.append(dict(chart=i,width_index=j,sign=sign,log_low_exact=encode(l),log_high_exact=encode(h),slope_lower_exact=encode(m),slope_upper_exact=encode(Mv)))
        if i%24==0:print('period-aware completeness',i,flush=True)
    with gzip.open(OUT/'ordinary_completeness_boxes.jsonl.gz','wt',newline='\n') as f:
        for r in rr:f.write(json.dumps(r)+'\n')
    dump(OUT/'ordinary_completeness.json',dict(all_passed=True,parts=parts,width_parts=width_parts,domain=['.45','2.31'],width_band=['0','.01'],charts=charts,
        slope_boxes=len(rr),source=str(source.relative_to(ROOT)),source_sha256=digest(source),elapsed_seconds=time.monotonic()-start,
        conclusion='Fixed-x Lambda monotonicity plus full-band period bounds exclude all widths outside the necessary N slab. Strict E_v<0 inside it excludes extra branches. No monotonicity of N is assumed.'))
    print('complete ordinary physical atlas',len(rr),flush=True)


if __name__=='__main__':run()
