"""Finite-parameter radial-time monotonicity, including the w=0 closure.

Use rho as the independent variable and w=rho^2*Wbar. The normalized
coefficients have finite limits at rho=0, so no tiny-w grid cutoff is needed.
Positive A_v/rho, B_v/rho, rho_v/rho prove Lambda_w<0 at fixed x.
"""
from pathlib import Path
import json,time,argparse
from fold_geometry import B,arb,ctx
import numpy as np

QUALITY=arb('.5')


def normalized(k,x,rho):
    r=1+x;z=(k/x)**2;h=x+z;rho2=(rho**2).nonnegative_part()
    Lbar=rho2+4*r*rho+4*r*h
    K=r.sqrt()*(x+4)*rho2+2*r*r.sqrt()*(x+2)*rho+4*r*r.sqrt()*x*(1-z)
    J=1+(x**3-7*x*x)/4+k*k-2*x*rho-rho2
    disc=K*K-4*J*rho2*Lbar
    if not (K>0 and disc>0):raise ValueError('Inverse-width positive branch not certified')
    Wbar=2*Lbar/(K+disc.sqrt());w=rho2*Wbar
    c2=4*r*h-w*r.sqrt()*(x+4)-w*w
    Abar=4*rho2+12*r*rho+2*c2-rho*Wbar*(2*r*r.sqrt()*(x+2)+2*x*w)
    BB=6*rho2+12*r*rho+c2
    if not (Abar>0 and BB>0 and K-2*w*J>0):raise ValueError('Normalized simple root not certified')
    R=Wbar*(K-2*w*J)/Abar
    c2v=-w*r.sqrt()*(x+4)-2*w*w
    Avbar=2*BB*R+2*c2v-rho*Wbar*(2*r*r.sqrt()*(x+2)+4*x*w)
    Bvbar=(12*rho+12*r)*R-rho*Wbar*(r.sqrt()*(x+4)+2*w)
    return w,R,Avbar,Bvbar,Abar,BB,Wbar


def certify_box(k,x,Wmax,panels=64):
    rho=B.outer_data(k,x,Wmax)[0].upper()*arb('1.1')
    for _ in range(5):
        values=normalized(k,x,rho)
        if values[0].lower()>Wmax.upper():break
        rho*=arb('1.2')
    else:raise ValueError('Inverse root graph does not reach requested width')
    minima=[arb('1e100')]*3;coefficient_minima=[arb('1e100')]*2;Wratio=arb(0)
    start=min(x.lower()/64,rho/64).lower()
    grid=[arb(0)]+[start*(rho/start)**(arb(i)/panels) for i in range(panels+1)]
    pending=[(left,right,0) for left,right in zip(grid[:-1],grid[1:])];rho_intervals=[]
    while pending:
        left,right,depth=pending.pop();rr=B.interval(left.lower(),right.upper()).nonnegative_part()
        try:
            _,R,Avbar,Bvbar,Abar,BB,Wbar=normalized(k,x,rr)
            h=x+((k/x)**2).nonnegative_part()
            ca=Abar/h;cb=BB/h
            if not (all(v>0 for v in [R,Avbar,Bvbar]) and ca>QUALITY and cb>QUALITY):
                raise ValueError('Positive normalized coefficient bounds need subdivision')
        except (ValueError,ZeroDivisionError):
            if depth>=6:raise ValueError('Normalized rho leaf needs narrower x box')
            mid=(left+right)/2
            pending.extend([(left,mid,depth+1),(mid,right,depth+1)]);continue
        rho_intervals.append([str(left.lower()),str(right.upper()),str(Wbar.upper()),str(ca.lower()),str(cb.lower())])
        minima=[min(a,b.lower()) for a,b in zip(minima,[R,Avbar,Bvbar])]
        coefficient_minima=[min(a,b.lower()) for a,b in zip(coefficient_minima,[ca,cb])]
        Wratio=max(Wratio,Wbar.upper())
    if not 9-x-rho>0:raise ValueError('Radial endpoint outside finite source section')
    return dict(x_lower=str(x.lower()),x_upper=str(x.upper()),rho_upper=str(rho.upper()),rho_start=str(start),rho_panels=panels,rho_intervals=rho_intervals,
                inverse_endpoint_width_lower=str(values[0].lower()),R_lower=str(minima[0]),Av_over_rho_lower=str(minima[1]),Bv_over_rho_lower=str(minima[2]),
                A_over_rho_h_lower=str(coefficient_minima[0]),B_over_h_lower=str(coefficient_minima[1]),width_over_rho_squared_upper=str(Wratio))


def certify(k,low,high,Wmax=arb('.01'),initial=128):
    grid=np.geomspace(float(low)*.9999999999999,float(high)*1.0000000000001,initial+1)
    pending=[(arb(float(a)),arb(float(b)),0) for a,b in zip(grid[:-1],grid[1:])];records=[];fail=[]
    while pending:
        a,b,depth=pending.pop()
        try:
            error=None
            for panels in [64]:
                try:record=certify_box(k,B.interval(a,b),Wmax,panels);error=None;break
                except (ValueError,ZeroDivisionError) as e:error=e
            if error is not None:raise error
            records.append(record)
        except (ValueError,ZeroDivisionError) as e:
            if depth>=12:fail.append(dict(low=str(a),high=str(b),reason=str(e)));continue
            mid=(a*b).sqrt();pending.extend([(a,mid,depth+1),(mid,b,depth+1)])
    return dict(kappa=str(k),x_low=str(low),x_high=str(high),common_width=str(Wmax),certified_boxes=records,failures=fail,
                certified=not fail,scope='Fixed-x finite-section Mino-time monotonicity only; polar period, initial phase and fold drift are separately bounded.')


def main():
    global QUALITY
    p=argparse.ArgumentParser();p.add_argument('--kappa',default='.001');p.add_argument('--low',default='.002');p.add_argument('--high',default='.75');p.add_argument('--prefix',default='time_monotonicity');p.add_argument('--initial',type=int,default=128);p.add_argument('--quality',default='.5');args=p.parse_args()
    QUALITY=arb(args.quality)
    start=time.monotonic();result=certify(arb(args.kappa),arb(args.low),arb(args.high),initial=args.initial);result['elapsed_seconds']=time.monotonic()-start
    path=Path(__file__).resolve().parent/'results'/f'{args.prefix}_k{float(arb(args.kappa)):g}.json'
    path.write_text(json.dumps(result,indent=2)+'\n');print('monotonicity',result['certified'],'boxes',len(result['certified_boxes']),'failures',len(result['failures']),'seconds',result['elapsed_seconds'],flush=True)


if __name__=='__main__':main()
