"""Interval supports at exact s=2. Proposals never decide membership."""
from spin import *
import argparse
import numpy as np
from time import perf_counter
from cover import Fold,check,theta,parameter_derivatives,screen_fold_density,x_from_fold

BINS=1024


def proposals(sc):
    s=Fold(float(K),float(sc.angle),N,radial_nodes=64)
    z=24*(np.arange(BINS)+.5)/BINS
    both=np.tile(z,2)
    target=np.repeat([N,N+1],BINS)
    result={}
    for sign in (-1,1):
        l=np.full_like(both,-180.)
        h=np.full_like(both,-5.)
        for _ in range(38):
            m=(l+h)/2
            below=s.ray(both,m,sign)>target
            l=np.where(below,m,l)
            h=np.where(below,h,m)
        logh,logl=np.split((l+h)/2,2)
        xs=s.label(z,np.exp(logh))[0]
        for j in range(BINS):
            result[j,sign]=(xs[j],logl[j],logh[j])
    return result


def prove(sc,mono,j,sign,guess,wl,wh):
    a,b=24*j/BINS,24*(j+1)/BINS
    assert 0<wl<wh<arb(WMAX)
    def outside(sense,l,h,depth=0):
        x=arb(float(guess))
        wc=(l+h)/2
        for _ in range(4):
            x=(x-(theta(sc.k,x,wc,sc.angle)-sc.eps*((a+b)/2)**2)/
               parameter_derivatives(sc.k,x,wc,sc.angle)['tx']).mid()
        sc._outside_guess=float(x)
        try:
            ok,row=check(sc,a,b,l,h,sign,sense,mono)
            if ok:
                return [row]
        except (ValueError,ZeroDivisionError,OverflowError):
            pass
        if sense=='high' and depth<4:
            m=(l*h).sqrt().mid()
            return outside(sense,l,m,depth+1)+outside(sense,m,h,depth+1)
        raise ValueError('Need a broader support')
    proof=outside('low',arb(0),wl)+outside('high',wh,arb(WMAX))
    Z=B.interval(a,b)
    w=B.interval(wl,wh)
    x=x_from_fold(sc.k,Z,w,sc.angle,float(guess))
    upper=(screen_fold_density(sc.k,Z,w,sc.angle,x)*(wh-wl)*(b-a)).upper()
    assert upper>0 and x>2*sc.k and x<1
    saved=str(x)
    with ctx.workprec(112):
        assert arb(saved).contains(x)
    return dict(status='certified',j=j,sign=sign,low_hex=a.hex(),high_hex=b.hex(),
                lower_hex=float(wl).hex(),upper_hex=float(wh).hex(),x_box=saved,
                guess_hex=float(guess).hex(),upper=str(upper),proof=proof)


def generate(index,step=1,replay=False):
    mono=monotonicity()
    sc=scene(index)
    start=perf_counter()
    path=OUT/f'support_{index}.jsonl.gz'
    if replay:
        rows=list(A.load(path))
        assert len(rows)==2*BINS
    else:
        rows=[]
        prop=proposals(sc)
    for j in range(0,BINS,step):
        for sign in (-1,1):
            if replay:
                row=rows[2*j+int(sign>0)]
                wl,wh,guess=[float.fromhex(row[key+'_hex']) for key in ('lower','upper','guess')]
                r=prove(sc,mono,j,sign,guess,arb(wl),arb(wh))
                assert row==r
            else:
                guess,l,h=prop[j,sign]
                for pad in (.0125,.025,.05,.1,.2,.4,.8,1.6,3.2):
                    wl,wh=arb(float(np.exp(l-pad))),arb(float(np.exp(h+pad)))
                    try:
                        r=prove(sc,mono,j,sign,guess,wl,wh)
                        break
                    except ValueError:
                        pass
                else:
                    raise ValueError((index,j,sign,guess,l,h))
                rows.append(r)
            if not replay and (step>1 or j%64==0) and sign<0:
                print(index,j,pad,len(r['proof']),float(arb(r['upper'])),round(perf_counter()-start,2),flush=True)
    if not replay and step==1:
        store(path,rows)
        for cut in (8,9,10,11,12,13,14):
            print(index,cut,sum(float(arb(r['upper'])) for r in rows if 24*(r['j']+1)/BINS>cut),flush=True)
    return rows


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cases',type=int,nargs='+',choices=OFFSETS)
    p.add_argument('--step',type=int,default=1)
    p.add_argument('--replay',action='store_true')
    args=p.parse_args()
    for index in args.cases:
        generate(index,args.step,args.replay)
