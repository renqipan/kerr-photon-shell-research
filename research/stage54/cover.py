"""Validated order support at kappa=1/1000 and n=20 for new inclinations."""
from functools import lru_cache
from pathlib import Path
import sys, json, gzip
from time import perf_counter
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stage51'))
import grid as G
from grid import GEOM, B, arb, ctx
from event_charts import Scene
from outside_strips import check
from fold_geometry import theta, parameter_derivatives, x_from_fold, screen_fold_density
from survey import Screen, I_STAR, endpoints

OUT=HERE/'results'
BINS=1024


def scene(nu):
    return Scene(dict(kappa='0.001',n='20',observer='critical',nu=str(nu),
                      coordinate_low='0',coordinate_high='24'))


class Fold(Screen):
    """Fast proposals only. All widths and root boxes are proved separately."""
    def label(self,u,w):
        x=np.full_like(u,self.x_edges[0])+self.b**2*u**2/12
        for _ in range(7):
            val,slope=self.visibility(x,w)
            x-=(val-self.b**2*u**2)/slope
        assert np.max(abs(self.visibility(x,w)[0]-self.b**2*u**2))<1e-11
        return x,np.ones_like(x)


def generate(nu,path,replay=False):
    ctx.prec=160
    s=scene(nu)
    g=Fold(.001,I_STAR+.01*nu,20,radial_nodes=64)
    mono=json.loads((GEOM/'time_monotonicity_k0.001.json').read_text())
    assert mono['certified'] and arb(mono['kappa']).overlaps(s.k)
    t0=perf_counter()
    z=24*(np.arange(BINS)+.5)/BINS
    rows=[]
    for sign in [-1,1]:
        logh,logl=endpoints(g,z,sign)
        xs=g.label(z,np.exp(logh))[0]
        for j in range(BINS):
            a,b=24*j/BINS,24*(j+1)/BINS
            def prove(sense,l,h,depth=0):
                x=arb(float(xs[j]))
                wc=(l+h)/2
                for _ in range(3):
                    x=(x-(theta(s.k,x,wc,s.angle)-s.eps*((a+b)/2)**2)/
                       parameter_derivatives(s.k,x,wc,s.angle)['tx']).mid()
                s._outside_guess=float(x)
                try:
                    ok,r=check(s,a,b,l,h,sign,sense,mono)
                    if ok:
                        return [r]
                except (ValueError,ZeroDivisionError,OverflowError):
                    pass
                if sense=='high' and depth<3:
                    mid=(l*h).sqrt().mid()
                    return prove(sense,l,mid,depth+1)+prove(sense,mid,h,depth+1)
                raise ValueError('Wider proposal required')
            for pad in [.08,.16,.32,.64,1.,1.5,2.,3.]:
                wl=arb(float(np.exp(logl[j]-pad)))
                wh=arb(float(np.exp(logh[j]+pad)))
                assert 0<wl<wh<arb('.01')
                try:
                    proof=prove('low',arb(0),wl)+prove('high',wh,arb('.01'))
                    break
                except ValueError:
                    continue
            else:
                raise ValueError((nu,sign,j))
            Z=B.interval(a,b)
            w=B.interval(wl,wh)
            x=x_from_fold(s.k,Z,w,s.angle,float(xs[j]))
            upper=(screen_fold_density(s.k,Z,w,s.angle,x)*(wh-wl)*(b-a)).upper()
            assert upper>0 and x>2*s.k and x<1
            saved=str(x)
            with ctx.workprec(112):
                # The atlas reads the serialized enclosure at its working precision.
                assert arb(saved).contains(x)
            rows.append(dict(status='certified',j=j,sign=sign,low_hex=a.hex(),high_hex=b.hex(),
                        lower_hex=float(wl).hex(),upper_hex=float(wh).hex(),x_box=str(x),
                        upper=str(upper),pad=pad,proof=proof))
            if j%128==0 and not replay:
                print(nu,sign,j,float(x.mid()),float(upper),pad,round(perf_counter()-t0,2),flush=True)
    if replay:
        with gzip.open(path,'rt') as f:
            assert list(map(json.loads,f))==rows
        return
    with gzip.GzipFile(path,'wb',mtime=0) as f:
        for row in rows:
            f.write((json.dumps(row,separators=(',',':'))+'\n').encode())
    for cut in [10,12,14,16,18,20,22]:
        print(nu,cut,sum(float(arb(r['upper'])) for r in rows if (r['j']+1)*24/BINS>cut))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for arg in sys.argv[1:]:
        generate(int(arg),OUT/f'strip_{int(arg)}.jsonl.gz')
