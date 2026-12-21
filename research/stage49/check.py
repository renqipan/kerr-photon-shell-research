"""Recheck the finite theorem, endpoint intervals and independent point samples."""
import json
import sys

from flint import arb,ctx
from scipy.special import ellipj,ellipeinc
import numpy as np

from edge_jets import ROOT, Edge, prior
from uniform import angular
from distance import gap, onset_bounds
sys.path.insert(0,str(ROOT.parent/'stage46'))
from validation.boundary import Edge as Reference
from corrected_cdf import primitive


def records(path):
    rows=json.loads((ROOT/path).read_text())['rows']
    return {r['n']:r for r in rows if r.get('s',2)==2 and r['n'] in prior.ORDERS}


def independent(scene):
    # Recompute the unsimplified likelihood in binary64 using distinct
    # finite-leg quadratures, at interior labels without fold subtraction.
    ref=Reference(scene.n,2,.45)
    for val,expected in [(scene.B,ref.slope),(scene.rate,ref.ge),(scene.tau,ref.te),
                         (scene.A,ref.width),(scene.I,ref.intercept)]:
        assert abs(float(val)/expected-1)<1.e-12
    c=float(scene.scale)
    e0=ref.e
    delta=float(scene.delta)
    eps=float(scene.eps)
    a=ref.width
    g=ref.ge
    def a1(q):
        return 1/16+q-3*q*q/4
    z=np.array([.02,.25,.75,1.,2.,4.,8.,12.,16.,24.,31.99])
    t=np.sqrt(z/a)
    row=ref.labels(t)
    amp0=ref.labels(np.array([0.]))[8][0]
    x=e0+ref.length*z
    taup=ref.derivatives(x)[1]
    jp=ref.radial(x+1j*x*1e-16)[1].imag/(x*1e-16)
    worst=0.
    for j,v in enumerate(z):
        enclosure=scene.values(arb(float(v)))
        f,k,F,G,R0,R1=map(float,enclosure.values())
        gd,initial,terminal=angular(scene,arb(float(v)))
        assert abs(row[0][j]*row[9][j]-float(gd.mid())*np.sqrt(v))<=float(gd.rad())*np.sqrt(v)+1.e-12
        for u in (-.92,-.4,.1,.78):
            sign=np.sign(u)
            q=v*(f+u*k)
            slope=F+u*G
            actual=a*(row[6][j]+row[-1][j]*u/scene.n)
            grad=c*ref.length*(jp[j]-(scene.n+u)*taup[j])
            diff=abs(q-actual)
            assert diff<2.e-10 and abs(slope-grad)<1.e-10
            L=(np.log(row[8][j]/amp0)+np.log(row[0][j]/g)
               -(row[0][j]-g)*u+sign*row[0][j]*row[9][j]
               +actual+.5*np.log(actual/v)-np.log(grad))
            d=delta*a1(q)-a*delta*u/2+2*sign*eps*np.sqrt(q)
            rho=lambda t: np.log1p(t)-t
            R=(R0+u*R1+rho(u*k/f)/2-rho(u*G/F)+.75*delta*(u*v*k)**2
               +sign*(row[0][j]*row[9][j]-2*eps*np.sqrt(q)))
            # Test enclosure, not coincidence with the center of its
            # Lagrange remainder. The last label is near the outer cutoff.
            U=arb(float(u))
            Z=arb(float(v))
            r,k1,D1,E1,J0,J1=enclosure.values()
            Q=Z*(r+U*k1)
            def rlog(b):
                return b.log1p()-b
            checked=(scene.logC+J0+U*J1+rlog(U*k1/r)/2-rlog(U*E1/D1)
                     +3*scene.delta*(U*Z*k1)**2/4+sign*Z.sqrt()*gd+
                     scene.delta*(arb(1)/16+Q-3*Q**2/4)-scene.A*scene.delta*U/2)
            assert abs(checked.mid()-float(L))<checked.rad()+arb('2e-10')
            worst=max(worst,diff,abs(L-(float(scene.logC)+d+R)))
            K,E,D,m=(row[i][j] for i in (2,3,4,5))
            arg=u-np.rint(u)
            P=np.sqrt(D)*(ellipeinc(ellipj(2*K*arg,m)[3],m)-2*E*arg)
            assert abs(c*(P-primitive(u)))<float(terminal.upper())+1.e-12
    return worst


def verify():
    ctx.prec=192
    model=records('results/remainders.json')
    tube=records('tube/results.json')
    onsets=records('results/onsets.json')
    distances={r['n']:r for r in json.loads((ROOT/'results/distance.json').read_text())}
    numeric=records('../stage46/results/cdf.json')
    positive={r['n']:r for r in json.loads((ROOT.parent/'stage46/results/positive.json').read_text())
              if r['s']==2}
    caps={2560:('1.921e-5','1.886e-5','0.09759133','0.09762975','0.27407726','0.27411568'),
          10240:('2.888e-6','2.910e-6','0.08101642','0.08102220','0.22174986','0.22175565'),
          40960:('4.455e-7','4.551e-7','0.06613636','0.06613726','0.17918650','0.17918740')}
    assert set(model)==set(onsets)==set(tube)==set(distances)==set(prior.ORDERS)
    powers={10240:(('.13421','.13456'),('.15280','.15293')),
            40960:(('.14637','.14644'),('.15373','.15376'))}
    for n,r in model.items():
        # Distance records contain one-sided endpoints at this precision.
        # Constructing Edge in the independent check resets Arb to 264 bits.
        ctx.prec=190
        assert r['tau_edge']=='0.45' and arb(r['kappa']).overlaps((arb(2)/n)**3)
        assert arb(tube[n]['physical_cdf_error_upper'])<arb('1e-14')
        assert arb(r['min_transport_derivative'])>arb('.751') and arb(r['min_q_cut'])>arb('27.54')
        for i,model_name in enumerate(('signed','positive')):
            v=arb(r[f'physical_{model_name}_upper'])
            assert 0<v<arb(caps[n][i])
            assert v*n*arb(n).root(3)<arb('.673')
            assert v<arb('.774')*arb(r['X'])**2
            scan=positive[n]['max_abs'] if i else numeric[n]['worst']['refined']['max_abs']
            assert v>scan
        for j,key in enumerate(('finite','eight')):
            case=onsets[n][key]
            lo,hi=arb(case['physical_lower']),arb(case['physical_upper'])
            assert arb(caps[n][2+2*j])<lo<hi<arb(caps[n][3+2*j])
            assert lo<numeric[n]['at_eight' if j else 'onset']<hi
            assert arb(case['quad_radius'])<arb('3.5e-9')
            saved=distances[n][key]
            for field,val in gap(r,onsets[n],bool(j)).items():
                assert arb(val).overlaps(arb(saved[field]))
            for field,val in onset_bounds(r,saved,bool(j)).items():
                assert arb(val).overlaps(arb(saved['asymptotic'][field]))
            if n in powers:
                previous=onsets[n//4][key]
                lower=(arb(previous['physical_lower'])/hi).log()/arb(4).log()
                upper=(arb(previous['physical_upper'])/lo).log()/arb(4).log()
                lower_cap,upper_cap=map(arb,powers[n][j])
                assert lower_cap<lower<upper<upper_cap<arb(1)/6
                for estimate,bound in zip((lower.lower(),upper.upper()),saved['exponent_from_previous'],strict=True):
                    assert estimate.overlaps(arb(bound))
        discrepancy=independent(Edge(n))
        print(f'n={n} bounds and thresholds verified, maximum midpoint discrepancy {discrepancy:.3g}',flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    verify()
