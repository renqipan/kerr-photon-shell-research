"""Compare the regular angular flow to the separated rays and meridional motion."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'stage54'))
from longitude_mean import I_STAR, ZScreen, endpoints

NORTH=np.array([0.,0.,1.])


def angular(a,ell,q,i,sign,length):
    si,ci=np.sin(i),np.cos(i)
    initial=np.array([si,0,ci])
    theta=q+a*a*ci*ci-(ell*ci/si)**2
    assert theta>0
    velocity=sign*np.sqrt(theta)*np.array([ci,0,-si])+np.array([0,ell/si,0])
    def rhs(t,y):
        z=y[2]
        return np.r_[y[3:],a*a*z*NORTH-(q+ell*ell+2*a*a*z*z)*y[:3]]
    def turn(t,y):
        return y[5]
    sol=solve_ivp(rhs,(0,length),np.r_[initial,velocity],method='DOP853',
                  events=turn,rtol=3e-13,atol=3e-15)
    assert sol.success
    return sol.y[:3,-1],len(sol.t_events[0])


def run():
    rows=[]
    for n,offsets in [(20,(-16,-14,-8,-.5,0,.5)),(93,(-16,-8,-.5,0,.5))]:
        b=2/n
        for nu in offsets:
            i=I_STAR+b*b*nu
            screen=ZScreen(b**3,i,n,radial_nodes=88)
            for sign in (-1,1):
                Z=np.array([1.125])
                widths,_=endpoints(screen,Z,sign)
                w=(widths[1]+widths[2])/2
                x,_=screen.label(Z,w)
                imp=screen.impacts(x,w)
                ell,q=float(imp[0][0]),float(imp[1][0])
                lapse,az,_=screen.radial(x,w,imp,True)
                _,_,turns,z,phi=screen.ray(Z,np.log(w),sign,True)
                ray=np.sqrt(1-z[0]**2)*np.exp(1j*phi[0])
                vec,count=angular(screen.a,ell,q,i,sign,lapse[0])
                xy=complex(*vec[:2])*np.exp(1j*(az[0]-screen.a*lapse[0]))
                error=float(np.hypot(abs(ray-xy),vec[2]-z[0]))
                assert count==turns[0]==n and error<3e-8
                rows.append(dict(n=n,nu=nu,sign=sign,count=count,error=error))
    # A ray with zero axial angular momentum passes through a pole. Compare
    # with the independently integrated, unwrapped meridional coordinate.
    s=ZScreen(.001,I_STAR,20,radial_nodes=88)
    x=brentq(lambda x:s.impacts(x,.001)[0],1.,2.)
    q=float(s.impacts(x,.001)[1])
    def meridian(t,y):
        return -np.sqrt(q+s.a*s.a*np.cos(y)**2)
    sol=solve_ivp(meridian,(0,3),[I_STAR],method='DOP853',rtol=3e-13,atol=3e-15)
    angle=sol.y[0,-1]
    target=np.array([np.sin(angle),0,np.cos(angle)])
    vec,count=angular(s.a,0.,q,I_STAR,-1,3.)
    err=float(np.linalg.norm(vec-target))
    assert sol.success and count==-int(np.floor(angle/np.pi))>1 and err<1.e-9
    print(len(rows),'rays. Max vector error',max(r['error'] for r in rows),
          'meridian',count,err)
    return dict(rays=rows,meridian_count=count,meridian_error=err)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    result=run()
    path=HERE/'results/flow.json'
    if args.check:
        recorded=json.loads(path.read_text())
        for a,b in zip(result['rays'],recorded['rays'],strict=True):
            assert all(a[k]==b[k] for k in ('n','nu','sign','count'))
            assert abs(a['error']-b['error'])<3.e-8
        assert recorded['meridian_count']==result['meridian_count']
        assert abs(recorded['meridian_error']-result['meridian_error'])<1.e-9
    else:
        path.write_text(json.dumps(result,indent=2)+'\n')
