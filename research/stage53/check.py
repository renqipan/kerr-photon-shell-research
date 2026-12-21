"""Audit the saved second-order disk results without rerunning the mask quadrature."""
import argparse
import json
from pathlib import Path
from contextlib import redirect_stdout
from io import StringIO

import numpy as np
from scipy.stats import qmc

from coefficients import OUT,calculate,decode,disk
from comparison import read,summarize
from smooth import (Edge,ORDERS,factor,gap_shear,residual,half_lapses,launch,ratio,
                    finite,crossing)
from window import Y,Y0,Y1,radial,intercepts,locate,time_map
from fresnel import coefficient


def match(a,b):
    if isinstance(a,dict):
        assert set(a)==set(b)
        for key in a:
            match(a[key],b[key])
    elif isinstance(a,list) and a and isinstance(a[0],dict):
        for x,y in zip(a,b,strict=True):
            match(x,y)
    elif isinstance(a,str):
        assert a==b
    else:
        np.testing.assert_allclose(a,b,rtol=1e-10,atol=2.e-12)


def test_radial(n):
    """Compare the direct mask primitives against finite-spin subtracted kernels."""
    e=Edge(n,2,.45)
    g=np.linspace(0.,1.,127)
    u=np.repeat(g*5,len(g))
    y=np.tile(Y0+g*(Y1-Y0),len(g))
    x=e.e+e.length*u*u
    R=disk.radius(y)
    G,J=radial(x,y)
    d=e.labels(u/np.sqrt(e.width))[-2]
    az0=residual(e,x,29.,64,True)+residual(e,x,R-1,64,True)
    az1=(G+radial(x,Y(30.))[0]-4*np.sqrt(x*(1+x))/x)/x
    azerr=np.max(abs(az0-az1))
    off=gap_shear(e,e.length*u*u)+residual(e,x,29.,64)+residual(e,x,R-1,64)-disk.J(30.)-disk.J(10.)
    end=.5*half_lapses(e,x)[1]-launch(e,x,d)
    gaperr=0.
    for sign in (-1,1):
        center=intercepts(e,u,sign)[2]
        gaperr=max(gaperr,np.max(abs(.5*(off+sign*end)-(center+.5*J))))
    rho=2*y/((1-x*(y*y-.25))*G)
    rhoerr=np.max(abs(rho-ratio(e,x,y)))
    inverr=np.max(abs(locate(e,time_map(e,x,y),x)[0]-y))
    assert azerr<3.e-7 and gaperr<3.e-10 and rhoerr<2.e-11 and inverr<1.e-12
    return dict(n=n,npoints=len(y),azimuth=azerr,half_gap=gaperr,rho=rhoerr,inversion=inverr)


def test_rays(n):
    """Compare the deterministic phase and weight with a different radial inversion."""
    e=Edge(n,2,.45)
    scene=disk.EdgeScene(n)
    u,y=qmc.Sobol(2,scramble=True,seed=535300).random_base2(12).T
    u=u*5.
    y=Y0+(Y1-Y0)*y
    rows=[]
    for sign in (-1,1):
        chi,w,selected,ni,no,_,_=disk.disk_rays(scene,u,y,sign,'inner',48)
        x,b,center,cut,num,_=intercepts(e,u,sign)
        G,J=radial(x,y)
        psi=b+time_map(e,x,y)
        m=np.cos(psi+disk.CENTER)>=np.cos(disk.HALF)
        rho=2*y/((1-x*(y*y-.25))*G)
        weight=num*rho*factor(e,x,disk.radius(y)-1)*np.exp(-n*e.ge-scene.log_scale)
        row=dict(sign=sign,rays=len(u),phase=np.max(abs(psi+center+.5*J-chi)),
                 relative_weight=np.max(abs(weight/w-1.)),mask=int(np.count_nonzero(selected!=m)),
                 counts=int(np.count_nonzero((ni!=1)|(no!=(y<cut)))))
        assert row['mask']==row['counts']==0
        assert row['phase']<1.e-5 and row['relative_weight']<1.e-8
        rows.append(row)
    return rows


def test_summary(directory):
    factors=read(directory,'coefficients')
    match(factors,calculate())
    smooth=read(directory,'smooth')
    with redirect_stdout(StringIO()):
        summary=summarize(directory)
    match(summary,read(directory,'comparison'))
    assert [row['n'] for row in smooth]==list(ORDERS)
    maxres=0.
    for row in smooth:
        h=row['h']
        e=Edge(row['n'],2,.45)
        assert abs(h-np.sqrt(e.e))<1.e-16
        for name in ('inner','broad','narrow'):
            data=row[name]
            q=decode(data['Q'])
            assert np.all(q[:,0].real>0) and np.max(abs(q[:,0].imag))<1.e-15
            np.testing.assert_allclose(q[:,1:]/q[:,:1],decode(data['c']),atol=1.e-14)
            term=decode(factors[name]['q'])
            err=np.max(abs(q-term[0]-h*term[1]-h*h*term[2]))/h**3
            maxres=max(maxres,err)
            assert data['refinement']<1.e-10 and data.get('stage50_difference',0.)<1.e-8
            if row['n'] in (ORDERS[0],ORDERS[-1]):
                np.testing.assert_allclose(q,finite(row['n'],name,16,44,56),rtol=1.e-11,atol=1.e-13)
    e=Edge(ORDERS[-1],2,.45)
    rate=(crossing(e,np.asarray(e.e),Y1,1)-factors['inner']['cuts'][1])/e.e
    assert abs(rate-factors['inner']['shift'][0])<1.e-4
    assert maxres<8.2
    print('Smooth checks and original exponent decomposition passed. Max scaled Q error',maxres)
    for entry in summary['rows']:
        row=factors[entry['name']]
        j=row['transmissions'].index(entry['transmission'])
        m=entry['mode']-1
        curve=entry['curve']
        assert abs(curve['amplitude_term'][-1]-row['mag2'][j][m])<.001
        assert abs(curve['angle_term'][-1]-row['angle2'][j][m])<.005
    return smooth


def test_window(directory,smooth):
    masks=read(directory,'window')
    corners=read(directory,'fresnel')
    proxies=read(directory,'fold_proxy')
    assert [r['n'] for r in masks]==[640,640,2560,2560]
    diagnostics=[]
    for i,(s,p,r) in enumerate(zip(smooth[:5],corners,proxies,strict=True)):
        n=s['n']
        assert n==p['n']==r['n']
        assert abs(p['h35']-s['h']**3.5)<1.e-16
        q=decode(s['inner']['Q'])
        c=q[:,1:]/q[:,:1]
        a=decode(p['Q'])*p['h35']
        b=decode(r['Q_correction'])
        assert np.max(abs(a[:,0].imag))<1.e-14 and np.max(abs(b[:,0].imag))<1.e-14
        assert p['max_change']<1.e-8 and r['max_change']<1.e-11
        row=dict(n=n,corner_max=np.max(abs(a)),proxy_max=np.max(abs(b)),
                 proxy_c_max=np.max(abs((q+b)[:,1:]/(q+b)[:,:1]-c)),
                 proxy_phase2=np.angle((q+b)[:,2]/q[:,2]).tolist())
        if i<2:
            np.testing.assert_allclose(a/p['h35'],coefficient(Edge(n,2,.45),8192,72),
                                       atol=2.e-10,rtol=1.e-7)
            lo,hi=masks[2*i:2*i+2]
            assert lo['n']==hi['n']==n
            assert [lo['label_nodes'],hi['label_nodes']]==[4,6]
            assert lo['panels']<hi['panels'] and hi['crossing_residual']<1.e-7
            d=decode(hi['Q'])
            cnew=decode(hi['c'])
            np.testing.assert_allclose(d[:,1:]/d[:,:1],cnew,atol=1.e-14)
            change=np.max(abs(cnew-decode(lo['c'])))
            assert change<1.e-8
            delta=d-q
            row.update(direct_max=np.max(abs(delta)),corner_error=np.max(abs(delta-a)),
                       proxy_error=np.max(abs(delta-b)),c_refinement=change,
                       direct_c_max=np.max(abs(cnew-c)),
                       direct_phase2=np.angle(d[:,2]/q[:,2]).tolist(),
                       radial=test_radial(n),rays=test_rays(n))
            assert row['proxy_error']<.05*row['direct_max']
        diagnostics.append(row)
    return diagnostics


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=OUT)
    parser.add_argument('--save',action='store_true')
    args=parser.parse_args()
    rows=test_summary(args.directory)
    data=test_window(args.directory,rows)
    if args.save:
        (args.directory/'diagnostics.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    print(json.dumps(data,indent=2,allow_nan=False))
    print('All checks passed.')


if __name__=='__main__':
    main()
