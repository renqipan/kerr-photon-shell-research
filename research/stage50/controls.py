"""Compare the first correction to the independent Stage 47 inner and outer data."""
import argparse
import json
from pathlib import Path
import numpy as np

from paired import OUT, R, SEEDS
from average import Y, Y0, T, TRANS, MODES, WINDOW, disk, gauss, decode, coeffs, path_values
from analyze import jackknife, summarize


def old_scenes():
    for name in ('inner','broad','narrow'):
        old=json.loads((R.OUT/R.filename(name)).read_text())
        meta=old['metadata']
        assert meta['n']==40960 and meta['s']==2 and meta['tau_edge']==.45
        assert meta['center']==disk.CENTER and meta['halfwidth']==disk.HALF
        assert meta['seeds']==R.seeds_for(name) and set(meta['seeds']).isdisjoint(SEEDS)
        pooled=[]
        for row in old['scrambles']:
            chosen=row['baseline']['levels'][-1]['estimates']
            pooled.append([np.r_[v['area'],decode(v['modes'])] for v in chosen])
        yield name, jackknife(np.asarray(pooled)/meta['sphere_dense'])


def transparent_coefficients(name,degree):
    # Both controls have no blockers. Keep the common phase center at R_s=10.
    inner,outer=disk.ANNULI[name]
    assert 0<.5+(Y(outer)-Y(30.))/T<.5+(Y(inner)-Y(30.))/T<1
    y,w=gauss(degree,Y(outer),Y(inner))
    parity=MODES*disk.H_STAR/4
    e=np.exp(.5j*(disk.J(disk.radius(y))-disk.J(10.))[:,None]*MODES)
    base=w@e
    factor=WINDOW*disk.HALF*np.cos(parity)/(T*np.pi)
    slope=(-2*w*(y-Y0))@e - 1j*(5.5*MODES+T*np.tan(parity))*base
    return (factor*base)[None],(factor*slope)[None]


def compare():
    h=np.sqrt(disk.EdgeScene(40960).x_e)
    controls=[]
    for name,prior in old_scenes():
        if name=='inner':
            q0,q1=coeffs(128)
        else:
            q0,q1=transparent_coefficients(name,192)
            a,b=transparent_coefficients(name,96)
            assert max(np.max(abs(a-q0)),np.max(abs(b-q1)))<1.e-12
        old = np.array([r['weight_over_spherical_area']*np.r_[1,decode(r['coefficient'])]
                        for r in disk.limits()['models'] if r['annulus']==name and r['transmission']>0.])
        assert np.max(abs(q0-old))<1.e-12
        c0=path_values(q0)
        slope=q1[:,1:]/q0[:,1:] - q1[:,:1]/q0[:,:1]
        for j in range(len(c0)):
            for k in range(2):
                observed=path_values(prior)[:,j,k]
                amp=summarize(abs(observed))
                ph=summarize(np.angle(observed/c0[j,k]))
                mag=abs(c0[j,k])
                amp_slope=mag*slope[j,k].real
                ph_slope=slope[j,k].imag
                row=dict(name=name,transmission=TRANS[j],mode=k+1,magnitude=amp,phase_offset=ph,
                         limit=mag,slope_amplitude=amp_slope,slope_phase=ph_slope,
                         first_amplitude=mag+h*amp_slope,first_phase=h*ph_slope)
                controls.append(row)
                print(name,TRANS[j],k+1,'limit, first, observed, width',mag,row['first_amplitude'],
                      amp['value'],amp['halfwidth'],'phase',row['first_phase'],ph['value'],ph['halfwidth'])
    return dict(n=40960,h=h,controls=controls)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT/'controls.json')
    args=parser.parse_args()
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(compare(),indent=2,allow_nan=False)+'\n')
