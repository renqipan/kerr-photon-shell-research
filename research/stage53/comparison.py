"""Compare analytic coefficients with the full five-order study and smooth data."""
from pathlib import Path
import argparse
import json
import numpy as np

from coefficients import OUT,S50,decode


def read(directory,name):
    return json.loads((directory/f'{name}.json').read_text())


def rates(n,phi):
    x=np.log(n)
    x=x-np.mean(x)
    weights=x/(x@x)
    assert np.all(np.abs(phi)>0.)
    return -weights@np.log(abs(phi)),weights


def summarize(directory):
    old=S50/'results'
    raw=read(old,'estimates')
    hold=read(old,'holdout')
    factors=read(directory,'coefficients')
    curves=read(directory,'smooth')
    order=np.array([r['n'] for r in curves])
    h=np.array([r['h'] for r in curves])
    n=order[:5]
    assert n.tolist()==raw['orders'] and hold['n']==n[-1]
    sample=raw['rows']+read(old,'broad_orders')['statistics']+[
        r for r in read(old,'outer_orders')['statistics'] if r['annulus']=='narrow']
    output=[]
    for entry in sample:
        name=entry.get('annulus','inner')
        j=0 if entry.get('transmission',1.)==1 else 1
        m=entry['m'] if name=='inner' else entry['mode']
        ref=factors[name]
        M0,M1,M2,P1,P2,cM,cP=[ref[k][j][m-1] for k in
                            ('mag0','mag1','mag2','angle1','angle2','boundary_mag2','boundary_angle2')]
        c0=decode(ref['c0'])[j,m-1]
        c=np.array([decode(r[name]['c'])[j,m-1] for r in curves])
        amp=abs(c)
        phi=np.angle(c/c0)
        p1=h*P1
        p2=p1+h*h*P2
        mag1=M0+h*M1
        mag2=mag1+h*h*M2
        obs=entry['phase_offset'] if name=='inner' else entry['phase']
        phase=np.array(obs['value'])
        mag=np.array(entry['magnitude']['value'])
        alpha,w=rates(n,phase)
        raw_exp=entry['exponent'] if name=='inner' else entry['phase_exponent']
        assert abs(alpha-raw_exp['value'])<1.e-12
        alpha1=rates(n,p1[:5])[0]
        alpha2=rates(n,p2[:5])[0]
        alpha_smooth=rates(n,phi[:5])[0]
        alpha_late=rates(order[-3:],phi[-3:])[0]
        impact=-w*np.log(abs(phase/phi[:5]))
        assert abs(sum(impact)-(alpha-alpha_smooth))<1.e-14
        short=dict(linear=alpha1,quadratic=alpha2,smooth=alpha_smooth,
                   smooth_last_three=rates(n[-3:],phi[2:5])[0],smooth_extended=alpha_late,
                   observed=alpha,halfwidth=raw_exp['halfwidth'],impact=impact.tolist())
        if name=='inner':
            short.update(holdout_phi=hold['phase']['value'][j][m-1],
                         holdout_se=hold['phase']['se'][j][m-1],
                         holdout_minus_smooth=hold['phase']['value'][j][m-1]-phi[4])
        print(name,j,m,'exponents',*[round(k,6) for k in
                    (alpha1,alpha2,alpha_smooth,alpha,raw_exp['halfwidth'],alpha_late)],
              'impacts',np.round(impact,6))
        curve=dict(magnitude=amp.tolist(),phase=phi.tolist(),mag1=mag1.tolist(),mag2=mag2.tolist(),
                   p1=p1.tolist(),p2=p2.tolist(),
                   amplitude_error_over_h3=((amp-mag2)/h**3).tolist(),
                   phase_error_over_h3=((phi-p2)/h**3).tolist(),
                   amplitude_term=((amp-mag1)/h**2).tolist(),angle_term=((phi-p1)/h**2).tolist())
        direct=dict(magnitude=mag.tolist(),phase=phase.tolist(),mag_half=entry['magnitude']['halfwidth'],
                    phase_half=obs['halfwidth'],
                    max_mag_error1=np.max(abs(mag-mag1[:5])),max_mag_error2=np.max(abs(mag-mag2[:5])),
                    max_phase_error1=np.max(abs(phase-p1[:5])),max_phase_error2=np.max(abs(phase-p2[:5])))
        effects=dict(mag2_total=M2,mag2_interior=M2-cM,phase2_total=P2,phase2_interior=P2-cP,
                     mag2_no_boundary=(mag2-h*h*cM).tolist(),
                     phase2_no_boundary=(p2-h*h*cP).tolist())
        output.append(dict(name=name,transmission=ref['transmissions'][j],mode=m,
                           exponent=short,curve=curve,direct=direct,effects=effects))
    return dict(n=order.tolist(),h=h.tolist(),rows=output)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=OUT)
    path=parser.parse_args().directory
    result=summarize(path)
    (path/'comparison.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
