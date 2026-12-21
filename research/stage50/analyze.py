"""Paired finite-order estimates, approach rates, and numerical sensitivity."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

from paired import OUT, ORDERS, POWERS, NODES, SEEDS, R
from average import TRANS, decode, path_values


def moments(level, sphere):
    assert [v['transmission'] for v in level['estimates']]==TRANS.tolist()
    return np.asarray([np.r_[v['area'],decode(v['modes'])] for v in level['estimates']])/sphere


def read(raw):
    meta=raw['meta']
    assert meta['seeds']==SEEDS and meta['powers']==list(POWERS)
    assert meta['annulus']==[1.24,10.] and meta['transmissions']==[1.,.5]
    assert meta['center']==.7 and meta['half_width']==.3
    assert [s['n'] for s in meta['scenes']]==list(ORDERS)
    assert all(s['s']==2 and s['tau']==.45 for s in meta['scenes'])
    assert [(r['seed'],r['n']) for r in raw['rows']]==[(s,n) for s in SEEDS for n in ORDERS]
    data=[]
    for row in raw['rows']:
        base,radial=row['base'],row['radial']
        assert base['nodes']==NODES and radial['nodes']==48
        assert [e['power'] for e in base['levels']]==list(POWERS)
        assert [e['power'] for e in radial['levels']]==[POWERS[0]]
        assert max(base['residual'],radial['residual'])<5.e-9
        assert max(base['max_log_width'],radial['max_log_width'])<-120
        sphere=meta['scenes'][ORDERS.index(row['n'])]['sphere']
        data.append([moments(level,sphere) for level in base['levels']+radial['levels']])
    moments_all=np.array(data).reshape(len(SEEDS),len(ORDERS),len(POWERS)+1,2,3)
    assert np.all(abs(path_values(moments_all))<1.)
    return moments_all


def jackknife(x):
    # One deletion removes all orders, signs, transmissions and resolutions.
    pooled=x.mean(axis=0)
    return np.concatenate((pooled[None],(len(x)*pooled-x)/(len(x)-1)),axis=0)


def summarize(stat):
    value=stat[0]
    n=len(stat)-1
    se=np.std(stat[1:],ddof=1,axis=0)*(n-1)/np.sqrt(n)
    return dict(value=value.tolist(),se=se.tolist(),halfwidth=(t.ppf(.975,n-1)*se).tolist())


def exponent(phase_err):
    # Last axis follows n. Measure the finite-range exponent only when
    # all signs of the phase residual, including deletions, are consistent.
    assert np.all(phase_err<0.)
    x=np.log(np.array(ORDERS[-phase_err.shape[-1]:]))
    centered=x-x.mean()
    return -np.log(-phase_err)@centered/(centered@centered)


def fit(err,h):
    # Diagnostic unweighted regression through the known asymptotic origin.
    return err@np.linalg.pinv(np.stack((h,h**2),axis=1)).T


def analyze(data):
    raw=json.loads((data/'paired.json').read_text())
    mean=json.loads((data/'average.json').read_text())
    x=read(raw)
    samples=jackknife(x)
    stats=samples[:,:,len(POWERS)-1]
    h=np.sqrt([r['x'] for r in raw['meta']['scenes']])
    assert [r['n'] for r in mean['rows']]==list(ORDERS)
    assert np.allclose(h,[r['h'] for r in mean['rows']],rtol=1.e-13,atol=0)
    avg=np.array([decode(r['fine']) for r in mean['rows']])
    q0,q1=decode(mean['q0']),decode(mean['q1'])
    c0=path_values(q0)
    c=path_values(stats)
    old=path_values(samples[:,:,len(POWERS)-2])
    control=path_values(samples[:,:,-1])-path_values(samples[:,:,0])
    assert min(np.real(stats[...,0]).ravel())>0.
    rays=2*len(ORDERS)*len(SEEDS)*sum(2**(POWERS[-1]-i) for _,_,i in R.STRATA)
    details=raw['meta']['scenes']
    maxima=dict(phase=max(s['base']['residual'] for s in raw['rows']),
                base_to_double_probe=max(v['phase_refinement'] for r in details for v in r['diagnostics']),
                inverse_slope=max(v['inverse_slope_error'] for r in details for v in r['diagnostics']),
                tail=max(r['tail'] for r in details),
                radial_combined=np.max(abs(control[0])),
                finest_step=np.max(abs(abs(c[0])-abs(old[0]))),
                average_refinement=max(r['max_coefficient_change'] for r in mean['rows']))
    rows=[]
    for it,tr in enumerate(TRANS):
        area=stats[:,:,it,0].real
        for j in range(2):
            phase=c[:,:,it,j]
            mag=abs(phase)
            base=c0[it,j]
            offset=np.angle(phase/base)
            slope=mean['amplitude_slope'][it][j]
            angular=mean['phase_slope'][it][j]
            avg_c=path_values(avg)[:,it,j]
            avg_phase=np.angle(avg_c/base)
            row=dict(transmission=tr,m=j+1,limit=abs(base),phase_limit=np.angle(base),
                     amplitude_slope=slope,angle_slope=angular,
                     unnormalized=summarize(abs(stats[:,:,it,j+1])),
                     area=summarize(area),
                     area_limit=q0[it,0].real,area_slope=q1[it,0].real,
                     fit_area=summarize(fit(area-q0[it,0].real,h)),
                     magnitude=summarize(mag),real=summarize(np.real(phase)),imag=summarize(np.imag(phase)),
                     phase_offset=summarize(offset),
                     scaled_amplitude=summarize((mag-abs(base))/h),
                     scaled_phase=summarize(offset/h),
                     predicted_amplitude=(abs(base)+slope*h).tolist(),
                     predicted_phase=(angular*h).tolist(),
                     average_amplitude=abs(avg_c).tolist(),average_phase=avg_phase.tolist(),
                     minus_average=summarize(mag-abs(avg_c)),
                     phases_minus_average=summarize(offset-avg_phase),
                     step_amplitude=summarize(np.diff(mag,axis=1)),
                     step_phase=summarize(np.diff(offset,axis=1)),
                     fit_amp=summarize(fit(mag-abs(base),h)),fit_phase=summarize(fit(offset,h)),
                     exponent=summarize(exponent(offset)),
                     exponent_last_three=summarize(exponent(offset[:,-3:])),
                     resolution=summarize(mag-abs(old[:,:,it,j])),
                     radial_re=summarize(control[:,:,it,j].real),radial_im=summarize(control[:,:,it,j].imag))
            rows.append(row)
    ratios=[]
    for j in range(2):
        normalized=abs(c[:,:,1,j]/c[:,:,0,j])
        absolute=abs(stats[:,:,1,j+1]/stats[:,:,0,j+1])
        assert np.allclose(absolute,normalized*(stats[:,:,1,0]/stats[:,:,0,0]).real,rtol=1e-13,atol=0.)
        ratios.append(dict(m=j+1,ratio=summarize(normalized),absolute=summarize(absolute),
                           gain=summarize(abs(c[:,:,1,j])-abs(c[:,:,0,j]))))
    return dict(scrambles=len(SEEDS),orders=list(ORDERS),h=h.tolist(),base_rays=rays,maxima=maxima,
                rows=rows,paired=ratios)


def display(report):
    print(report['base_rays'],report['maxima'])
    for r in report['rows']:
        print('transmission',r['transmission'],'m',r['m'])
        for k in ['magnitude','phase_offset','step_amplitude','fit_amp','fit_phase','exponent','exponent_last_three']:
            print(k,np.round(r[k]['value'],6),'+/-',np.round(r[k]['halfwidth'],6))
        for k in ['predicted_amplitude','average_amplitude','average_phase']:
            print(k,np.round(r[k],6))
        print('sample-average differences in SE',
              *[np.round(np.array(r[k]['value'])/r[k]['se'],3) for k in ['minus_average','phases_minus_average']])
    for r in report['paired']:
        print('Ratios m',r['m'])
        for k in ['ratio','absolute']:
            print(k,np.round(r[k]['value'],6),'+/-',np.round(r[k]['halfwidth'],6))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=OUT)
    parser.add_argument('--output',type=Path,default=OUT/'estimates.json')
    args=parser.parse_args()
    results=analyze(args.input)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    args.output.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    display(results)
