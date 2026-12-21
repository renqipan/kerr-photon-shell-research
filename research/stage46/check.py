"""Fast consistency checks of archived timing results, without ray tracing."""
import json
import numpy as np

from corrected_cdf import ROOT, cdfs
from refined_cdf import refined
from probability import time_cdf


def read(name):
    return json.loads((ROOT/name).read_text())


def key(row):
    return row['n'],row['s'],row['tau_edge']


def check():
    raw = read('validation/boundary.json')
    reference = {key(r):r for r in raw['rows']}
    assert len(reference)==36
    for row in reference.values():
        by_sign = np.array(row['joint_cdf_by_sign'])
        assert abs(sum(row['sign_mass'])-1)<1e-12
        assert np.min(np.diff(by_sign))>-1e-12
        assert np.max(by_sign[:,-1]-row['sign_mass'])<1e-12
        assert np.max(abs(by_sign.sum(axis=0)-row['cdf']))<1e-12
        assert row['max_grid_refinement'] < 1e-10
    for name in ['refined','onset']:
        records = read(f'results/{name}.json')['rows']
        assert list(map(key,records))==list(reference)
        for row in records:
            ref = reference[key(row)]
            if name=='refined':
                assert row['oracle']==ref['cdf']+[ref['p8']]+ref['fixed_cdf']
                error = max(abs(np.array(row['refined'])-row['oracle']))
                assert abs(error-row['max_abs']['refined'])<1e-14
            else:
                assert row['observed']==ref['onset'] and row['observed_at_8']==ref['p8']
    for row in read('validation/direct.json'):
        ref = reference[key(row)]
        grid = raw['scaled_thresholds']
        comparison = [ref['cdf'][grid.index(v)] for v in row['v'][:-2]]
        comparison.extend([ref['p8'],ref['fixed_cdf'][0]])
        assert np.max(abs(np.asarray(comparison)-row['cdf']))<1e-10
        assert row['max_abs_log_saddle_difference']<1e-10
    for ray in read('validation/quartic.json'):
        for name in ('mp40','mp65'):
            assert abs(ray[name]['threshold_error'])<1.e-10
            assert abs(ray[name]['phase_error'])<1.e-10

    scan = read('results/cdf.json')['rows']
    pos = read('results/positive.json')
    assert len(scan)==len(pos)==13
    count=0
    for row, law in zip(scan,pos,strict=True):
        assert key(row)==key(law)
        ref=reference[key(row)]
        y = np.asarray(row['grid_y'])
        ray = np.asarray(row['reference_cdf'])
        assert np.all(np.diff(y)>0) and np.min(np.diff(ray))>-1.e-10
        assert max(abs(row['onset']-ref['onset']),abs(row['at_eight']-ref['p8']))<1e-10
        assert row['worst']['gamma']['max_abs']==row['onset']
        assert row['uncentered_gap']['max_abs']==row['at_eight']
        args = y,row['A'],row['gamma_e'],row['delta'],row['tau_e']
        models = cdfs(*args,128)
        models['refined']=refined(*args,row['x_e']*row['delta'],128)
        for name, f in models.items():
            assert abs(max(abs(f-ray))-row['worst'][name]['max_abs'])<1e-12
        offset = -(row['I_e']+row['B_t']*y)/row['x_e']**1.5
        cdf = time_cdf(offset,row,128)
        assert np.max(np.diff(cdf))<1e-12 and np.all((0<=cdf)&(cdf<=1))
        assert abs(max(abs(1-cdf-ray))-law['max_abs'])<1e-12
        count += len(y)
    print(f'Checked {len(reference)} boundary cases and {count} dense thresholds.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    check()
