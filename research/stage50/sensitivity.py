"""High-order source-mask sensitivity on the actual finest-resolution seed."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse
import json
import numpy as np

from paired import R, ORDERS, POWERS, NODES, SEEDS, OUT
from average import Y0, Y1, TRANS, encode, path_values
from analyze import moments


def trace(job):
    seed, power, region, sign, left, right = job
    scene=R.disk.EdgeScene(ORDERS[-1])
    a,b,shift=R.STRATA[region]
    count=2**(power-shift)
    stream=R.qmc.Sobol(2,scramble=True,seed=seed+101*region)
    if left:
        stream.fast_forward(left)
    samples=stream.random(right-left)
    u=a+(b-a)*samples[:,0]
    y=Y0+(Y1-Y0)*samples[:,1]
    prefactor=(b-a)*(Y1-Y0)/count
    total=np.zeros((3,2,3),complex)
    switches=np.zeros(2,int)
    dphase=np.zeros(2)
    dweight=np.zeros(2)
    for j in range(0,len(u),R.BLOCK):
        sl=slice(j,j+R.BLOCK)
        traces=[R.disk.disk_rays(scene,u[sl],y[sl],sign,'inner',k) for k in (20,NODES,48)]
        for i,(chi,w,mask,ki,ko,_,_) in enumerate(traces):
            factor=w[None,mask]*TRANS[:,None]**(ki[mask]+ko[mask])
            z=np.exp(1j*np.remainder(chi[mask],2*np.pi))
            total[i]+=prefactor*(factor@np.column_stack((np.ones(len(z)),z,z*z)))
            if i<2:
                fine=traces[-1]
                assert np.array_equal(ki,fine[3]) and np.array_equal(ko,fine[4])
                switches[i]+=np.count_nonzero(mask!=fine[2])
                dphase[i]=max(dphase[i],np.max(abs(chi-fine[0])))
                dweight[i]=max(dweight[i],np.max(abs(w/fine[1]-1)))
    return seed,len(u),total,switches,dphase,dweight


def run(args):
    raw=json.loads((args.directory/'paired.json').read_text())
    targets=[r for r in raw['rows'] if r['n']==ORDERS[-1]]
    assert [r['seed'] for r in targets]==SEEDS
    sphere=raw['meta']['scenes'][-1]['sphere']
    specs=[]
    for i,s in enumerate(SEEDS):
        power=POWERS[-1] if i==0 else POWERS[0]
        for region,(_,_,shift) in enumerate(R.STRATA):
            count=2**(power-shift)
            chunk=min(count,32768)
            for sign in (-1,1):
                for start in range(0,count,chunk):
                    specs.append((s,power,region,sign,start,min(start+chunk,count)))
    rows=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        pieces=list(pool.map(trace,specs))
    for i,s in enumerate(SEEDS):
        parts=[r for r in pieces if r[0]==s]
        rays=sum(p[1] for p in parts)
        total=np.sum([p[2] for p in parts],axis=0)/sphere
        power=POWERS[-1] if i==0 else POWERS[0]
        assert rays==2*sum(2**(power-shift) for _,_,shift in R.STRATA)
        base=moments(targets[i]['base']['levels'][POWERS.index(power)],sphere)
        assert np.max(abs(total[1]-base))<1.e-12
        if i:
            fine=moments(targets[i]['radial']['levels'][0],sphere)
            assert np.max(abs(total[2]-fine))<1.e-12
        shift=abs(path_values(total[:2])-path_values(total[2]))
        row=dict(seed=s,power=power,rays=rays,moments=encode(total),
                 switches=np.sum([p[3] for p in parts],axis=0).tolist(),
                 max_phase=np.max([p[4] for p in parts],axis=0).tolist(),
                 max_relative_weight=np.max([p[5] for p in parts],axis=0).tolist(),
                 coefficient_changes=shift.tolist())
        rows.append(row)
        print(s,power,row['switches'],row['max_phase'],np.max(shift,axis=(1,2)),flush=True)
    result=dict(n=ORDERS[-1],nodes=[20,NODES,48],rays=sum(r['rays'] for r in rows),
                switches=np.sum([r['switches'] for r in rows],axis=0).tolist(),rows=rows)
    (args.directory/'sensitivity.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=2)
    run(parser.parse_args())
