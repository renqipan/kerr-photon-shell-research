"""Compare the fixed sample with auxiliary finite-geometry phase curves."""
import json
import argparse
from pathlib import Path
import sys
import numpy as np
from sample import OUT,HERE,ORDERS,decode
from evaluate import rate
sys.path.insert(0,str(HERE.parent/'stage53'))
from smooth import Edge,finite
from fold_proxy import first,series


def compute(directory):
    ref=json.loads((directory/'exponents.json').read_text())
    base=decode(json.loads((HERE.parent/'stage53/results/coefficients.json').read_text())['inner']['c0'])
    mean=[]
    added=[]
    table=series(17)
    for n in ORDERS:
        a=finite(n,'inner',16,44,56)
        b=a+first(Edge(n,2,.45),table,40)
        mean.append(np.angle((a[:,1:]/a[:,:1])/base))
        added.append(np.angle((b[:,1:]/b[:,:1])/base))
    out=[]
    for row in ref['rows']:
        i=int(row['transmission']!=1.)
        j=row['m']-1
        m=np.array(mean)[:,i,j]
        f=np.array(added)[:,i,j]
        a=rate(m)
        b=rate(f)
        v=row['observed']['value']
        sd=row['observed']['se']
        obj=dict(transmission=row['transmission'],m=row['m'],mean=m.tolist(),with_proxy=f.tolist(),
                 alpha_mean=a,alpha_proxy=b,observed_minus_proxy=v-b,standardized=(v-b)/sd,
                 phase_difference=(row['phase']['value']-f).tolist())
        out.append(obj)
        print(i,j,a,b,v,v-b,(v-b)/sd)
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=OUT)
    args=parser.parse_args()
    (args.directory/'diagnostics.json').write_text(json.dumps(compute(args.directory),indent=2)+'\n')
