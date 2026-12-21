"""Fixed-point interval clipping on the order-93 atlases."""
from pathlib import Path
import argparse
from tempfile import TemporaryDirectory
from time import perf_counter
from spin import *
from patches import S,NODES,ANGLES,DENSITY,BANDS
import clip as C

Q=C.Q
SKY=C.SKY
ORIGINAL=C.replace_once


def configure(depth,tuned):
    assert BANDS==4 and S==1<<35 and 14<=depth<=25
    def adjust(source,before,after):
        if before=='N=13, SHIFT=40':
            assert after=='N=8, SHIFT=40'
            after='N=8, SHIFT=35'
        if tuned and before=='Angle table[M+1];':
            source=ORIGINAL(source,'    int max_depth;', '    int max_depth, z_budget=2;')
            source=ORIGINAL(source,'        assert(std::cin.good());',"""
        assert(std::cin.good());
        I best=I(1)<<62;
        for(int k=2;k<=max_depth;++k) {
            const int r=max_depth-k;
            // Approximate the two axial Taylor costs and the terminal t spread.
            const I cost=ceil_shift(H[1][0],2*k+1)+ceil_shift(H[1][2],2*r+1)
                       +4*(ceil_shift(slope[0][0],k)+ceil_shift(slope[0][1],r));
            if(cost<best) best=cost,z_budget=k;
        }""")
            source=ORIGINAL(source,'const bool vertical=', 'bool vertical=')
            source=ORIGINAL(source,'                I a=vertical ?',"""
                if(i>=z_budget) vertical=true;
                if(j>=max_depth-z_budget) vertical=false;
                I a=vertical ?""")
        return ORIGINAL(source,before,after)
    C.replace_once=adjust
    C.S=S
    C.CASES={i:(nu,DENSITY[i]) for i,nu in OFFSETS.items()}
    C.settings=lambda index,deep=False:(NODES,ANGLES,depth)


def run(work,cases,start,stop,depth,resume=False,sanitize=False,assemble=False,tuned=False):
    configure(depth,tuned)
    begin=perf_counter()
    with TemporaryDirectory() as td:
        exe=Path(td)/'clip'
        C.build(exe,cases[0],sanitize,deep=True)
        for j in range(start,stop):
            for index in cases:
                cache=work/f'parts_{index}_{depth}'
                cache.mkdir(exist_ok=True,parents=True)
                for sign in (-1,1):
                    path=cache/f'part_{j}_{sign}.json'
                    if resume and path.exists():
                        continue
                    row=C.classify(exe,index,work,j,sign,deep=True)
                    if tuned:
                        row['tuned']=True
                    path.write_text(json.dumps(row,separators=(',',':'))+'\n')
                    print(index,j,sign,sum(p['leaves'] for p in row['patches']),
                          round(perf_counter()-begin,2),flush=True)
    if assemble:
        for index in cases:
            cache=work/f'parts_{index}_{depth}'
            rows=[json.loads((cache/f'part_{j}_{sign}.json').read_text())
                  for j in range(stop) for sign in (-1,1)]
            store(OUT/f'area_{index}.jsonl.gz',rows)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--cases',type=int,nargs='+',choices=OFFSETS,default=list(OFFSETS))
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=108)
    p.add_argument('--depth',type=int,default=20)
    p.add_argument('--resume',action='store_true')
    p.add_argument('--sanitize',action='store_true')
    p.add_argument('--assemble',action='store_true')
    p.add_argument('--tuned',action='store_true')
    a=p.parse_args()
    run(a.work,a.cases,a.start,a.stop,a.depth,a.resume,a.sanitize,a.assemble,a.tuned)
