"""Build an order support atlas or extend the Stage 51 atlases at s=2."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import argparse
from cover import *
sys.path.insert(0,str(HERE.parent/"stage51"))
import assemble as A
from types import SimpleNamespace

# Integer labels here match the newly proved offsets. Positive IDs refer to Stage 11.
CASES={-16:(-16,10**13),-8:(-8,10**11),16:(-.5,10**8),17:(0,10**8),18:(.5,10**8)}
G.CASES[17]=('.001',20,'0')
old_geo=G.geometry
base_setup=G.setup
def refine_bound(panels=48):
    # The radial interval is parameterized by a common real integration variable.
    # Refine only these intervals if the tiny-width quotient needs more panels.
    import inspect
    src=inspect.getsource(G.kernel.complex_bound)
    assert src.count('range(24)')==1 and src.count('/24')==4
    env=dict(vars(G.kernel))
    exec(src.replace('range(24)',f'range({panels})').replace('/24',f'/{panels}'),env)
    return env['complex_bound']


def complex_bound(*args):
    try:
        result=G.kernel.complex_bound(*args)
    except ValueError as e:
        if 'complex radial quotient crosses' not in str(e):
            raise
        result=refine_bound()(*args)
    # A finite but very loose quotient bound would dominate the clipped area.
    # Keep the ordinary subdivision rule for majorants beyond the Atlas limit.
    if args[0].index<0 and 23592<result[0][1]<10**7:
        result=refine_bound(96)(*args)
    return result


@lru_cache(maxsize=4)
def geometry(index):
    if index>0:
        return old_geo(index)
    nu,D=CASES[index]
    path=OUT/f'strip_{nu}.jsonl.gz'
    rows={(r['j'],r['sign']):r for r in A.load(path)}
    return SimpleNamespace(scene=scene(nu),bins=BINS,strips=rows,index=index)


def setup(index):
    G.geometry=geometry
    base_setup(index)
    G.DENSITY_SCALE=G.kernel.DENSITY_SCALE=CASES[index][1]
    if index>0:
        G.DEGREE=16
        G.ANGULAR=G.atlas.ANGULAR=1536
    G.complex_bound=complex_bound
    G.label_strip=label


def label(job):
    f=G.F
    a,b,sign=job
    Zc=arb((a+b)/2)
    s=f.scene
    n0,n1=int(a*BINS/24),int(np.ceil(b*BINS/24))
    slabs=[]
    for j in range(n0,n1):
        row=f.strips[j,sign]
        zl,zh=[arb(float.fromhex(row[k+'_hex'])) for k in ('low','high')]
        if f.index>0:
            assert row['status']=='certified'
            l,h=arb(row['lower_width']).lower(),arb(row['upper_width']).upper()
        else:
            l,h=[arb(float.fromhex(row[k+'_hex'])) for k in ('lower','upper')]
        assert 0<l<h<arb('.01')
        assert zl==arb(24*j/BINS) and zh==arb(24*(j+1)/BINS)
        x=arb(row['x_box'])
        c0,c1,c2,c3,_=B.coefficients(s.k,x,B.interval(l,h))
        # On p>=0, R has a unique positive zero and R_w<0 for all w in [l,h].
        assert c0<0 and c1<0 and c2>0 and c3>0
        assert 4*(1+x)**arb('1.5')*x*(1-(s.k/x)**2)>2*h*(1+s.k*s.k)
        pl=B.outer_data(s.k,x,l)[0].lower()
        ph=B.outer_data(s.k,x,h)[0].upper()
        assert 0<pl<ph
        slabs.append((B.interval(zl,zh),pl.log(),ph.log(),x))
    assert slabs[0][0].contains(arb(a)) and slabs[-1][0].contains(arb(b))
    def center(slab):
        Z,l,h,_=slab
        return Z.mid(),(l+h)/2
    z1,v1=center(slabs[0])
    z2,v2=center(slabs[-1])
    shear=((v2-v1)/(z2-z1)).mid()
    vl=min((l-shear*(Z-Zc)).lower() for Z,l,h,x in slabs)
    vh=max((h-shear*(Z-Zc)).upper() for Z,l,h,x in slabs)
    xx=slabs[0][3]
    for _,_,_,x in slabs[1:]:
        xx=xx.union(x)
    parts=max(1,int(float(vh-vl)*6)+1)
    patches=[]
    for j in range(parts):
        patches.extend(G.make_patch(arb(a),arb(b),vl+(vh-vl)*j/parts,
                                   vl+(vh-vl)*(j+1)/parts,shear,sign,xx.mid(),xx))
    return dict(Z=[a,b],sign=sign,patches=patches)


def worker(job):
    G.setup=setup
    return G.write_strip(job)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--cases',type=int,nargs='+',choices=CASES,required=True)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=160)
    p.add_argument('--workers',type=int,default=3)
    p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    jobs=[(index,j,sign,args.work) for j in range(args.start,args.stop)
          for index in args.cases for sign in (-1,1)
          if not args.resume or not (args.work/str(index)/f'atlas_{j:02d}_{sign}.json.gz').exists()]
    start=perf_counter()
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(worker,jobs):
            print(*row,round(perf_counter()-start,2),flush=True)
