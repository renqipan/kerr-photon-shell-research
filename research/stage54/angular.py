"""Sharpen the terminal curves on four equal label subintervals."""
from refine import *
BANDS=4
STEPS=256
original=B.angular_base


def angular_base(k,x,w,clip_physical=False):
    ad=original(k,x,w,clip_physical)
    a,l,q=ad['a'],ad['l'],ad['q']
    assert a>0 and l>0 and q>0
    def U(qp,lp):
        b=qp+lp*lp-a*a
        return 2*qp/(b+(b*b+4*a*a*qp).sqrt())
    u=B.interval(U(q.lower(),l.upper()),U(q.upper(),l.lower()))
    assert 0<u<1
    u=ad['up'].intersection(u)
    ad['up']=u
    ad['m']=m=ad['m'].intersection(u/ad['um'])
    ad['K']=B.RF_real(0,1-m,1)
    return ad


def subdivide(f,spec,x):
    zc,dz,vc,dv,shear,sign=spec
    s=f.scene
    rows=[]
    B.angular_base=angular_base
    try:
        for j in range(BANDS):
            shift=dz*(2*j+1-BANDS)/BANDS
            Z,V=zc+shift,vc+shift*shear
            zbox=B.interval(Z-dz/BANDS,Z+dz/BANDS)
            pbox=(V+arb(0,(abs(shear)*dz/BANDS+dv).upper())).exp()
            slope=G.fold_slope(s.k,s.angle,pbox,x).lower()
            assert slope>0
            x0=x.mid()
            for _ in range(2):
                x0=(x0-G.fold_residual(s.k,s.angle,s.eps,Z,V.exp(),x0)/
                    G.fold_slope(s.k,s.angle,V.exp(),x0)).mid()
            if not x.contains(x0):
                x0=x.mid()
            r=(abs(G.fold_residual(s.k,s.angle,s.eps,zbox,pbox,x0)).upper()/slope).upper()
            xx=x.intersection(x0+arb(0,r))
            rows.extend(G.atlas.terminal(f,(Z,dz/BANDS,V,dv,shear,sign),xx))
    finally:
        B.angular_base=original
    return rows


def retable(job):
    index,j,sign,work=job
    setup(index)
    G.terminal=subdivide
    G.interpolation=lambda *args: ([],[])
    G.ANGULAR=G.atlas.ANGULAR=STEPS
    row=label((j/8,(j+1)/8,sign))
    source=work/str(index)/f'atlas_{j:02d}_{sign}.json.gz'
    raw=gzip.decompress(source.read_bytes())
    old=json.loads(raw)
    assert old['case']==index and old['sign']==sign and old['Z']==row['Z']
    for p,q in zip(row['patches'],old['patches'],strict=True):
        for k in ['coordinates','factor','majors']:
            assert p[k]==q[k]
        q['angles']=p['angles']
    old['angular']=STEPS
    old['bands']=BANDS
    old['source_sha256']=A.sha256(raw).hexdigest()
    dest=work/'sharp'/str(index)/source.name
    dest.parent.mkdir(exist_ok=True,parents=True)
    packed=json.dumps(old,separators=(',',':')).encode()
    tmp=dest.with_suffix('.tmp')
    tmp.write_bytes(gzip.compress(packed,compresslevel=2,mtime=0))
    tmp.replace(dest)
    return index,j,sign,len(row['patches'])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--cases',type=int,nargs='+',choices=(16,17,18),required=True)
    p.add_argument('--start',type=int,default=0)
    p.add_argument('--stop',type=int,default=96)
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--resume',action='store_true')
    args=p.parse_args()
    jobs=[(index,j,sign,args.work) for j in range(args.start,args.stop)
          for index in args.cases for sign in (-1,1)
          if not args.resume or not (args.work/'sharp'/str(index)/f'atlas_{j:02d}_{sign}.json.gz').exists()]
    start=perf_counter()
    with ProcessPoolExecutor(args.workers) as pool:
        for row in pool.map(retable,jobs):
            print(*row,round(perf_counter()-start,2),flush=True)
