"""Classify atlas cells and integrate full cells with a Hessian remainder."""
import subprocess
import tempfile
from hashlib import sha256
from itertools import chain
from refine import *
SKY=14
S=1<<40
Q=1<<24


def settings(index,deep=False):
    # number of interpolation nodes, polar lookup size, clipping depth
    if deep:
        assert index in (16,17,18)
        return 16,256,24 if index==16 else 25
    return (16,1536,19) if index>0 else (13,384,17)


def replace_once(src,before,after):
    assert src.count(before)==1
    return src.replace(before,after)


def build(exe,index,sanitize=False,deep=False):
    N,M,_=settings(index,deep)
    if deep:
        N=8
    src=(G.HERE/'classify.cpp').read_text()
    src=replace_once(src,'N=13, SHIFT=40',f'N={N}, SHIFT=40')
    src=replace_once(src,'M=384',f'M={M}')
    src=replace_once(src,'SKY_DEPTH=12',f'SKY_DEPTH={SKY}')
    src=replace_once(src,'H[2][3]','H[3][3]')
    src=replace_once(src,'if(m<2) {','{')
    src=replace_once(src,'for(I k=i-1;', 'if(m==2) continue;\n                    for(I k=i-1;')
    src=replace_once(src,'    W skylo=0, skyhi=0;', '''    // Entirely included rectangles have zero integral of the linear part.
    I density_error(bool full,int i,int j) const {
        if(!full) return radius(2,i,j);
        return min(radius(2,i,j),err[2]+EVAL+ceil_shift(H[2][0],2*i+1)
                   +ceil_shift(H[2][1],i+j)+ceil_shift(H[2][2],2*j+1));
    }
    W skylo=0, skyhi=0;''')
    assert src.count('dr=radius(2,i,j)')==2
    src=src.replace('dr=radius(2,i,j)','dr=density_error(low==Q,i,j)')
    terminal=(HERE/'terminal.inc').read_text()
    src=replace_once(src,'    void visit(',terminal+'    void visit(')
    begin=src.index('        const I left=')
    end=src.index('        if(bmax<0)',begin)
    src=src[:begin]+"""        const auto L=terminal(lo);
        const auto R=terminal(hi);
        const I bmin=min(L[2],R[2]);
        const I bmax=lo<=S/2 && S/2<=hi ? table[M/2][3] : max(L[3],R[3]);
"""+src[end:]
    if deep:
        src=replace_once(src,'Angle table[M+1];','Angle tables[4][M+1]; Angle *table=tables[0];')
        src=replace_once(src,'for(auto& row:table)','for(auto& band:tables) for(auto& row:band)')
        src=replace_once(src,'p.visit(0,0,0,0);', '''
        for(int k=0;k<4;++k) {
            p.table=p.tables[k];
            p.visit((2*k-3)*(S/4),0,2,0);
        }''')
        src=replace_once(src,'2*p.leaves-1','2*p.leaves-4')
        src=replace_once(src,'max_depth<=22','max_depth<=25')
        src=replace_once(src,'k<=45','k<=51')
    source=exe.with_suffix('.cpp')
    source.write_text(src)
    flags=['-O2','-fsanitize=undefined','-fno-sanitize-recover=all'] if sanitize else ['-O3']
    subprocess.run(['c++','-std=c++17','-ftrapv',*flags,str(source),'-o',str(exe)],check=True)


def classify(exe,index,work,j,sign,deep=False):
    ctx.prec=200
    N,M,depth=settings(index,deep)
    D=CASES[index][1]
    raw=gzip.decompress((work/str(index)/f'atlas_{j:02d}_{sign}.json.gz').read_bytes())
    data=json.loads(raw)
    assert data['case']==index and data['Z']==[j/8,(j+1)/8] and data['sign']==sign
    assert data['degree']==N and data['scale']==S and data['density_scale']==D
    assert data['angular']==M and data['patches']
    bands=4 if deep else 1
    assert data.get('bands',1)==bands
    pi=data['pi']
    assert pi==[int((S*arb.pi()).lower().floor().fmpz()),
                int((S*arb.pi()).upper().ceil().fmpz())]
    payload=[str(len(data['patches']))]
    for p in data['patches']:
        assert len(p['coeff'])==len(p['errors'])==3
        assert all(len(c)==N*N for c in p['coeff'])
        assert len(p['angles'])==(M+1)*bands and all(len(t)==4 for t in p['angles'])
        if deep:
            # Project the already certified degree-15 interpolant onto degree 7.
            # |T_i|<=1 gives a uniform l1 charge for all removed coefficients.
            for k,c in enumerate(p['coeff']):
                small=[x for i,x in enumerate(c) if i//N<8 and i%N<8]
                assert len(small)==64
                p['errors'][k]+=sum(map(abs,c))-sum(map(abs,small))
                p['coeff'][k]=small
        values=list(chain([depth],pi,p['errors'],*p['coeff'],*p['angles']))
        assert all(type(v)==int and abs(v)<(1<<60) for v in values)
        payload.append(' '.join(map(str,values)))
    result=subprocess.run([str(exe)],input='\n'.join(payload)+'\n',
                          stdout=subprocess.PIPE,text=True,check=True)
    pieces=[]
    for p,line in zip(data['patches'],result.stdout.splitlines(),strict=True):
        l,h,leaves,partial,wide,a,b=map(int,line.split())
        assert 0<=l<=h and 0<=a<=b and 0<=wide<=partial<=leaves
        z,dz,v,dv,shear=map(arb,p['coordinates'])
        assert dz>0 and dv>0 and arb(p['factor']).overlaps(dz*dv/D)
        pieces.append(dict(coordinates=p['coordinates'],factor=p['factor'],
                           cap=[l,h],sky=[a,b],leaves=leaves,partial=partial,wide=wide,
                           errors=p['errors']))
    return dict(index=index,j=j,sign=sign,depth=depth,patches=pieces,sha256=sha256(raw).hexdigest())


def run(index,work,stop,sanitize,resume,deep=False):
    start=perf_counter()
    mode='deep_' if deep else ''
    target=work/f'{mode}parts_{index}'
    target.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory() as td:
        exe=Path(td)/'clip'
        build(exe,index,sanitize,deep)
        for j in range(stop):
            for sign in [-1,1]:
                path=target/f'{j}_{sign}.json'
                if resume and path.exists():
                    continue
                r=classify(exe,index,work,j,sign,deep)
                path.write_text(json.dumps(r,separators=(',',':'))+'\n')
            if j%8==0:
                print(index,j,round(perf_counter()-start,2),flush=True)
    ledger=OUT/f'area_{index}.jsonl.gz'
    with gzip.GzipFile(ledger,'wb',mtime=0) as f:
        for j in range(stop):
            for sign in [-1,1]:
                f.write((target/f'{j}_{sign}.json').read_bytes())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--cases',type=int,nargs='+',choices=CASES,required=True)
    p.add_argument('--stop',type=int)
    p.add_argument('--sanitize',action='store_true')
    p.add_argument('--resume',action='store_true')
    p.add_argument('--deep',action='store_true')
    args=p.parse_args()
    for index in args.cases:
        run(index,args.work,args.stop or (96 if index>0 else 160),args.sanitize,args.resume,args.deep)
