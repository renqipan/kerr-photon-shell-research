"""Collect the prescribed clipping runs and bind each one to the atlas it used."""
from spin import *
from hashlib import sha256
import argparse


def schedule(index,j):
    if index==53 and j<40:
        return 22,True
    if index==52 and j<24:
        return 23,True
    if index in (51,52,53):
        return (20 if j<80 else 16),j>=40
    return 17,True


def collect(work,index,check=False):
    rows=[]
    for j in range(108):
        depth,tuned=schedule(index,j)
        root=work/'refined' if depth==22 else work
        for sign in (-1,1):
            item=root/f'parts_{index}_{depth}/part_{j}_{sign}.json'
            r=json.loads(item.read_text())
            assert (r['j'],r['sign'],r['index'])==(j,sign,index)
            assert r['depth']==depth and r.get('tuned',False)==tuned
            atlas=root/str(index)/f'atlas_{j:02d}_{sign}.json.gz'
            raw=gzip.decompress(atlas.read_bytes())
            assert sha256(raw).hexdigest()==r['sha256']
            if depth==22:
                assert json.loads(raw)['bernstein']==r['bernstein']

            rows.append(r)
    path=OUT/f'area_{index}.jsonl.gz'
    if check:
        assert list(A.load(path))==rows
    else:
        store(path,rows)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('--cases',type=int,nargs='+',choices=OFFSETS,default=list(OFFSETS))
    p.add_argument('--check',action='store_true')
    args=p.parse_args()
    for index in args.cases:
        collect(args.work,index,args.check)
        print(index,'verified 216 signed atlas digests')
