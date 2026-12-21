"""Counter-test of global inclination monotonicity using the Stage 54 proof."""
import argparse
import gzip
from hashlib import sha256
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
OUT = HERE/'results'/'window'
sys.path.insert(0, str(HERE.parent/'stage54'))
import cover, tails, refine, clip, report
from flint import arb, acb
from types import SimpleNamespace

INDEX = -14
POWER = 26
DISK = 5
STOP = 160
original_scene = cover.scene


def band(nu):
    assert nu == INDEX
    s = original_scene(nu)
    s.angle += s.eps * arb(0, arb(2)**(-POWER))
    return s


def complex_disk(f,spec,x0):
    # Uniform majorants on the product of Z,v ellipses and a nu disk.
    s=original_scene(INDEX)
    r=arb(0, arb(2)**(-DISK))
    s.angle=acb(s.angle)+s.eps*acb(r,r)
    return refine.complex_bound(SimpleNamespace(index=INDEX,scene=s),spec,x0)


def center_interpolation(f,spec,x_cover,M,degree):
    # Enclose the three scene changes before taking cap decisions. No
    # differentiation of the indicator and no reuse of the center support.
    center=SimpleNamespace(scene=original_scene(INDEX))
    coeff,errors=refine.G.atlas.interpolation(center,spec,x_cover,M,degree)
    for k,major in enumerate(M):
        errors[k]+=refine.G.up(major/(2**(POWER-DISK)-1))
    return coeff,errors


def setup(index):
    refine.setup(index)
    refine.G.complex_bound=complex_disk
    refine.G.interpolation=center_interpolation


def configure():
    # Separate output ledgers. No writes to any earlier stage.
    for module in (cover, tails, refine, clip, report):
        module.OUT = OUT
        module.scene = band
    refine.CASES[INDEX] = (INDEX, 10**12)


def worker(job):
    configure()
    refine.G.setup=setup
    return refine.G.write_strip(job)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('step',choices=['support','atlas','clip','save','check'])
    p.add_argument('--work',type=Path,default=Path('tmp/cap56'))
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--resume',action='store_true')
    p.add_argument('--replay-support',action='store_true')
    p.add_argument('--check-atlas',action='store_true')
    args = p.parse_args()
    configure()
    if args.step == 'support':
        cover.generate(INDEX,OUT/f'strip_{INDEX}.jsonl.gz')
        print('Outer area',tails.outer(INDEX))
    if args.step == 'atlas':
        jobs = [(INDEX,j,sign,args.work) for j in range(STOP) for sign in (-1,1)
                if not args.resume or not (args.work/str(INDEX)/f'atlas_{j:02d}_{sign}.json.gz').exists()]
        with ProcessPoolExecutor(args.workers) as pool:
            for row in pool.map(worker,jobs):
                print(*row,flush=True)
    if args.step == 'clip':
        clip.run(INDEX,args.work,STOP,False,args.resume)
    if args.step in ('save','check'):
        if args.check_atlas:
            for row in report.A.load(OUT/f'area_{INDEX}.jsonl.gz'):
                j,sign=row['j'],row['sign']
                path=args.work/str(INDEX)/f'atlas_{j:02d}_{sign}.json.gz'
                raw=gzip.decompress(path.read_bytes())
                assert sha256(raw).hexdigest()==row['sha256']
            print('Atlas hashes agree.')
        r = report.summarize(INDEX,args.replay_support)
        r.update(nu_half_width=f'2^-{POWER}', complex_radius=f'2^-{DISK}')
        report.record(OUT/'turnover.json',r,args.step=='check')
        print('f',*map(float,map(arb,r['fraction'])))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    main()
