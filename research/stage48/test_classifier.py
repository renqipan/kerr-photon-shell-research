"""Exact synthetic checks of the C++ classifier against rational clipping."""
from fractions import Fraction as F
from pathlib import Path
import random
import subprocess
from tempfile import TemporaryDirectory

from certificate import DEGREE, S, Q, HERE, ANGULAR, arb, ctx, encode
from atlas import down, up


def cdf(x, a, b):
    """Area of the clipped unit square by inclusion and exclusion."""
    if a==b==0:
        return F(x>=0)
    if min(a,b)==0:
        return min(F(1),max(F(0),x/(a+b)))
    return sum(sign*max(F(0),x-cut)**2 for cut,sign in
               [(0,1),(a,-1),(b,-1),(a+b,1)])/(2*a*b)


def affine(a,b,d,periods):
    # Here a,b,d are exact dyadics in radians. Wrap the center by a
    # supplied integer multiple of true 2*pi, charging the coefficient error.
    C = [[0]*(DEGREE**2) for _ in range(3)]
    C[0][0] = S//2
    C[2][0] = S
    C[1][DEGREE],C[1][1] = int(a*S),int(b*S)
    C[1][0] = down(2*periods*arb.pi())+int(d*S)
    r=F(1,4)
    angles = [[0,0,S//4,S//4]]*(ANGULAR+1)
    middle = abs(a)+abs(b)-d
    if a==b==0:
        exact = F(abs(d)<=r)
    else:
        exact = (cdf(middle+r,2*abs(a),2*abs(b))
                 -cdf(middle-r,2*abs(a),2*abs(b)))
    return dict(coeff=C,angles=angles,errors=[0,1,0]),exact


def test():
    ctx.prec=128
    pi = [down(arb.pi()),up(arb.pi())]
    rng = random.Random(7301)
    cases=[(0,0,0,0),(0,0,1,0),(1,0,0,254),(-1,-1,0,-121)]
    cases.extend((*[F(rng.randrange(-64,65),64) for _ in range(3)],
                  rng.randrange(-1024,1025)) for _ in range(100))
    jobs = []
    for args in cases:
        data,exact=affine(*args)
        for depth in (0,5,10):
            jobs.append((encode(data,depth,pi),exact,depth))
    negative,_ = affine(0,0,0,0)
    negative["angles"] = [[0,0,0,-S]]*(ANGULAR+1)
    jobs.append((encode(negative,0,pi),0,0))
    payload = str(len(jobs))+"\n"+"\n".join(j[0] for j in jobs)+"\n"
    with TemporaryDirectory() as folder:
        exe = Path(folder)/"classifier"
        subprocess.run(["c++","-std=c++17","-O3","-ftrapv",str(HERE/"classify.cpp"),
                        "-o",str(exe)],check=True)
        result=subprocess.run([str(exe)],input=payload,text=True,
                              stdout=subprocess.PIPE,check=True)
    for row,(_,exact,depth) in zip(result.stdout.splitlines(),jobs,strict=True):
        lo,hi,*_=map(int,row.split())
        scale=Q*S*(1<<depth)
        assert lo<=exact*scale<=hi
        assert (hi-lo)*10**6<scale
    print(f"Enclosed {len(jobs)} synthetic clipped areas.")


if __name__=="__main__":
    test()
