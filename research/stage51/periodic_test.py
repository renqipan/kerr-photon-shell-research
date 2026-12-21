"""Check the wrapped integer area bound by summing rational image areas."""
from fractions import Fraction as F
from pathlib import Path
import random
import tempfile
import subprocess

from assemble import HERE,Q,config


def cdf(x,a,b):
    if a==0 or b==0:
        return F(max(0,min(x,a+b)),a+b)
    return F(sum(s*max(0,x-t)**2 for s,t in
                 ((1,0),(-1,a),(-1,b),(1,a+b))),2*a*b)


def exact(d,R,a,b,L):
    if R<0:
        return F(0)
    if R*2>=L:
        return F(1)
    if a+b==0:
        return F(d<=R)
    n=(a+b+d+R)//L+2
    total=F(0)
    for j in range(-n,n+1):
        t=a+b+j*L-d
        total+=cdf(t+R,2*a,2*b)-cdf(t-R,2*a,2*b)
    return total


def run(index,folder):
    main=folder/'area.cpp'
    exe=folder/'area'
    main.write_text('#define main test_main\n#include "classify.cpp"\n#undef main\n'
                    'int main(){I d,R,a,b,L; while(std::cin >> d >> R >> a >> b >> L) '
                    'std::cout << fraction(d,R,a,b,L,false) << " " << '
                    'fraction(d,R,a,b,L,true) << "\\n";}\n')
    flags=['-DHIGH'] if index>=51 else []
    subprocess.run(['c++','-O2','-std=c++17','-I',str(HERE),'-ftrapv',
                    '-fsanitize=undefined','-fno-sanitize-recover=all',
                    *flags,str(main),'-o',str(exe)],check=True)
    _,S,_=config(index)
    L=2*int(S*F(31415926,10000000))
    data=[(0,0,0,0,L),(0,-1,0,1,L),(L//2,L//2,1,0,L),
          (0,S,S,S,L),(12,S,1,1,L),(S,S,0,S,L),
          (5,S//2,205*S,2*S,L),(L//2,S,0,246*S,L)]
    rng=random.Random(5012)
    for _ in range(400):
        a=rng.choice((0,1,rng.randrange(S),rng.randrange(110*S)))
        b=rng.choice((0,2,rng.randrange(S),rng.randrange(110*S)))
        data.append((rng.randint(0,L//2),rng.randint(0,L//2),a,b,L))
    text='\n'.join(' '.join(map(str,row)) for row in data)+'\n'
    answers=subprocess.run([str(exe)],input=text,text=True,stdout=subprocess.PIPE,check=True)
    for row,line in zip(data,answers.stdout.splitlines(),strict=True):
        lo,hi=map(int,line.split())
        value=exact(*row)
        assert lo<=value*Q<=hi and hi-lo<=1
    return len(data)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    with tempfile.TemporaryDirectory() as directory:
        print(sum(run(i,Path(directory)) for i in (16,51)), 'exact periodic areas enclosed')
