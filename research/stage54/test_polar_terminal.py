"""Check terminal.inc with negative elliptic parameters and direct incomplete Pi."""
from pathlib import Path
import random
import subprocess
import tempfile

from flint import acb, arb, ctx
from clip import HERE, S, settings


def lower(value):
    return int((value*S).lower().floor().fmpz())


def upper(value):
    return int((value*S).upper().ceil().fmpz())


class Reference:
    """Real normalized longitude, using a unit coefficient in front of Pi."""
    def __init__(self,V):
        self.V=arb(V)
        self.m=-self.V/7
        self.K=acb(self.m).elliptic_k().real
        self.inverse_bound=(1-self.m).sqrt()
        self.cosine=arb('.4').cos()
        assert 0<self.V<1 and self.m<0
        assert self.V/(1+self.inverse_bound)>arb('.4').sin()**2

    def sample(self,t):
        arg=self.K*(2*arb(t)/S-1)
        chi=arg.mid()
        # Only the last residual and the real inverse derivative certify chi.
        for _ in range(4):
            value=acb.elliptic_f(chi,self.m).real
            chi=(chi+(arg-value)*(1-self.m*chi.sin()**2).sqrt()).mid()
        r=(abs(acb.elliptic_f(chi,self.m).real-arg)*self.inverse_bound).upper()
        chi+=arb(0,r)
        phase=acb.elliptic_pi_inc(self.V,chi,self.m).real
        assert r<arb('1e-38') and abs(chi)<arb.pi()/2 and phase.is_finite()
        latitude=(1-self.V*chi.sin()**2).sqrt()
        assert latitude>self.cosine or latitude<self.cosine
        beta=(self.cosine/latitude).acos() if latitude>self.cosine else None
        return phase,beta

    def boundary_proposal(self):
        # Visibility at this dyadic proposal is checked separately for each V.
        chi=(arb('.4').sin()/self.V.sqrt()).asin()
        return lower((1+acb.elliptic_f(chi,self.m).real/self.K)/2)


def node(t,curves):
    phases,apertures=zip(*(c.sample(t) for c in curves))
    return (min(map(lower,phases)),max(map(upper,phases)),
            min(lower(b) if b is not None else 0 for b in apertures),
            max(upper(b) if b is not None else -1 for b in apertures))


def build(directory,M):
    src=directory/'polar.cpp'
    exe=directory/'polar'
    src.write_text('''#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
using std::min;
using std::max;
using I=std::int64_t;
using W=__int128_t;
using Angle=std::array<I,4>;
I absolute(I x){return x<0 ? -x : x;}
''' + f'constexpr I M={M}, S={S};\n' + '''
struct Patch {
    Angle table[M+1];
''' + (HERE/'terminal.inc').read_text() + '''
};
int main(){
    Patch patch;
    for(auto& row:patch.table) for(I& x:row) std::cin>>x;
    assert(std::cin.good());
    I t;
    while(std::cin>>t){
        for(I x:patch.terminal(t)) std::cout<<x<<" ";
        std::cout<<"\\n";
    }
}
''')
    subprocess.run(['c++','-std=c++17','-O2','-fsanitize=undefined',
                    '-fno-sanitize-recover=all','-ftrapv',str(src),'-o',str(exe)],check=True)
    return exe


def run(M):
    rng=random.Random(54)
    ts=[S//4,S//2,3*S//4,S//2-1,S//2+1,S//4+1,3*S//4-1]
    ts.extend(rng.randint(S//4,3*S//4) for _ in range(512))
    edge=Reference('.53025').boundary_proposal()
    ts.extend((edge,S-edge))
    checks=0
    with tempfile.TemporaryDirectory() as folder:
        exe=build(Path(folder),M)
        for values in [('.45',),('.721',),('.53','.5305')]:
            curves=list(map(Reference,values))
            table=[node(arb(S)/4+arb(i)*S/(2*M),curves) for i in range(M+1)]
            buf=' '.join(str(v) for row in table for v in row)+'\n'+'\n'.join(map(str,ts))+'\n'
            proc=subprocess.run([str(exe)],input=buf,text=True,stdout=subprocess.PIPE,check=True)
            for t,line in zip(ts,proc.stdout.splitlines(),strict=True):
                l,h,lo,hi=map(int,line.split())
                seen=0
                for c in curves:
                    phase,beta=c.sample(t)
                    assert l<=lower(phase) and upper(phase)<=h
                    if beta is None:
                        assert lo==0
                    else:
                        seen+=1
                        assert 0<=lo<=lower(beta) and upper(beta)<=hi
                    checks+=1
                if len(curves)==2 and t in (edge,S-edge):
                    assert seen==1 and lo==0 and hi>0
                if t in (S//4,3*S//4):
                    assert seen==0 and hi<0
    return checks


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ctx.prec=160
    for M in (settings(16,True)[1],settings(-16)[1],settings(16)[1]):
        print('M',M,'negative-m reference checks',run(M),flush=True)
