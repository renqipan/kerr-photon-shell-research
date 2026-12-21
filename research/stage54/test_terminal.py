"""Exercise the integer terminal enclosures against exact m=0 reference functions."""
import random
from clip import *


def run(M):
    ctx.prec=160
    # m=0 in the Jacobi functions. A continuous parameter V remains.
    # The longitude primitive is Pi(V;chi|0) with unit prefactor.
    def reference(V,t):
        chi=arb.pi()*(arb(t)/S-arb('.5'))
        theta=chi.sin()**2
        scale=(1-V).sqrt()
        phase=(scale*chi.tan()).atan()/scale
        latitude=(1-V*theta).sqrt()
        c=arb('.4').cos()
        beta=(c/latitude).acos() if latitude>c else None
        return phase,beta

    def lower(x):
        return int((x*S).lower().floor().fmpz())
    def upper(x):
        return int((x*S).upper().ceil().fmpz())
    def node(i,values):
        data=[reference(v,arb(S)/4+arb(i)*S/(2*M)) for v in values]
        phases,apertures=zip(*data)
        l=min(lower(x) for x in phases)
        h=max(upper(x) for x in phases)
        bottom=min(lower(x) if x is not None else 0 for x in apertures)
        top=max(upper(x) if x is not None else -1 for x in apertures)
        return (l,h,bottom,top)

    with tempfile.TemporaryDirectory() as td:
        cpp=Path(td)/'test.cpp'
        cpp.write_text('''#include <algorithm>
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
    Patch p;
    for(auto& row:p.table) for(I& x:row) std::cin>>x;
    I t;
    while(std::cin>>t){
        for(I x:p.terminal(t))std::cout<<x<<" ";
        std::cout<<"\\n";
    }
}
''')
        exe=Path(td)/'test'
        subprocess.run(['c++','-std=c++17','-O2','-fsanitize=undefined','-fno-sanitize-recover=all',
                        '-ftrapv',str(cpp),'-o',str(exe)],check=True)
        rng=random.Random(54)
        ts=[S//4,S//2,3*S//4,S//2-1,S//2+1,S//4+1,3*S//4-1]
        ts.extend(rng.randint(S//4,3*S//4) for _ in range(512))
        count=0
        for values in [('0.45',),('0.721',),('0.53','0.5305')]:
            values=list(map(arb,values))
            table=[node(i,values) for i in range(M+1)]
            buf=' '.join(str(v) for row in table for v in row)+'\n'+'\n'.join(map(str,ts))+'\n'
            result=subprocess.run([str(exe)],input=buf,text=True,stdout=subprocess.PIPE,check=True)
            for t,line in zip(ts,result.stdout.splitlines(),strict=True):
                l,h,lo,hi=map(int,line.split())
                for V in values:
                    phase,beta=reference(V,t)
                    assert l<=lower(phase) and upper(phase)<=h
                    if beta is None:
                        assert lo==0
                    else:
                        assert lo<=lower(beta) and upper(beta)<=hi
                    count+=1
        return count


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for M in (256,384,1536):
        print(M,run(M))
