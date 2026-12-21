"""Enclose both onset probabilities, including quadrature of the signed formula."""
import argparse
import json
from flint import arb, acb, ctx

from edge_jets import ROOT,hull


class Onset:
    def __init__(self,row):
        self.g,self.A,self.tau,self.delta,self.eps,self.B,self.I = (
            arb(row[k]) for k in ('gamma_e','A','tau_e','delta','epsilon','B_t','I_e'))
        self.error=arb(row['physical_signed_upper']).upper()
        self.D=4*arb(3).sqrt()
        self.m=(self.D/2-3)/self.D
        self.K=acb(self.m).elliptic_k().real
        self.E=acb(self.m).elliptic_e().real
        self.H=2*self.K*self.m*self.D.sqrt()
        self.norm=self.g/(2*self.g.sinh())
        self.scale=self.A/self.tau
        assert self.H/self.tau < arb('.001')

    def primitive(self,u):
        # The real inverse of F is 1-Lipschitz. Newton gives only a proposal.
        v=u-round(float(u.mid()))
        arg=2*self.K*v
        amp=(arb.pi()*v).mid()
        for _ in range(3):
            f=acb.elliptic_f(acb(amp),acb(self.m)).real
            amp=(amp+(arg-f)*(1-self.m*amp.sin()**2).sqrt()).mid()
        err=abs(acb.elliptic_f(acb(amp),acb(self.m)).real-arg).upper()
        assert err < arb('1e-15'),(u,err)
        chi=amp+arb(0,err)
        val=acb.elliptic_e_inc(acb(chi),acb(self.m)).real
        P=self.D.sqrt()*(val-2*self.E*v)
        derivative=2*self.K*self.D.sqrt()*(1-self.m*chi.sin()**2-self.E/self.K)
        assert P.is_finite() and derivative.is_finite()
        return P,derivative

    def kernel(self,sign,u,r,ds=None):
        g=self.g
        p=self.norm*(-g*u).exp()
        rootpi=arb.pi().sqrt()
        root=r.nonnegative_part().sqrt()
        decay=(-r).exp()
        G=root.erf()
        C=decay*root/rootpi*(arb(1)/8+3*r/4)
        e=sign*self.eps/rootpi
        w=self.A*self.delta/2
        v=(1-w*u)*G+self.delta*C+e*(2-3*decay)
        if ds is None:
            return p*v
        slope=decay/root/rootpi
        corr=arb(1)/16+r-3*r*r/4
        return p*(-g*v-w*G+ds*(slope*(1-w*u+self.delta*corr)+3*e*decay))

    def panel(self,y,side,left,right):
        mid=(left+right)/2
        width=right-left
        u=hull(left,right)
        P,Pd=self.primitive(mid)
        r=y+self.A*mid+self.scale*P
        dr=self.A+self.scale*(Pd+arb(0,(self.K*self.H*width).upper()))
        assert dr>0
        rbox=r+arb(0,(dr*width/2).upper())
        assert width>0
        if not rbox>0:
            # The panel is on the nonnegative side of the exact root.
            return width*self.kernel(side,u,rbox.nonnegative_part())
        deriv=self.kernel(side,u,rbox,dr)
        value=self.kernel(side,mid,r)
        return width*value+arb(0,(width**2*deriv.rad()/4).upper())

    def estimate(self,eight,bins):
        if eight:
            y=(8-self.I)/self.B
            b=(-y/self.A).mid()
            for _ in range(9):
                b=(-y/self.A-self.primitive(b)[0]/self.tau).mid()
            d=abs(b+y/self.A+self.primitive(b)[0]/self.tau)/(1-self.H/self.tau)
            root=b+arb(0,d.upper())
            assert -1<root<0 and d<arb('1e-17')
            pieces=[(-1,root,arb(0)),(1,arb(0),arb(1))]
        else:
            y,root=arb(0),arb(0)
            pieces=[(1,arb(0),arb(1))]
        val=arb(0)
        for side,l,r in pieces:
            points=[l+(r-l)*(arb(i)/bins)**2 for i in range(bins+1)]
            for left,right in zip(points,points[1:]):
                val+=self.panel(y,side,left,right)
        assert val.rad()<self.error/10
        enclosed=val+arb(0,self.error)
        assert 0<enclosed<1
        return dict(y=str(y),phase_root=str(root),signed=str(val),
                    quad_radius=str(val.rad()),physical_lower=str(enclosed.lower()),
                    physical_upper=str(enclosed.upper()))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bins',type=int,default=4096)
    parser.add_argument('--output',type=str,default=str(ROOT/'results/onsets.json'))
    args=parser.parse_args()
    ctx.prec=192
    out=[]
    for row in json.loads((ROOT/'results/remainders.json').read_text())['rows']:
        f=Onset(row)
        entry={'n':row['n']}
        for key in ('finite','eight'):
            data=f.estimate(key=='eight',args.bins)
            print(row['n'],key,*(float(arb(data[k])) for k in
                ('physical_lower','physical_upper','quad_radius')),flush=True)
            entry[key]=data
        out.append(entry)
    with open(args.output,'w') as fp:
        json.dump(dict(arithmetic='Arb 192 bits',bins_per_piece=args.bins,rows=out),fp,indent=2)
        fp.write('\n')
