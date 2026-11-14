"""Reproduce the naive whole-half-period Gauss endpoint-cusp regression.

These are floating convergence diagnostics, explicitly superseded by the
support-regularized integrals in expanded_checks.py.
"""
from expanded_checks import *


def naive(k,n,label,nu,nodes,tnodes,order):
    z,b=gauss(nodes);v,tw=gauss(tnodes);t=(v+1)/2;tw=tw/2
    if label=='critical':coords=12*(z+1);cw=12*b
    else:
        low=max(.08,2*k**(1/3));coords=low*np.exp(np.log(72/low)*(z+1)/2)
        cw=b*np.log(72/low)/2*coords
    c,tt=np.meshgrid(coords,t,indexing='ij');weights=(cw[:,None]*tw).ravel();area=av=0.
    for sign in [-1,1]:
        d=E.event_map(k,n,tt.ravel(),sign,label,c.ravel(),order=order)
        assert np.all(d['Theta']>0) and max(d['w'])<.01
        up,m,K=d['data'][5],d['data'][7],d['data'][8]
        sn,_=E.jacobi_phase(K*(2*tt.ravel()-1),m)
        sine=np.sqrt(1-up*sn*sn)
        beta=np.arccos(np.clip(np.cos(.4)/sine,-1,1))/np.pi
        area+=np.dot(weights,d['weight']);av+=np.dot(weights,d['weight']*beta)
    return area,av


def main():
    rows=[]
    for k,s,label,nu in [(.001,6.,'85',0),(1e-5,1.25,'critical',-.5),(1e-5,4.,'critical',.5),
            (1e-7,2.,'75',0),(1e-7,6.,'critical',0.)]:
        n=round(s/k**(1/3))
        with critical_shift(nu,k):
            coarse=naive(k,n,label,nu,40,20,160);fine=naive(k,n,label,nu,72,48,256)
        rows.append([k,n,label,nu,coarse[0],fine[0],coarse[0]/fine[0]-1,coarse[1],fine[1],coarse[1]/fine[1]-1])
    save('preliminary_naive_cap_refinement.csv',['kappa','n','observer','nu','coarse_area','fine_area','area_relative_change',
        'coarse_average','fine_average','average_relative_change'],rows)
    print('Naive endpoint-cusp audit, maximum average change:',max(abs(r[-1]) for r in rows),flush=True)


if __name__=='__main__':main()
