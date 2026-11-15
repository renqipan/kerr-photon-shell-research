"""Test the source-phase denominator on actual complementary event roots.

No phase sign is assumed. A negative sign is a valid research outcome.
This is distinct from a complete complement integration certificate.
"""
from stage15_common import *
from flint import ctx
from scipy.optimize import brentq
import direct_radial_jets as radial
from interval_jets import S,jet
from bv_kernel import angular
from angular_partials import Pi

def phase_derivative(k0,x0,w0,angle,n,sign,tbox):
    ctx.cap=3
    k=jet(k0);x=jet(x0);w=jet(w0)*S([0,1],prec=3).exp()
    radial.MAPPING='sinh'
    lam,phir=radial.integrate(k,x,w,True,1)
    a,l,q,up,um,m,K,T,qm,th=angular(k,x,w,angle)
    q0=qm[0] if sign<0 else 1-qm[0]
    target=T[0]*(n+(0 if sign<0 else 1)-arb('.5')+tbox-q0)
    lam=S([lam[0].intersection(target),lam[1],lam[2]],prec=3)
    E=lam/T+(qm if sign<0 else 1-qm)
    t=S([tbox,E[1],E[2]],prec=3)
    phi=jet(B.polar_amplitude(dict(up=up[0],um=um[0],m=m[0],K=K[0]),tbox))
    # Only the first coefficient is used; at t=1/2 phi[0]=0 exactly.
    from angular_partials import F
    residual=F(phi.sin(),m)-K*(2*t-1)
    slope=1/(1-m[0]*phi[0].sin()**2).sqrt()
    phi+=S([0,-residual[1]/slope],prec=3)
    complement=th.sqrt()*angle.sin()/(a*(up*(angle.cos()**2-um)).sqrt())
    initial=Pi(up,jet(1),m)-Pi(-up/(1-up),complement,-m/(1-m))/((1-up)*(1-m).sqrt())
    phase=phir+l/(a*(-um).sqrt())*(2*n*Pi(up,jet(1),m)+Pi(up,phi.sin(),m)+sign*initial)
    if not E[1]<0:raise ValueError('Complement event derivative not negative')
    return dict(Ev=E[1],Phi_v=phase[1],speed=phase[1]/E[1],theta=th[0],ell=l[0])

def root(k,x,angle,n,sign,t):
    target=n+(0 if sign<0 else 1)-arb('.5')+t
    def residual(v):return float((B.event_field(k,x,arb(float(v)).exp(),angle,sign)[0]-target).mid())
    v=brentq(residual,-300,-5,xtol=1e-10)
    lo=arb(float(v-1e-7));hi=arb(float(v+1e-7))
    left=B.event_field(k,x,lo.exp(),angle,sign)[0]-target
    right=B.event_field(k,x,hi.exp(),angle,sign)[0]-target
    if not (left>0 and right<0):raise ValueError('Complement event root endpoint signs not certified')
    w=B.interval(lo.exp().lower(),hi.exp().upper())
    return w,dict(log_low_exact=encode(lo),log_high_exact=encode(hi),left_residual_exact=encode(left),right_residual_exact=encode(right))

def main():
    k=arb('.001');angle=(2*arb(3).sqrt()-3).sqrt().acos();records=[]
    for xx in ['1.9','2.1']:
        x=arb(xx);w,cert=root(k,x,angle,20,-1,arb('.5'))
        fields=phase_derivative(k,x,w,angle,20,-1,arb('.5'))
        record=dict(k_exact=encode(k),x_exact=encode(x),w_exact=encode(w),angle_exact=encode(angle),n=20,sign=-1,t_exact=encode(arb('.5')),
                    root_certificate=cert,fields={key:encode(value) for key,value in fields.items()})
        records.append(record)
        print('complement',xx,{key:str(value) for key,value in fields.items()},flush=True)
    dump(OUT/'complement_phase.json',dict(records=records,scope='Certified endpoint examples, not a full complementary cover or a stationary-point proof.'))

def continuation(parts=64):
    """A complete event-root atlas joining the two opposite speed signs."""
    from types import SimpleNamespace
    from practical_slopes import jacobian
    k=arb('.001');angle=(2*arb(3).sqrt()-3).sqrt().acos();eps=(k.log()*2/3).exp()
    scene=SimpleNamespace(k=k,eps=eps,angle=angle,fold=False)
    grid=[arb('1.9')+arb('.2')*j/parts for j in range(parts+1)]
    proposals={}
    def v_at(x):
        key=str(x.mid())
        if key not in proposals:
            proposals[key]=brentq(lambda v:float((B.event_field(k,x.mid(),arb(float(v)).exp(),angle,-1)[0]-20).mid()),-70,-30,xtol=1e-10)
        return proposals[key]
    boxes=[]
    for j,(a,b) in enumerate(zip(grid[:-1],grid[1:])):
        x=B.interval(a.lower(),b.upper());vl=min(v_at(a),v_at(b));vh=max(v_at(a),v_at(b))
        radius=.15
        for attempt in range(6):
            lo=arb(float(vl-radius));hi=arb(float(vh+radius))
            left=B.event_field(k,x,lo.exp(),angle,-1)[0]-20
            right=B.event_field(k,x,hi.exp(),angle,-1)[0]-20
            if left>0 and right<0:break
            radius*=2
        else:raise ValueError('Uniform continuation endpoint signs failed')
        w=B.interval(lo.exp().lower(),hi.exp().upper());u=(x/eps).log()
        mw,M,xx,Mv=jacobian(scene,u,w,float(x.mid()),-1)
        ad=B.angular(k,xx,w,angle)
        if not (ad['theta']>0 and ad['q']>0 and ad['l']<0 and ad['up']<1):
            raise ValueError('Complement continuation branch is not regular')
        density=B.screen_density(k,xx,w,angle)/2
        if not density>0:raise ValueError('Complement screen density not positive')
        boxes.append(dict(index=j,x_exact=encode(x),w_exact=encode(w),log_low_exact=encode(lo),log_high_exact=encode(hi),
            left_residual_exact=encode(left),right_residual_exact=encode(right),negative_Ev_lower_exact=encode(mw),
            theta_exact=encode(ad['theta']),ell_exact=encode(ad['l']),up_exact=encode(ad['up']),
            screen_density_exact=encode(density)))
    junctions=[]
    for j in range(1,parts):
        lo=max(decode(boxes[j-1]['log_low_exact']),decode(boxes[j]['log_low_exact']))
        hi=min(decode(boxes[j-1]['log_high_exact']),decode(boxes[j]['log_high_exact']))
        if not lo<hi:raise ValueError('Adjacent continuation root bands do not overlap')
        left=B.event_field(k,grid[j],lo.exp(),angle,-1)[0]-20
        right=B.event_field(k,grid[j],hi.exp(),angle,-1)[0]-20
        if not (left>0 and right<0):raise ValueError('Adjacent root charts cannot be glued')
        junctions.append(dict(index=j,x_exact=encode(grid[j]),log_low_exact=encode(lo),log_high_exact=encode(hi),
                              left_residual_exact=encode(left),right_residual_exact=encode(right)))
    endpoint=load(OUT/'complement_phase.json')
    assert decode(endpoint['records'][0]['fields']['speed'])>0
    assert decode(endpoint['records'][1]['fields']['speed'])<0
    result=dict(all_passed=True,parts=parts,boxes=boxes,junctions=junctions,
        event_target='20',kappa='.001',n=20,sign=-1,t='.5',x_low='1.9',x_high='2.1',
        endpoint_sha256=digest(OUT/'complement_phase.json'),
        conclusion='A continuous analytic midpoint event branch joins opposite source-phase speed signs; at least one complementary stationary point exists. See methods.md for the BV obstruction and its scope.')
    dump(OUT/'complement_continuation.json',result)
    print('complement continuation certified',parts,'boxes',flush=True)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--continuation',action='store_true');parser.add_argument('--parts',type=int,default=64)
    args=parser.parse_args()
    if args.continuation:continuation(args.parts)
    else:main()
