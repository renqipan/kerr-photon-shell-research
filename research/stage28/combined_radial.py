"""Differentiate the clock and the centered azimuth at a fixed radial variable."""
from flint import acb, acb_series as CS
from stage28_common import B, arb
from direct_radial_jets import J, convert
from interval_jets import S, jet


def centered_radial(k,x,w,center):
    """Return directional derivatives of Lambda and Phi_r-center*Lambda."""
    cs=J.coefficients(k,x,w)
    root,A0,B0,C0=J.B.outer_data(k[0],x[0],w[0])
    assert root>0 and A0>0 and B0>0 and C0>0
    residual=jet(0)
    for c in reversed(cs):
        residual=residual*root+c
    rho=S([root,-residual[1]/A0,0],prec=3)
    A=4*rho**3+3*cs[3]*rho**2+2*cs[2]*rho+cs[1]
    BB=6*rho**2+3*cs[3]*rho+cs[2]
    CC=cs[3]+4*rho
    A=S([A0,A[1],0],prec=3)
    BB=S([B0,BB[1],0],prec=3)
    CC=S([C0,CC[1],0],prec=3)
    a,ell,_=J.parameters(k,x,w)
    rr=1+x+rho
    scale=(A0.mid()/B0.mid()).sqrt()
    aa,bb,cc,r0,kk,aa_spin,al=map(convert,[A,BB,CC,rr,k,a,a*ell])
    total=[arb(0),arb(0)]

    def terms(u,poly,radius,spin,spin_ell,kappa):
        clock=2*poly.rsqrt()
        height=spin*(2*radius-spin_ell)/((radius-1-kappa)*(radius-1+kappa))-center
        return clock,clock*height

    for R in (30,10):
        V=(R-rr).sqrt()
        end=(V[0].lower()/scale).atan()
        cache={}
        def derivative_at(s,analytic):
            key=(str(s),analytic)
            if key in cache and cache[key][0].contains(s):
                return cache[key][1]
            tn=(end*s).tan()
            u=scale*tn
            factor=scale*end*(1+tn*tn)
            qq=aa+bb*u*u+cc*u**4+u**6
            if not qq[0].sqrt(analytic=analytic).is_finite():
                return None
            val=[factor*c[1] for c in terms(u,qq,r0+u*u,aa_spin,al,kk)]
            if len(cache)<6000:
                cache[key]=(s,val)
            return val

        slab=B.interval(V[0].lower(),V[0].upper())
        slab_jet=jet(slab)
        q=A+BB*slab**2+CC*slab**4+slab**6
        extra=terms(slab_jet,q,rr+slab**2,a,a*ell,k)
        span=B.interval(0,(V[0].upper()-V[0].lower()).upper())
        for j in range(2):
            def integrand(s,analytic):
                try:
                    values=derivative_at(s,analytic)
                    return acb('nan') if values is None else values[j]
                except (ValueError,ZeroDivisionError):
                    return acb('nan')
            res=acb.integral(integrand,0,1,rel_tol=arb('.0002'),abs_tol=arb('1e-24'),
                             eval_limit=2500,depth_limit=25,deg_limit=32)
            if not res.is_finite() or not res.imag.contains(0):
                raise ValueError('Centered radial derivative did not close')
            total[j]+=res.real+extra[j][1]*span+extra[j][0]*V[1]
    return total
