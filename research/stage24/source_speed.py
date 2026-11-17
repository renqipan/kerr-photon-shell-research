"""Point certificates for the compact single-order fast azimuth mechanism."""
from stage24_common import *
from fold_geometry import theta
from bv_kernel import field
import direct_radial_jets as radial
import mpmath as mp
mp.mp.dps=80
radial.REL_TOL='1e-8';radial.EVAL_LIMIT=10000;radial.MAPPING='sinh'


def calculate():
    X=mp.mpf(8);delta=mp.mpf('.1');H=X+1/X**2
    p=mp.findroot(lambda p:p*p*(p+H)-delta*(p+X),mp.sqrt(delta))
    A=8*p*p+4*(H+X)*p+4*(H-X)*X*p/(p+X);BB=12*p+4*H
    Ap=16*p+4*(H+X)+4*(H-X)*X*X/(p+X)**2
    W=3+2*mp.sqrt(3);up=2*mp.sqrt(3)-3
    T0=2*mp.ellipk(-up/W)/mp.sqrt(W)
    def integral(kind):
        def f(u):
            Q=A+BB*u*u+4*u**4;D=X+p+u*u
            if kind==0:return -8*(1/(D*D*mp.sqrt(Q))+mp.mpf('.5')*(Ap+12*u*u)/(D*Q**mp.mpf('1.5')))
            return -2/T0*(Ap+12*u*u)/Q**mp.mpf('1.5')
        return mp.quad(f,[0,1,mp.inf])
    ratio=integral(0)/integral(1);cv=lambda v:arb(mp.nstr(v,65));records=[]
    for kt in ['1e-6','1e-9','1e-12']:
        k=arb(kt);b=(k.log()/3).exp();eps=b*b;x=8*eps;w=arb('.1')*eps**2
        for nu in [-1,1]:
            angle=(2*arb(3).sqrt()-3).sqrt().acos()+eps*nu;th=theta(k,x,w,angle);assert th>0
            E=B.event_field(k,x,w,angle,-1,theta_override=th)[0];n=round(number(E));t=E-n+arb('.5');assert t>0 and t<1 and n*b>1 and n*b<6
            data=field(k,x,w,angle,n,-1,t,True,th,first_only=True)
            scaled=eps*data['speed'];assert scaled>0
            discrepancy=abs(scaled-cv(ratio)).upper()/cv(ratio).lower()
            assert discrepancy<arb(10)*b
            records.append(dict(kappa=kt,nu=nu,n=n,phase_exact=encode(t),scaled_source_speed_exact=encode(scaled),
                relative_discrepancy_upper_exact=encode(discrepancy.upper())))
            print('compact source speed',kt,nu,'relative discrepancy',discrepancy,flush=True)
    cap=mp.mpf('.4');s=mp.sin(cap)
    f=lambda u:mp.cos(u)*mp.atan(mp.tan(cap)*mp.cos(u))/mp.sqrt(3-6*s*s*mp.sin(u)**2-s**4*mp.sin(u)**4)
    pc=2*s/(mp.pi*T0)*mp.quad(f,[0,mp.pi/4,mp.pi/2])
    cert=load(OUT/'source_coefficient.json');assert decode(cert['polar_cap_factor_exact']).contains(cv(pc))
    return dict(all_passed=True,cases=len(records),records=records,leading_model_speed_ratio_MP80=mp.nstr(ratio,65),polar_cap_factor_MP80=mp.nstr(pc,65),
        radial_integration_relative_target='1e-8',radial_integration_mapping='sinh',
        scope='Validated exact BV phase derivatives at six compact physical event points and independent MP80 leading positive integrals. These points do not supply a global source finite-error amplitude or threshold.')


if __name__=='__main__':dump(OUT/'source_speed.json',calculate())
