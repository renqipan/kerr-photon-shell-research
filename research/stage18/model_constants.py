"""Explicit polynomial model phase slope and finite-window radial amplitudes."""
from stage18_common import *


def calculate():
    bb=arb(6);disc=arb(48).sqrt();W=(bb+disc)/2;up=6/(bb+disc);m=-up/W
    T0=2*B.RF_real(0,1-m,1)/W.sqrt();CK=arb('0.25').gamma()**2/(4*arb.pi().sqrt())
    s0=arb(1);s1=arb(6);smin=s0/2;smax=2*s1;D=(2*CK/(T0*smin))**4;U=D.sqrt()
    phase=(8/(smax*arb(124)**arb('1.5')*(1+5*U)*(2+U).sqrt())).lower()
    jets=load(OUT/'normalized_jet_constants.json');J=decode(jets['normalized_jet_bound_exact']);Ceps=decode(jets['relative_coefficient_error_over_S_exact']);Crel=decode(jets['relative_radial_perturbation_prefactor_exact'])
    # Explicit ordinary fixed-X radial examples; endpoint envelopes are
    # included through the same physical-root and model-jet bounds.
    examples=[];R=arb(8);Vmin=arb(2);Vmax=arb(6)
    for ktext in ['1e-24','1e-27','1e-30']:
        k=arb(ktext);b=(k.log()/3).exp();S=(b*b*(2*R*R+4*U)).upper();epsilon=(Ceps*S).upper()
        applicable=bool(S<=decode(jets['S_max_exact']) and epsilon<arb('.5') and 9-b*b*R*R-4*b*b*U>Vmin**2)
        fixed=(Crel*epsilon*T0*smax+Crel*b*Vmax/2+10*(1+J)**3*b/Vmin).upper()
        # rho_vj <= (b^2*4U)*J_j after comparison; h/X fixed.
        Jr=max(decode(z) for z in jets['relative_root_jet_bounds_exact']);rho=(4*b*b*U).upper();V1=(rho*Jr/(2*Vmin)).upper()
        V2=(rho*Jr/(2*Vmin)+rho*rho*Jr**2/(4*Vmin**3)).upper()
        V3=(rho*Jr/(2*Vmin)+3*rho*rho*Jr**2/(4*Vmin**3)+3*rho**3*Jr**3/(8*Vmin**5)).upper()
        M=max(V1,V2,V3)/b**2;Krel=2*(J+1)
        endpoint=(4*b**3/arb(2).sqrt()*(10*(1+Krel)**2*M/Vmin**2+30*(1+Krel)*M**2/Vmin**3+42*M**3/Vmin**4)).upper()
        examples.append(dict(kappa=ktext,ordinary_window=['1/8','64'],scaled_model_level=['.5','12'],applicable=applicable,
            physical_root_scale_bound=str(S),relative_coefficient_error_upper=str(epsilon),normalized_two_leg_time_C3_error_upper=str((fixed+endpoint).upper()),
            fixed_endpoint_error_upper=str(fixed),moving_endpoint_error_upper=str(endpoint),
            scope='Ordinary fixed-X normalized radial time only. Does not include period, screen, event-inversion, critical drift or complementary tails.'))
    result=dict(scaled_order_interval=['1','6'],extended_model_level=['.5','12'],T0_exact=encode(T0),CK_exact=encode(CK),
        model_root_upper_exact=encode(U.upper()),polynomial_phase_slope_prefactor_lower_exact=encode(phase),
        theorem='For R>=2, X in [1/R,R^2], J0 in [.5,12], Psi_v/J_v >= c_phase/R^3. No exponentially small root lower bound is used.',
        radial_examples=examples,full_shell_relative_exponent_certified=False,full_shell_relative_amplitude_certified=False)
    return result


def run():
    result=calculate();dump(OUT/'model_constants.json',result)
    print('phase polynomial prefactor',str(decode(result['polynomial_phase_slope_prefactor_lower_exact'])))
    print(json.dumps(result['radial_examples'],indent=2))


if __name__=='__main__':run()
