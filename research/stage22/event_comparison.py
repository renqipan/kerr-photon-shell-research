"""Quantitative recentered root and density comparison at existing events.

This local result does not assert complete phase support or integrate
an absolute functional after a phase-dependent change of label.
"""
from stage22_common import *
from bootstrap_width import calculate as bootstrap
from recentering import calculate as recenter
from event_inverse import global_angular


def calculate():
    model=load(S18/'results/model_constants.json');T0=decode(model['T0_exact']);U=decode(model['model_root_upper_exact'])
    clock=(4/(T0*arb(124)**arb('1.5')*(2+U).sqrt())).lower()
    time=load(OUT/'time_difference.json');t={(r['label_order'],r['width_order']):r for r in time['records'] if r['coordinate']=='critical_Y'}
    old=load(S21/'results/mixed_C3.json');ot={(r['label_order'],r['width_order']):r for r in old['time_mixed_bounds']}
    Mu=decode(ot[1,0]['ordinary_infinite_time_relative_upper_exact']);Muv=decode(ot[1,1]['ordinary_infinite_time_relative_upper_exact']);Mvv=decode(ot[0,2]['ordinary_infinite_time_relative_upper_exact'])
    angular=load(S19/'results/angular_screen_constants.json');Lt=decode(angular['relative_period_error_per_delta_upper_exact']);Lp=decode(angular['relative_screen_error_per_delta_upper_exact'])
    P1=decode(load(S20/'results/prefactor_c3.json')['relative_period_v_derivative_upper_over_w_h_exact'][0]);_,_,Cq=global_angular()
    M0=decode(t[0,0]['model_infinite_time_multiplier_upper_exact']);M1=decode(t[0,1]['model_infinite_time_multiplier_upper_exact'])
    A0=decode(t[0,0]['additive_absolute_error_upper_exact']);A1=decode(t[0,1]['additive_absolute_error_upper_exact']);out=[]
    for R in [64,128,256]:
        boot=bootstrap(R);rec=recenter(R,boot['integer_D_upper']);D=arb(boot['integer_D_upper']);Q=decode(boot['refined_Q_exact']);H=max(Q,D,arb(1));Ang=max(16*arb(R)**2,D,arb(1));Ctheta=decode(rec['potential_residual_over_b_squared_exact']);shift=Ctheta/8
        # Recentring enlarges the X window by at most a factor two.
        m=(clock/(2*R)).lower();den=arb(15)/16
        Broot=(A0/(T0*den)+1).upper()
        Croot=(12*(M0*H+Lt*Ang)/den+16*Mu*shift).upper()
        Lv1=(Broot/m).upper();Lv2=(Croot/m).upper()
        Bslope=(A1/(T0*den)+12*Mvv*Lv1).upper()
        Cslope=(12*(M1*H+Lt*Ang)/den+7*P1*D/den+Cq*D+12*Muv*shift+12*Mvv*Lv2).upper()
        # Every guard below is retained in the common parameter domain.
        b2=min(decode(boot['b_squared_entry_threshold_exact']),decode(rec['b_squared_threshold_exact']),
            (1/(16*M0*H)).lower(),(1/(16*Lt*Ang)).lower(),(1/(16*Broot))**2,
            (arb(4).log()-arb(3).log())/(Mu*shift), (1/(8*Lv1))**2,(1/(8*Lv2)).lower(),
            (m/(8*Bslope))**2,(m/(8*Cslope)).lower(),(1/(4*Lp*Ang)).lower(),arb(1))
        b2=b2.lower();assert b2>0
        density1=(4*(Lv1+Bslope/m)).upper();density2=(4*(Lp*Ang+Lv2+Cslope/m)).upper()
        assert D*b2<=arb(2)**-20 and b2<=arb(2)**-20 and 16*R*R*b2<arb('.1')
        out.append(dict(R=R,D=boot['integer_D_upper'],common_b_squared_threshold_exact=encode(b2),common_kappa_threshold_exact=encode((b2*b2.sqrt()).lower()),
            model_negative_log_width_slope_lower_exact=encode(m),log_root_error_b_coefficient_exact=encode(Lv1),log_root_error_b_squared_coefficient_exact=encode(Lv2),
            scaled_event_slope_error_b_coefficient_exact=encode(Bslope),scaled_event_slope_error_b_squared_coefficient_exact=encode(Cslope),
            density_relative_error_b_coefficient_exact=encode(density1),density_relative_error_b_squared_coefficient_exact=encode(density2),
            screen_relative_error_b_squared_coefficient_exact=encode((Lp*Ang).upper()),period_relative_error_b_squared_coefficient_exact=encode((Lt*Ang).upper())))
    return dict(all_passed=True,records=out,model_clock_prefactor_lower_exact=encode(clock),
        root_theorem='At every existing physical event in the stated common window, |log(delta_kappa/delta_0(Z,nu,s))|<=L1*b+L2*b^2. The model root uses s=nb. Recentring, finite endpoints, the polar period and the bounded integer/phase offset are included.',
        slope_theorem='The difference between -b*E_v and -J0_v at the recentered model root is at most S1*b+S2*b^2. Both are positive, and the common guard makes the relative slope error <=1/4.',
        density_theorem='For an existing root, |rho_kappa/(b^6*rho_0)-1|<=K1*b+K2*b^2, using the cancelled fold screen factor. This is a comparison of a single physical root with its model root; summing it requires a complete support/root-count correspondence.',
        guards='S<=2^-20 via coarse D0 entry; eta, angle and Theta in the inherited prefactor cubes; radial and period relative errors <=1/16; recentering changes model time by <=4/3; log-root and relative-slope errors <=1/4; screen error <=1/4.',
        fixed_window_recentered_root_comparison=True,all_phase_root_support_correspondence=False,
        recentered_mixed_C3_comparison=False,finite_parameter_integrated_leading_coefficient_error=False,uniform_full_shell_relative_power=False)


if __name__=='__main__':dump(OUT/'event_comparison.json',calculate())
