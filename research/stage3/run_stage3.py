"""Reproducible stage-three experiments; CSV files contain unrounded values."""
from pathlib import Path
import os,sys,csv,json,argparse,time
ROOT=Path(__file__).resolve().parent
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
from normal_tube import *
import mpmath as mp
sys.path.insert(0,str(ROOT.parents[0]/'stage2'))
from scattering_measure import section_cumulative,center,duration as scaled_duration
from kerr_shell import T0,XSTAR,G
OUT=ROOT/'results';OUT.mkdir(exist_ok=True)


def save(name,header,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(header);w.writerows(rows)


def checks():
    polys=[];jac=[];slopes=[];branch=[]
    for k in [.01,.001,.0001]:
        lo,hi=shell_bounds(k)
        for x in np.geomspace(lo*1.001,hi*.999,12):
            a,l,q,A,qp,J,K=geometry(k,x)
            for w in [.01,1e-8,1e-24]:
                c,_,_=coefficients(k,x,w)
                with mp.workdps(70):
                    km=mp.mpf(float(k));xm=mp.mpf(float(x));wm=mp.mpf(float(w))
                    am=mp.sqrt(1-km*km);rc=1+xm
                    lm=(2-xm*xm+km*km+2*km*km/xm)/am
                    qm=rc**3/am**2*(3-xm-4*km*km/xm**2)
                    # Independently evaluate the original Kerr potential,
                    # holding the double-precision normal increments fixed.
                    dl=wm*mp.mpf(float(qp/(2*J)))
                    dq=2*wm*mp.mpf(float(A*q/J))+wm**2*mp.mpf(float(A*A*q/J**2))
                    for y in [0.,.02,.5]:
                        ym=mp.mpf(y);r=rc+ym
                        R=(r*r+am*am-am*(lm+dl))**2-((r-1)**2-km*km)*(qm+dq+(lm+dl-am)**2)
                        val=np.polyval(c,y)
                        # At y=0 resolve relative offset accuracy rather than
                        # normalizing all tiny potential values by unity.
                        err=float(abs(mp.mpf(float(val))-R)/(abs(R)+mp.mpf('1e-60')))
                        polys.append([k,x,w,y,err])
                y0,D1,D2,D3=root_and_derivatives(k,x,w)
                _,_,_,dl,dq=parameters(k,x,w)
                branch.append([k,x,w,1+x+y0,1-K*w,float(c[-1]),D1])
            # Independent finite-difference Jacobian in (ell,eta).
            w=.003;dx=min(x*1e-5,(x-lo)/4,(hi-x)/4);dw=1e-6
            lm,qm=parameters(k,x-dx,w)[1:3];lp,qp2=parameters(k,x+dx,w)[1:3]
            ld,qd=parameters(k,x,w-dw)[1:3];lu,qu=parameters(k,x,w+dw)[1:3]
            num=abs(((lp-lm)*(qu-qd)-(lu-ld)*(qp2-qm))/(4*dx*dw))
            exact=2*J*(1+w*A/J)*(1-K*w)
            jac.append([k,x,w,num,exact,num/exact-1])
            n1=duration(k,x,1e-20);n2=duration(k,x,1e-24)
            gamma=shell_data(k,x)[1]
            slopes.append([k,x,(n2-n1)/(4*np.log(10)),1/gamma,
                           (n2-n1)*gamma/(4*np.log(10))-1])
    save('potential_checks.csv',['kappa','x','w','y','relative_error'],polys)
    save('jacobian_checks.csv',['kappa','x','w','finite_difference','analytic','relative_error'],jac)
    save('branch_checks.csv',['kappa','x','w','rturn','normal_jacobian_factor','R_at_rc','Rprime_at_turn'],branch)
    save('logarithmic_slopes.csv',['kappa','x','measured','predicted','relative_error'],slopes)
    mono=[]
    for k in [.01,.001,.0001]:
        lo,hi=shell_bounds(k)
        for x in np.geomspace(lo*1.001,hi*.999,24):
            vals=[duration(k,x,w) for w in np.geomspace(.01,1e-40,20)]
            mono.append(min(np.diff(vals)))
    result=dict(max_potential_relative_error=max(r[-1] for r in polys),
        max_jacobian_relative_error=max(abs(r[-1]) for r in jac),
        max_log_slope_relative_error=max(abs(r[-1]) for r in slopes),
        min_jacobian_factor=min(r[4] for r in branch),
        max_turning_radius=max(r[3] for r in branch),
        min_duration_monotonic_increment=float(min(mono)),
        monotonic_samples=3*24*20)
    print('Checks',result,flush=True)
    assert result['max_potential_relative_error']<2e-10
    assert result['max_jacobian_relative_error']<1e-5
    assert result['max_log_slope_relative_error']<1e-6
    assert result['min_jacobian_factor']>0 and result['max_turning_radius']<10
    assert min(mono)>0
    (OUT/'tube_validation.json').write_text(json.dumps(result,indent=2)+'\n')


def regions():
    rows=[];nodes=[];sensitivity=[]
    for k in [.01,.001,.0001]:
        eps=k**(2/3);lo,hi=shell_bounds(k)
        bounds=[lo,2*k,.5*eps,4*eps,.5,hi]
        names=['throat','inner_bridge','transition','outer_bridge','far']
        for N in [0.,4.,8.,16.,32.,2/k**(1/3),4/k**(1/3)]:
            vals=[];temp=[]
            for name,l,h in zip(names,bounds[:-1],bounds[1:]):
                v,xs,ws=region_measure(k,N,l,h)
                vals.append(v);temp.append((name,l,h,v))
                nodes.extend([[k,N,name,x,w] for x,w in zip(xs,ws)])
            total=sum(vals)
            rows.extend([[k,N,N*k**(1/3),name,l,h,.01,v,v/total,total]
                         for name,l,h,v in temp])
            print('Regions',k,N,vals,'fractions',np.array(vals)/total,flush=True)
            if N in [8.,32.]:
                v,_,_=region_measure(k,N,eps/4,8*eps,order=72)
                sensitivity.append([k,N,.25,8.,v,v/total])
    save('region_measures.csv',['kappa','N_half','scaled_order','region','x_min','x_max','w_max',
        'incoming_measure','fraction_of_tube_survivors','total_incoming_measure'],rows)
    save('radial_nodes.csv',['kappa','N_half','region','x','surviving_width'],nodes)
    save('partition_sensitivity.csv',['kappa','N_half','X_min','X_max','measure','fraction'],sensitivity)
    conv=[]
    for k,N in [(.01,8.),(.001,32.),(.0001,4/.0001**(1/3))]:
        e=k**(2/3);lo,hi=shell_bounds(k)
        bounds=[lo,2*k,.5*e,4*e,.5,hi]
        for l,h in zip(bounds[:-1],bounds[1:]):
            v=region_measure(k,N,l,h,order=48)[0]
            v2=region_measure(k,N,l,h,order=96,inner_order=16)[0]
            conv.append([k,N,l,h,v,v2,v/v2-1])
    save('region_convergence.csv',['kappa','N_half','x_min','x_max','Q48x8','Q96x16','relative_difference'],conv)
    assert max(abs(r[-1]) for r in conv)<1e-4


def remainders():
    rows=[];local=[]
    for k in [np.sqrt(1-.9**2),np.sqrt(1-.99**2),np.sqrt(1-.998**2),.03,.01,.003,.001,.0001,.000001]:
        for R in [5.,10.,30.]:
            B=np.sqrt(1+4/(R-1))/T0
            for s in [2.,4.,8.]:
                val=section_cumulative(k,s,R=R,order=48)
                base=section_cumulative(0.,s,order=96)
                matched=section_cumulative(0.,s+B*k**(1/3),order=96)
                rows.append([k,k**(2/3),R,s,val,base,matched,val/base-1,
                    val/matched-1,int(abs(val/matched-1)<=.01),int(abs(val/matched-1)<=.05)])
        print('Remainders kappa=',k,flush=True)
    for k in [.01,.001,.0001]:
        for Y in [0.,6*XSTAR,10.]:
            X=center(k,Y)[0]
            gf=shell_data(k,k**(2/3)*X)[1]/k**(1/3)
            g0=G(center(0.,Y)[0])
            for s in [2.,4.,8.,16.,32.]:
                local.append([k,Y,s,gf,g0,s*(gf-g0),np.expm1(-s*(gf-g0))])
    save('finite_parameter_remainders.csv',['kappa','epsilon','section_R','s','exact_Q_div_kappa2',
        'unmatched_C','matched_C','unmatched_relative_error','matched_relative_error',
        'within_1percent_at_this_point','within_5percent_at_this_point'],rows)
    save('exponent_nonuniformity.csv',['kappa','Y','s','exact_scaled_gamma','limiting_G',
        's_times_gamma_difference','relative_exponential_correction'],local)
    conv=[]
    for k,R,s in [(.03,5.,8.),(.001,30.,4.)]:
        a=section_cumulative(k,s,R=R,order=48)
        b=section_cumulative(k,s,R=R,order=96,inner_order=16)
        conv.append([k,R,s,a,b,a/b-1])
    save('remainder_convergence.csv',['kappa','R','s','Q48x8','Q96x16','relative_difference'],conv)
    assert max(abs(r[-1]) for r in conv)<1e-6
    regression=[]
    with (ROOT.parents[0]/'stage2'/'results'/'section_measure_scaling.csv').open() as f:
        for old in csv.DictReader(f):
            k=float(old['kappa']);s=float(old['s'])
            new=section_cumulative(k,s)
            prev=float(old['measure_div_kappa_squared'])
            regression.append([k,s,prev,new,new/prev-1])
    save('stage2_regression.csv',['kappa','s','stored_value','new_bracket_value','relative_difference'],regression)
    assert max(abs(r[-1]) for r in regression)<1e-8


def cutoff_checks():
    rows=[]
    for k in [.01,.001,.0001]:
        e=k**(2/3);lo,hi=shell_bounds(k)
        bounds=[lo,2*k,.5*e,4*e,.5,hi]
        for N in [8.,32.]:
            for wmax in [.003,.03]:
                vals=[region_measure(k,N,l,h,wmax=wmax)[0]
                      for l,h in zip(bounds[:-1],bounds[1:])]
                rows.append([k,N,wmax,*vals,sum(vals),vals[2]/sum(vals)])
    save('cutoff_sensitivity.csv',['kappa','N_half','w_max','throat_measure','inner_bridge_measure',
         'transition_measure','outer_bridge_measure','far_measure','total','transition_fraction'],rows)


def finite_spin_checks():
    from run_stage2 import hamilton_orbit,mp_duration
    rows=[];prec=[]
    for spin in [.9,.99,.998]:
        k=np.sqrt(1-spin*spin)
        rows.append([spin,*hamilton_orbit(k,6*XSTAR,.2,rtol=2e-12)])
        value=scaled_duration(k,6*XSTAR,.2,R=5.)
        exact=mp_duration(str(k),str(6*XSTAR),'.2',R=5,dps=65)
        with mp.workdps(70):
            err=float(abs(mp.mpf(float(value))/exact-1))
        prec.append([spin,k,value,mp.nstr(exact,67),err])
    save('finite_spin_hamilton.csv',['spin','kappa','Y','delta','rtol',
        'quadrature_scaled_duration','hamilton_scaled_duration','duration_relative_error',
        'max_normalized_H','max_K_drift','radial_turns','polar_turns','predicted_polar_turns'],rows)
    save('finite_spin_precision.csv',['spin','kappa','double_scaled_duration','mp65_scaled_duration',
        'relative_error'],prec)
    assert max(r[7] for r in rows)<1e-7
    assert all(r[10]==1 and r[11]==r[12] for r in rows)
    assert max(r[-1] for r in prec)<1e-8


def ode_audit():
    """Reproduce the initial double-precision Hamilton trial, including failures."""
    k=.001;lo,hi=shell_bounds(k);xs=np.geomspace(lo*1.01,hi*.99,48)
    rows=[];repeat=[]
    for deg in [30.,60.,80.]:
        for j,x in enumerate(xs):
            w=width(k,x,8.,Rin=30.,Rout=10.)
            for sign in [-1,1]:
                if observer_screen(k,x,w,np.deg2rad(deg),sign) is None:continue
                result=trace_to_source(k,x,w,np.deg2rad(deg),sign)
                rows.append(dict(kappa=k,N_target=8.,inclination_deg=deg,index=j,
                    x=x,X=x/k**(2/3),w=w,polar_sign=sign,**result))
                if (deg,j,sign) in [(30.,36,1),(60.,24,1),(80.,24,-1)]:
                    tight=trace_to_source(k,x,w,np.deg2rad(deg),sign,rtol=2e-13)
                    repeat.append([deg,j,sign,result['source_theta'],tight['source_theta'],
                        result['source_phi'],tight['source_phi'],abs(result['cap_dot']-tight['cap_dot']),
                        result['source_hit'],tight['source_hit']])
    keys=list(rows[0]);save('hamilton_initial_attempt.csv',keys,[[r[t] for t in keys] for r in rows])
    save('hamilton_initial_refinement.csv',['inclination_deg','index','sign','theta_standard','theta_tight',
        'phi_standard','phi_tight','cap_dot_difference','hit_standard','hit_tight'],repeat)


def screens():
    k=.001;eps=k**(2/3);lo,hi=shell_bounds(k)
    # Same 48 x labels and two polar signs for each observer. These are
    # contour samples, never Monte Carlo probabilities or image areas.
    xs=np.geomspace(lo*1.01,hi*.99,48)
    rows=[];repeat=[];mask=[]
    for N in [8.,8.5]:
        for deg in [30.,60.,80.]:
            angle=np.deg2rad(deg)
            for j,x in enumerate(xs):
                w=width(k,x,N,Rin=30.,Rout=10.)
                for sign in [-1,1]:
                    sc=observer_screen(k,x,w,angle,sign)
                    mask.append([k,N,deg,j,x,x/eps,w,sign,int(sc is not None)])
                    if sc is None:continue
                    result=separated_endpoint(k,x,w,angle,sign)
                    row=dict(kappa=k,N_target=N,inclination_deg=deg,index=j,x=x,
                        X=x/eps,w=w,polar_sign=sign,**result)
                    rows.append(row)
                    # Three radial regimes, both signs, every inclination.
                    # Include a deliberately ill-conditioned far ray so that
                    # the ODE's finite-precision failure domain is preserved.
                    if j in [12,24,40,47]:
                        ham=trace_to_source(k,x,w,angle,sign,rtol=2e-13)
                        doterr=abs(ham['cap_dot']-result['cap_dot'])
                        passcheck=(abs(ham['duration_error'])<1e-6 and doterr<1e-4)
                        repeat.append([N,deg,j,sign,x,w,ham['duration_error'],
                            ham['max_normalized_H'],ham['max_Carter_drift'],
                            abs(ham['source_theta']-result['source_theta']),
                            doterr,result['source_hit'],ham['source_hit'],int(passcheck)])
            subset=[r for r in rows if r['inclination_deg']==deg and r['N_target']==N]
            print('Observer',N,deg,'allowed',len(subset),
                  'source hits',sum(r['source_hit'] for r in subset),flush=True)
    save('observer_accessibility.csv',['kappa','N_target','inclination_deg','index','x','X','w',
         'past_polar_sign','theta_allowed'],mask)
    keys=list(rows[0]);save('source_observer_rays.csv',keys,[[r[t] for t in keys] for r in rows])
    save('hamilton_endpoint_comparison.csv',['N_target','inclination_deg','index','sign','x','w',
        'Hamilton_duration_relative_error','max_normalized_H','max_Carter_drift',
        'theta_difference','cap_dot_difference','hit_separated','hit_Hamilton',
        'passes_duration_1e-6_and_cap_dot_1e-4'],repeat)
    passed=[r for r in repeat if r[-1]]
    periodic=[abs(r['source_theta']-np.deg2rad(r['inclination_deg'])) for r in rows if r['N_target']==8.]
    result=dict(ray_count=len(rows),source_hits=sum(r['source_hit'] for r in rows),
        max_local_null_error=max(r['local_null_error'] for r in rows),
        max_Carter_drift=max(r['max_Carter_drift'] for r in rows),
        max_N_inverse_residual=max(abs(r['N_half']-r['N_target']) for r in rows),
        max_N8_angular_periodicity_error=max(periodic),
        Hamilton_comparisons=len(repeat),Hamilton_passes=len(passed),
        Hamilton_failures=len(repeat)-len(passed),
        max_passing_cap_dot_error=max(r[10] for r in passed),
        scope='1D N_half=8 and 8.5 contours; ODE failures retained; no image area or flux')
    print('Observer validation',result,flush=True)
    assert result['max_local_null_error']<1e-12
    assert result['max_N_inverse_residual']<1e-8
    assert result['max_N8_angular_periodicity_error']<1e-7
    assert len(passed)>=12
    assert all(r[11]==r[12] for r in passed)
    (OUT/'observer_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    scene=dict(M=1,kappa=k,E_abs=1,observer=dict(radius=30,frame='ZAMO',phi=0,inclinations_deg=[30,60,80]),
        source=dict(radius=10,theta_center=np.pi/2,phi_center=0,angular_radius=.4,
            stationary=True,transparent=True,crossing='outgoing past ray after radial turn'),
        contours=[8,8.5],x_samples=48,polar_signs=[-1,1],normal_w_max=.01,
        screen='gnomonic (-p_phi_hat/p_r_hat, p_theta_hat/p_r_hat), future momenta',
        sampling='deterministic 1D contour samples; counts are not probabilities',
        emission_or_transfer_model=None)
    (OUT/'scene.json').write_text(json.dumps(scene,indent=2)+'\n')


def plots():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    def read(name):
        with (OUT/name).open() as f:return list(csv.DictReader(f))
    reg=read('region_measures.csv');rays=read('source_observer_rays.csv')
    actual=read('actual_turning_region_measures.csv')
    fig,ax=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
    for name in ['throat','inner_bridge','transition','outer_bridge','far']:
        r=[t for t in actual if float(t['kappa'])==.001 and t['region']==name]
        r.sort(key=lambda t:float(t['N_half']))
        ax[0].plot([float(t['N_half']) for t in r],[float(t['fraction']) for t in r],'o-',label=name)
    r=[t for t in reg if float(t['kappa'])==.001 and t['region']=='transition']
    r.sort(key=lambda t:float(t['N_half']))
    ax[0].plot([float(t['N_half']) for t in r],[float(t['fraction_of_tube_survivors']) for t in r],
               'k--',label='transition: critical labels')
    ax[0].set(xlabel=r'$N_\theta$ threshold',ylabel='Fraction of incoming tube measure',
        title=r'Actual turning-radius bins; $\kappa=10^{-3}$')
    ax[0].legend(fontsize=8)
    for deg in [30.,60.,80.]:
        r=[t for t in rays if float(t['inclination_deg'])==deg and float(t['N_target'])==8.5]
        ax[1].scatter([float(t['screen_alpha']) for t in r],[float(t['screen_beta']) for t in r],s=9,label=f'{deg:g} deg')
    h=[t for t in rays if int(t['source_hit']) and float(t['N_target'])==8.5]
    ax[1].scatter([float(t['screen_alpha']) for t in h],[float(t['screen_beta']) for t in h],s=45,facecolors='none',edgecolors='k',label='Cap-connected sample')
    ax[1].set(xlabel='Finite-ZAMO gnomonic alpha',ylabel='Finite-ZAMO gnomonic beta',
        title=r'$N_\theta=8.5$ contour samples; NOT intensity')
    ax[1].legend(fontsize=8);ax[1].set_aspect('equal')
    fig.savefig(OUT/'regions_and_endpoints.png',dpi=180);plt.close(fig)
    rem=read('finite_parameter_remainders.csv');ex=read('exponent_nonuniformity.csv')
    fig,ax=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
    for R in [5.,10.,30.]:
        r=[t for t in rem if float(t['s'])==4. and float(t['section_R'])==R]
        r.sort(key=lambda t:float(t['kappa']))
        ax[0].loglog([float(t['kappa']) for t in r],
            [abs(float(t['matched_relative_error'])) for t in r],'o-',label=f'R={R:g}')
    ax[0].axhline(.01,color='k',ls='--',label='1%');ax[0].axhline(.05,color='grey',ls=':')
    ax[0].set(xlabel=r'$\kappa$',ylabel='Absolute relative remainder',
        title=r'Finite-radius matched measure; $s=4$')
    ax[0].legend(fontsize=8)
    for Y in [0.,6*XSTAR,10.]:
        r=[t for t in ex if float(t['kappa'])==.01 and abs(float(t['Y'])-Y)<1e-9]
        ax[1].plot([float(t['s']) for t in r],
            [float(t['relative_exponential_correction']) for t in r],'o-',label=f'Y={Y:.3g}')
    ax[1].set(xlabel=r'$s$',ylabel='Relative exponential correction',
        title=r'Nonuniform high-order error; $\kappa=0.01$')
    ax[1].legend(fontsize=8)
    fig.savefig(OUT/'finite_parameter_errors.png',dpi=180);plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('part',choices=['checks','regions','remainders','cutoff','finite_spin','screens','ode_audit','plots','all'])
    part=p.parse_args().part
    for name,func in [('checks',checks),('regions',regions),('remainders',remainders),
                      ('cutoff',cutoff_checks),('finite_spin',finite_spin_checks),
                      ('screens',screens),('ode_audit',ode_audit),('plots',plots)]:
        if part in [name,'all']:
            start=time.monotonic();func();print(name,'seconds',time.monotonic()-start,flush=True)
