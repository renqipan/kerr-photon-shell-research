"""Validated one-dimensional event-boundary integrals plus a global cover.

The global 2D cover certifies that no uncharted component is silently omitted.
Within each strip, a positive derivative bound and root residual certify the
two moving integer-event boundaries. Every failed strip is charged to the
residual 2D cover, never replaced with an interpolant or a sampled root.
"""
import argparse,csv,gzip,json,time,bisect
import ball_kerr as B
from ball_kerr import arb,np
from expanded_checks import E,critical_shift,save,OUT


def slope_bounds(k,x,w,angle,radial_nodes=64):
    """Rigorous -d(N+q)/dlogw lower and d(N+q)/dlogx upper, both signs."""
    rho,A,C2,C3=B.outer_data(k,x,w);r=1+x;z=k*k/(x*x)
    c2d=-w*r.sqrt()*(x+4)-2*w*w
    c1d=-2*r*r.sqrt()*(x+2)*w-4*x*w*w
    Q=1+(x**3-7*x*x)/4+k*k
    c0d=-4*r*r.sqrt()*x*(1-z)*w+2*Q*w*w
    rhod=-(c2d*rho*rho+c1d*rho+c0d)/A
    Ad=2*C2*rhod+2*c2d*rho+c1d
    Bd=(12*rho+12*r)*rhod+c2d;Cd=4*rhod
    if not (rhod>0 and Ad>0 and Bd>0 and Cd>0):raise ValueError('Positive radial derivatives not certified')
    # Positive lower Riemann sum, common part of the two finite legs.
    U=(9-x-rho).sqrt().lower()
    start=(A.lower()/C2.upper()).sqrt().lower()/16
    steps=[arb(0)]+[start*(U/start)**(arb(i)/radial_nodes) for i in range(radial_nodes+1)]
    lower=arb(0)
    for a,b in zip(steps[:-1],steps[1:]):
        al,bu=a.lower(),b.upper();length=(b-a).lower()
        if length<=0:raise ValueError('Radial partition not increasing')
        numerator=Ad.lower()+Bd.lower()*al**2+Cd.lower()*al**4
        denominator=A.upper()+C2.upper()*bu**2+C3.upper()*bu**4+bu**6
        lower+=2*length*numerator/(denominator*denominator.sqrt())
    ad=B.angular(k,x,w,angle);a,l,q,up,um,m,K,T=[ad[v] for v in ['a','l','q','up','um','m','K','T']]
    qc=r**3*(3-x-4*z)/(a*a);h=x+z;Ac=2*h/a;lc=(2-x*x+k*k+2*k*k/x)/a
    qp=2*(lc+a*(1+2/x))*Ac
    bw=w*x/(2*r*r.sqrt());bwp=w*(1-x/2)/(2*r*r*r.sqrt())
    d=r.sqrt()*(2-x)/(2*a);dp=-3*x/(4*a*r.sqrt())
    lg=[x*(-Ac+w*dp),w*d]
    qg=[x*(qp*(1+bw)**2+2*qc*(1+bw)*bwp),2*qc*(1+bw)*bw]
    bb=q+l*l-a*a;disc=(bb*bb+4*a*a*q).sqrt();W=(bb+disc)/2;V=(disc-bb)/2
    qb=[];tb=[]
    sine0=angle.cos()/up.sqrt()
    if not (1-sine0*sine0)>0:raise ValueError('Ordinary phase chart touches a turning point')
    for j in [0,1]:
        bg=qg[j]+2*l*lg[j];dg=(bb*bg+2*a*a*qg[j])/disc
        Wg=(bg+dg)/2;Vg=(dg-bg)/2
        ug=Vg/(a*a);mg=-Vg/W+V*Wg/(W*W)
        phase_amp=abs(sine0*ug/(2*up)).upper()/(1-sine0*sine0).lower().sqrt()
        qb.append(phase_amp/(2*K.lower())+abs(mg).upper()/K.lower())
        tb.append((abs(Wg).upper()+abs(Vg).upper())/(2*W.lower()))
    lamhi=B.time_envelope(k,x,w).upper()
    minimum=lower.lower()/T.upper()-lamhi/T.lower()*tb[1]-qb[1]
    if not minimum>0:raise ValueError('Positive event derivative not certified')
    max_x=B.N_meanvalue(k,x,w,bounds_only=True)[0]+qb[0]
    return minimum.lower(),max_x.upper()


def certify_edge(k,xlo,xhi,angle,n,sign,t,wguess,guess_slope,certificate=None):
    x=B.interval(arb(xlo).exp(),arb(xhi).exp());xm=((arb(xlo)+arb(xhi))/2).exp()
    half=(arb(xhi)-arb(xlo))/2;center=arb(float(wguess));logc=center.log()
    j=0 if sign<0 else 1;target=n+j-arb('0.5')+t
    field,_,_=B.event_field(k,xm,center,angle,sign)
    residual=abs(field-target).upper()
    radius=max(arb('1e-9'),arb(float(2*abs(guess_slope)))*half)
    for _ in range(12):
        w=B.interval((logc-radius).exp(),(logc+radius).exp())
        minimum,max_x=slope_bounds(k,x,w,angle)
        required=(residual+max_x*half)/minimum
        if required.upper()<radius.lower():
            tight=required.upper()
            if certificate is not None:
                certificate.extend([str(minimum),str(max_x),str(residual),str(radius),str(tight)])
            return B.interval((logc-tight).exp(),(logc+tight).exp())
        radius=max(radius*2,required.upper()*arb('1.25'))
    raise ValueError('A posteriori event root did not close')


def chart(k,n,degree,bins=512,cover_path=None):
    kk=arb(str(k));angle=arb(str(degree))*arb.pi()/180;eps=(kk.log()*2/3).exp()
    # The chart is exactly the interval between the following dyadic binary
    # logarithmic endpoints, enlarged only in the independent residual cover.
    low=float((eps*arb('0.2')).log());high=float((eps*72).log())
    grid=np.linspace(low,high,bins+1);centers=(grid[:-1]+grid[1:])/2
    X=np.exp(centers)/float(eps);props={}
    with critical_shift(0.,float(k)):
        for sign in [-1,1]:
            for t in [0.,1.]:
                z=E.event_map(float(k),n,np.full(bins,t),sign,str(degree),X,order=256)
                D=z['Ng']+(z['qmg'] if sign<0 else -z['qmg'])
                props[sign,t]=(z['w'],D[0]*z['X']/D[1])
    rows=[];fail=[];start=time.monotonic();last=start
    for i,(xl,xh) in enumerate(zip(grid[:-1],grid[1:])):
        for sign in [-1,1]:
            try:
                lower_certificate=[];upper_certificate=[];band_minimum=arb('1e100')
                lower=certify_edge(kk,xl,xh,angle,n,sign,1,*[p[i] for p in props[sign,1.]],certificate=lower_certificate)
                upper=certify_edge(kk,xl,xh,angle,n,sign,0,*[p[i] for p in props[sign,0.]],certificate=upper_certificate)
                # Verify monotonicity on a wider rectangle, also used to check
                # containment of all possible event cells in the 2D cover.
                rectlo=(lower.lower().log()-arb('0.1')).exp()
                recthi=(upper.upper().log()+arb('0.1')).exp()
                x=B.interval(arb(xl).exp(),arb(xh).exp())
                bounds=np.linspace(float(rectlo.log().lower())-1e-12,float(recthi.log().upper())+1e-12,5)
                for a,b in zip(bounds[:-1],bounds[1:]):
                    mw,_=slope_bounds(kk,x,B.interval(arb(a).exp(),arb(b).exp()),angle)
                    band_minimum=min(band_minimum,mw)
                if not upper.upper()<arb('0.01'):raise ValueError('Event boundary clipped by common band')
                w=B.interval(lower.lower(),upper.upper())
                sd=B.screen_density(kk,x,w,angle)/2
                dx=arb(xh).exp()-arb(xl).exp()
                widthlo=max(arb(0),upper.lower()-lower.upper());widthhi=upper.upper()-lower.lower()
                area_lo=(sd*dx*widthlo).lower();area_hi=(sd*dx*widthhi).upper()
                rows.append([i,sign,xl.hex(),xh.hex(),str(lower),str(upper),str(rectlo),str(recthi),
                    *lower_certificate,*upper_certificate,str(band_minimum),str(area_lo),str(area_hi)])
            except (ValueError,ZeroDivisionError,OverflowError) as exc:fail.append([i,sign,str(exc)])
        if time.monotonic()-last>20:
            print('chart',i+1,bins,'failed',len(fail),'seconds',time.monotonic()-start,flush=True);last=time.monotonic()
    name=f'chart_k{float(kk):g}_n{n}_i{degree}_b{bins}'
    save(name+'.csv',['bin','sign','logx_low_hex','logx_high_hex','lower_event_width_ball','upper_event_width_ball',
        'verified_rect_w_low','verified_rect_w_high',
        'lower_edge_mw','lower_edge_Mx','lower_edge_residual','lower_edge_trial_radius','lower_edge_proved_radius',
        'upper_edge_mw','upper_edge_Mx','upper_edge_residual','upper_edge_trial_radius','upper_edge_proved_radius',
        'band_min_mw','area_lower_ball','area_upper_ball'],rows)
    save(name+'_failures.csv',['bin','sign','reason'],fail)
    L=sum((arb(r[-2]) for r in rows),arb(0));U=sum((arb(r[-1]) for r in rows),arb(0))
    residual=arb(0);outside=arb(0);boundary=arb(0);incomplete=arb(0);covered=0
    if cover_path:
        by={(r[0],r[1]):r for r in rows}
        with gzip.open(cover_path,'rt') as f:
            for cell in csv.DictReader(f):
                amount=arb(cell['geometry_upper_ball'])
                if amount.upper()<=0:continue
                cl=float.fromhex(cell['logx_low_hex']);ch=float.fromhex(cell['logx_high_hex'])
                wl=arb(float.fromhex(cell['logw_low_hex'])).exp();wh=arb(float.fromhex(cell['logw_high_hex'])).exp()
                if cl<low or ch>high:
                    residual+=amount
                    if ch<=low or cl>=high:outside+=amount
                    else:boundary+=amount
                    continue
                first=max(0,bisect.bisect_right(grid,cl)-1);last=min(bins-1,bisect.bisect_left(grid,ch)-1)
                statuses=cell['status'].split('|')
                active=[s for s,st in zip([-1,1],statuses) if st!='excluded'] if len(statuses)==2 else [-1,1]
                missed=0
                for sign in active:
                    ok=True
                    for i in range(first,last+1):
                        row=by.get((i,sign))
                        if row is None or wl.lower()<arb(row[6]).upper() or wh.upper()>arb(row[7]).lower():ok=False;break
                    if not ok:missed+=1
                if not missed:covered+=1
                else:
                    # Per-sign geometric density is exactly half the two-sign
                    # density. The saved aggregate upper is a sum of identical
                    # per-sign uppers for the active signs in this cell.
                    charge=amount*missed/len(active)
                    residual+=charge;incomplete+=charge
    censor=arb(-40).exp()
    result=dict(kappa=str(kk),n=n,inclination=str(angle),bins=bins,successful_strips=len(rows),failed_strips=len(fail),
        chart_lower=str(L),chart_upper=str(U),full_area_lower=str(L),full_area_upper=str(U+residual+censor) if cover_path else None,
        global_2d_cover=cover_path,covered_2d_positive_cells=covered,residual_cover_area=str(residual),
        outside_main_area_bound=str(outside),crossing_main_boundary_area_bound=str(boundary),
        uncovered_chart_or_strip_area_bound=str(incomplete),thin_strip_bound=str(censor),
        scope='Geometric area only; both signs; lower charts proved by derivative and residual; full upper additionally requires the stored complete 2D cover. No narrow BV certificate.')
    (OUT/(name+'.json')).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--bins',type=int,default=512);p.add_argument('--cover');args=p.parse_args()
    chart('.001',20,'60',args.bins,args.cover)
