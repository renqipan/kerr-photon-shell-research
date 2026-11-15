"""Certified common-fold-label conversion and moving-boundary charges.

The reference label is Theta(k,x,0), independent of phase and sign.
Uniform halo event charts supply the inverse maps and density ranges.
An interval oscillation bound is used instead of an unproved spatial BV
bound. It is conservative but finite and fully computable.
"""
from stage18_common import *
from phase_annulus import scene
from jets3 import jet,S,N
from curvature import theta_x,parameters


def coefficients(k,x,angle):
    a=(1-k*k).sqrt();r=1+x;lc=(2-x*x+k*k+2*k*k/x)/a
    qc=r**3*(3-x-4*k*k/(x*x))/(a*a);l1=r.sqrt()*(2-x)/(2*a);d=x/(2*r*r.sqrt())
    return 2*qc*d-2*lc*l1/angle.tan()**2,qc*d*d-l1*l1/angle.tan()**2


def tile(meta,records):
    sc=scene();a,b=decode(meta['x_low_exact']),decode(meta['x_high_exact']);aa,bb=decode(meta['halo_low_exact']),decode(meta['halo_high_exact'])
    x=B.interval(aa.lower(),bb.upper());dx=b-a;pad=decode(meta['halo_padding_exact']);results=[]
    kj=jet(sc.k);xj=jet(x)+S([0,1],prec=N);zero=jet(0)
    c1,c2=coefficients(kj,xj,sc.angle);theta0x=theta_x(kj,xj,zero,sc.angle)
    assert theta0x[0]>0
    for s in meta['signs']:
        vv=[r for r in records if r['sign']==s['sign']];allroots=vv+[s['midpoint']]
        wl=min(decode(r['w_exact']).lower() for r in allroots);wh=max(decode(r['w_exact']).upper() for r in allroots);w=B.interval(wl,wh)
        mw=min(decode(r['event_slope_lower_exact']) for r in allroots)
        labelM=max(decode(r['root_certificate']['label_derivative_upper_exact']) for r in allroots)
        Ex=(labelM/x.lower()).upper()
        theta_x_lower=theta_x(kj,jet(x),jet(w),sc.angle)[0].lower()
        delta=(abs(c1[0]).upper()*wh+abs(c2[0]).upper()*wh**2).upper()
        theta_v=(abs(c1[0]).upper()*wh+2*abs(c2[0]).upper()*wh**2).upper()
        Dmin=(theta_x_lower-theta_v*Ex/mw).lower();assert Dmin>0
        displacement=(2*delta/Dmin).upper();assert displacement<pad
        dxwidth=(abs(c1[1]).upper()*wh+abs(c2[1]).upper()*wh**2).upper()
        slope_error=((abs(theta0x[1]).upper()*displacement+dxwidth+theta_v*Ex/mw)/Dmin).upper();assert 0<=slope_error and slope_error<1
        phase_transport=boundary_area=arb(0)
        for r in vv:
            A=decode(r['A_exact']);dt=decode(r['t_high_exact'])-decode(r['t_low_exact'])
            charge=((1+slope_error)*(A.upper()-A.lower())+slope_error*A.upper()).upper()*dx*dt
            phase_transport+=charge.upper();boundary_area+=(2*displacement*A.upper()*dt).upper()
        A=decode(s['midpoint']['A_exact'])
        center_transport=(((1+slope_error)*(A.upper()-A.lower())+slope_error*A.upper())*dx).upper()
        boundary_mid=(2*displacement*A.upper()).upper()
        converted=(arb(s['midpoint_deviation_upper']).upper()+phase_transport.upper()+center_transport).upper()
        results.append(dict(sign=s['sign'],slope_lower_exact=encode(mw),label_derivative_upper_exact=encode(labelM),
            theta0_x_exact=encode(theta0x[0]),theta0_xx_bound_exact=encode(abs(theta0x[1]).upper()),
            delta_theta_bound_exact=encode(delta),theta_v_bound_exact=encode(theta_v),event_chart_derivative_lower_exact=encode(Dmin),
            inverse_displacement_upper_exact=encode(displacement),relative_jacobian_error_upper_exact=encode(slope_error),
            phase_transport_upper=str(phase_transport.upper()),midpoint_transport_upper=str(center_transport),
            moving_boundary_area_upper=str(boundary_area.upper()),moving_boundary_midpoint_upper=str(boundary_mid),
            ordinary_original_functional_upper=s['midpoint_deviation_upper'],common_fold_original_functional_upper=str(converted)))
    theta_a=B.angular(sc.k,a,arb(0),sc.angle)['theta'];theta_b=B.angular(sc.k,b,arb(0),sc.angle)['theta']
    return dict(index=meta['index'],band=meta.get('band','inner'),x_low_exact=meta['x_low_exact'],x_high_exact=meta['x_high_exact'],
        reference_Z_low_exact=encode((theta_a/sc.eps).sqrt()),reference_Z_high_exact=encode((theta_b/sc.eps).sqrt()),signs=results)


def main():
    results=[]
    for band,parts in [('bridge',200),('inner',192)]:
        for i in range(parts):
            path=OUT/f'{band}_x{parts}_t64/label_{i:03d}.json';m=load(path);rr=rows(path.with_name(path.stem+'_cells.jsonl.gz'));results.append(tile(m,rr))
    keys=['phase_transport_upper','midpoint_transport_upper','moving_boundary_area_upper','moving_boundary_midpoint_upper','ordinary_original_functional_upper','common_fold_original_functional_upper']
    totals={k:str(sum((arb(s[k]) for r in results for s in r['signs']),arb(0)).upper()) for k in keys}
    from fold_geometry import x_from_fold
    anchor=load(OUT/'main_interface_anchor.json');assert decode(results[0]['reference_Z_low_exact']).contains(arb(24))
    first=load(OUT/'bridge_x200_t64/label_000.json');aa,bb=decode(first['halo_low_exact']),decode(first['halo_high_exact']);sc=scene()
    source=S11/'results/main_017_b16384_strips.jsonl.gz';interface=[]
    for r in rows(source):
        if r['bin']!=16383:continue
        w=B.interval(arb(r['rectangle_low']).lower(),arb(r['rectangle_high']).upper())
        x=x_from_fold(sc.k,arb(24),w,sc.angle,float(decode(anchor['x_exact']).mid()))
        assert x.lower()>=aa.lower() and x.upper()<=bb.upper()
        interface.append(dict(sign=r['sign'],w_exact=encode(w),x_exact=encode(x),inside_bridge_halo=True))
    assert len(interface)==2
    summary=dict(all_passed=True,reference_label='Z=sqrt(Theta(k,y,0)/epsilon), common to phase and sign',
        physical_reference_interval=['x_anchor(Z=24,w=0)','1.7'],reference_Z_low_exact=encode(arb(24)),reference_Z_high_exact=results[-1]['reference_Z_high_exact'],
        main_interface=interface,main_interface_source=str(source.relative_to(ROOT)),main_interface_sha256=digest(source),
        max_inverse_displacement= max(number(decode(s['inverse_displacement_upper_exact'])) for r in results for s in r['signs']),
        max_relative_jacobian_error=max(number(decode(s['relative_jacobian_error_upper_exact'])) for r in results for s in r['signs']),
        totals=totals,tiles=results,
        limitation='Certified contiguous conversion from the main Z=24 interface on the inner monotone fold sheet. The outer turning sheet and the rest of the physical shell remain uncharged for the original functional.')
    dump(OUT/'transport.json',summary);print(json.dumps({k:v for k,v in summary.items() if k!='tiles'},indent=2))


if __name__=='__main__':main()
