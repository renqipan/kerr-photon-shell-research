"""Common fold-label density transport on both monotone physical sheets."""
from stage19_common import *
from phase_annulus import scene
from jets3 import jet,S,N
from curvature import theta_x
from transport import coefficients


def tile(meta,records):
    sc=scene();a,b=decode(meta['x_low_exact']),decode(meta['x_high_exact']);aa,bb=decode(meta['halo_low_exact']),decode(meta['halo_high_exact'])
    x=B.interval(aa.lower(),bb.upper());dx=b-a;pad=decode(meta['halo_padding_exact']);kj=jet(sc.k);xj=jet(x)+S([0,1],prec=N)
    c1,c2=coefficients(kj,xj,sc.angle);tx0=theta_x(kj,xj,jet(0),sc.angle);orientation=1 if tx0[0]>0 else -1;assert orientation*tx0[0]>0
    ss=[]
    for s in meta['signs']:
        vv=[r for r in records if r['sign']==s['sign']];allroots=vv+[s['midpoint']]
        wl=min(decode(r['w_exact']).lower() for r in allroots);wh=max(decode(r['w_exact']).upper() for r in allroots);w=B.interval(wl,wh)
        m=min(decode(r['event_slope_lower_exact']) for r in allroots);M=max(decode(r['root_certificate']['label_derivative_upper_exact']) for r in allroots);Ex=(M/x.lower()).upper()
        lower=(orientation*theta_x(kj,jet(x),jet(w),sc.angle)[0]).lower();delta=(abs(c1[0]).upper()*wh+abs(c2[0]).upper()*wh**2).upper()
        tv=(abs(c1[0]).upper()*wh+2*abs(c2[0]).upper()*wh**2).upper();D=(lower-tv*Ex/m).lower();assert D>0
        d=(2*delta/D).upper();assert d<pad
        e=((abs(tx0[1]).upper()*d+abs(c1[1]).upper()*wh+abs(c2[1]).upper()*wh**2+tv*Ex/m)/D).upper();assert 0<=e<1
        phase=boundary=arb(0)
        for r in vv:
            A=decode(r['A_exact']);dt=decode(r['t_high_exact'])-decode(r['t_low_exact'])
            phase+=(((1+e)*(A.upper()-A.lower())+e*A.upper()).upper()*dx*dt).upper();boundary+=(2*d*A.upper()*dt).upper()
        A=decode(s['midpoint']['A_exact']);mid=(((1+e)*(A.upper()-A.lower())+e*A.upper())*dx).upper()
        ss.append(dict(sign=s['sign'],D_lower_exact=encode(D),inverse_displacement_upper_exact=encode(d),relative_jacobian_error_upper_exact=encode(e),
            phase_transport_upper=str(phase.upper()),midpoint_transport_upper=str(mid),moving_boundary_area_upper=str(boundary.upper()),
            common_fold_original_functional_upper=str((arb(s['midpoint_deviation_upper'])+phase.upper()+mid).upper())))
    z=[(B.angular(sc.k,y,arb(0),sc.angle)['theta']/sc.eps).sqrt() for y in [a,b]]
    return dict(index=meta['index'],band=meta['band'],orientation=orientation,reference_Z_at_left_exact=encode(z[0]),reference_Z_at_right_exact=encode(z[1]),signs=ss)


def run():
    result=[]
    for band,parts in [('bridge',128),('outer',100)]:
        for i in range(parts):
            p=OUT/f'phase_{band}/label_{i:03d}.json';result.append(tile(load(p),rows(p.with_name(p.stem+'_cells.jsonl.gz'))))
    dump(OUT/'chart_transport.json',dict(all_passed=True,tiles=result,common_label='Z=sqrt(Theta(k,y,0)/epsilon)',
        scope='Inner refined bridge and decreasing outer sheet. No inverse source-azimuth velocity is used.'))
    print('two-sheet transport passed',len(result),flush=True)


if __name__=='__main__':run()
