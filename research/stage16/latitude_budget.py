"""Stationary-safe finite-cap error from its active latitude support.

On each complete event-strip rectangle, enclose the source latitude and
beta=acos(cos(c)/sin(theta_s)). If beta=0, both the indicator and average
vanish. On active latitude, |S-beta/pi| <= 1-beta/pi. No Phi derivative
or inverse phase speed is evaluated anywhere in this proof.
"""
from stage16_common import *
from bv_kernel import beta_box
import argparse,time


def run(xparts=4,wparts=128):
    k=arb('.001');angle=(2*arb(3).sqrt()-3).sqrt().acos();records=[];started=time.monotonic()
    latL=latU=avL=avU=errU=arb(0);counts={}
    for parent in range(8):
        meta=load(S15/f'results/complement_midpoint/annulus_{parent:03d}.json')
        xa=decode(meta['x_low_exact']);xb=decode(meta['x_high_exact'])
        for sign_record in meta['signs']:
            sign=sign_record['sign'];ll=decode(sign_record['log_low_exact']);hh=decode(sign_record['log_high_exact'])
            for ix in range(xparts):
                xl=(xa+(xb-xa)*ix/xparts).mid();xh=(xa+(xb-xa)*(ix+1)/xparts).mid();x=B.interval(xl,xh)
                for iw in range(wparts):
                    wl=(ll+(hh-ll)*iw/wparts).mid();wh=(ll+(hh-ll)*(iw+1)/wparts).mid();w=B.interval(wl.exp().lower(),wh.exp().upper())
                    G=B.screen_density(k,x,w,angle)/2;assert G>0
                    measure=(xh-xl)*(wh.exp()-wl.exp());area=G*measure
                    rec=dict(parent=parent,sign=sign,x_index=ix,w_index=iw,x_low_exact=encode(xl),x_high_exact=encode(xh),
                        log_low_exact=encode(wl),log_high_exact=encode(wh),geometry_upper=str(area.upper()))
                    try:
                        ad=B.angular(k,x,w,angle);q0=ad['qminus'] if sign<0 else 1-ad['qminus']
                        ev=B.N_meanvalue(k,x,w)+q0;t=ev-(20+(0 if sign<0 else 1)-arb('.5'))
                        if t.upper()<0 or t.lower()>1:
                            status='event_excluded';beta=arb(0);inside=False
                        else:
                            clipped=t.intersection(B.interval(0,1))
                            if not clipped.is_finite():raise ValueError('Event-phase intersection not finite')
                            beta=beta_box(k,x,w,clipped).intersection(B.interval(0,arb('.4')))
                            if not beta.is_finite():raise ValueError('Cap halfwidth violates its geometric range')
                            inside=bool(t.lower()>=0 and t.upper()<=1)
                            status='latitude_excluded' if beta.is_zero() else 'active_latitude'
                        rec.update(event_phase_exact=encode(t),beta_exact=encode(beta),inside_single_order=inside)
                    except (ValueError,ZeroDivisionError,OverflowError) as error:
                        beta=B.interval(0,arb('.4'));inside=False;status='charged_inconclusive';rec['failure_retained']=str(error)
                    counts[status]=counts.get(status,0)+1
                    if beta.is_zero():l=a=e=arb(0)
                    else:
                        l=B.interval(area.lower() if inside and beta.lower()>0 else arb(0),area.upper())
                        a=B.interval((area.lower()*beta.lower()/arb.pi()).lower() if inside else arb(0),(area.upper()*beta.upper()/arb.pi()).upper())
                        e=(area.upper()*(1-beta.lower()/arb.pi())).upper()
                    latL+=max(arb(0),l.lower());latU+=l.upper();avL+=max(arb(0),a.lower());avU+=a.upper();errU+=e.upper()
                    rec.update(status=status,latitude_area_lower=str(max(arb(0),l.lower())),latitude_area_upper=str(l.upper()),
                        average_lower=str(max(arb(0),a.lower())),average_upper=str(a.upper()),cap_error_upper=str(e.upper()))
                    records.append(rec)
        print('latitude parent',parent,'error upper',number(errU),'seconds',round(time.monotonic()-started,1),flush=True)
    old=arb(load(S15/'results/validation.json')['complement_midpoint']['geometry_upper']).upper();chosen=min(old,errU.upper())
    name=f'latitude_x{xparts}_w{wparts}'
    with gzip.open(OUT/(name+'_cells.jsonl.gz'),'wt',newline='\n') as f:
        for r in records:f.write(json.dumps(r)+'\n')
    result=dict(kappa='.001',n=20,cap_radius='.4',annulus=['1.9','2.1'],both_signs=True,all_event_phases=True,
        xparts_per_parent=xparts,wparts=wparts,cells=len(records),counts=counts,
        latitude_area_lower=str(latL.lower()),latitude_area_upper=str(latU.upper()),average_lower=str(avL.lower()),average_upper=str(avU.upper()),
        new_cap_discrepancy_upper=str(errU.upper()),chosen_cap_discrepancy_upper=str(chosen),old_geometry_only_upper=str(old),
        improvement_factor=number(old/chosen),elapsed_seconds=time.monotonic()-started,
        source_sha256={str(p.relative_to(ROOT)):digest(p) for p in sorted((S15/'results/complement_midpoint').glob('annulus_*.json'))},
        scope='Complete annulus cap-minus-azimuthal-average discrepancy, uniformly in source azimuth. Uses latitude support and positive geometric area, not inverse phase speed. Not the original full-shell BV functional.')
    dump(OUT/(name+'.json'),result);print(json.dumps(result,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--xparts',type=int,default=4);p.add_argument('--wparts',type=int,default=128);a=p.parse_args();run(a.xparts,a.wparts)
