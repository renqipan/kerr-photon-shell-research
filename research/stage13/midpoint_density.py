"""Cancel source phase speed analytically before interval evaluation.

Existing validated midpoint root rectangles are reused. New evaluations
integrate only the finite radial-time derivative, never a source-phase
pole. Failed new evaluations retain the original positive product bound.
This certifies M_D and its posterior prediction error, NOT E_mid.
"""
from bootstrap import *
import csv,time,argparse
from event_charts import Scene
from fold_geometry import x_from_fold,parameter_derivatives,screen_fold_density
from event_derivatives import derivative
from interval_jets import jet

def inherited(record):
    return B.interval(arb(record['lower']).lower(),arb(record['upper']).upper())/arb('.8')*arb(record['phase_speed'])

def evaluate(scene,r):
    a,b=[arb(float.fromhex(r[k])) for k in ['y_low_hex','y_high_hex']]
    u=24*B.interval(a,b)
    cert=r['root_certificate'];radius=arb(cert['proved_radius']).upper();wc=arb(cert['w_center'])
    required=(arb(cert['residual'])+arb(cert['M'])*(arb(cert['u_cert_high'])-arb(cert['u_cert_low']))/2)/arb(cert['mw'])
    assert required.upper()<arb(cert['trial_radius']).lower() and arb(cert['mw'])>0
    # Nominal dyadic endpoints must lie inside the certified label domain.
    assert 24*a>=arb(cert['u_cert_low']).upper() and 24*b<=arb(cert['u_cert_high']).lower()
    w=B.interval((wc.log()-radius).exp().lower(),(wc.log()+radius).exp().upper())
    x=x_from_fold(scene.k,u,w,scene.angle,number(r['x_box']))
    d=parameter_derivatives(scene.k,x,w,scene.angle)
    ev=derivative(scene.k,x,w,scene.angle,r['sign'],-d['tv']/d['tx'],w,jet(scene.eps.sqrt()*u))
    if not ev<0:raise ValueError('Time-derivative ball does not certify negative event slope')
    density=screen_fold_density(scene.k,u,w,scene.angle,x)*w/(-ev)
    assert density>0 and density.is_finite()
    amount=density*24*(b-a)
    return amount,dict(u_exact=encode(u),x_exact=encode(x),w_exact=encode(w),event_derivative_exact=encode(ev),density_exact=encode(density))

def run(limit=None):
    start=time.monotonic();allcells=rows(STAGE12/'results/cap_refined_s512_cells.jsonl.gz')
    original=[r for r in allcells if r['kind']=='mid']
    row=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17];scene=Scene(row)
    records=[];failures={};oldlo=oldhi=arb(0)
    # Keep the entire domain even in pilot mode: unevaluated leaves retain
    # their inherited bounds and are explicitly labelled.
    for j,r in enumerate(original):
        old=inherited(r);oldlo+=old.lower();oldhi+=old.upper();record=dict(tile=r['tile'],path=r['path'],sign=r['sign'],
            y_low_hex=r['y_low_hex'],y_high_hex=r['y_high_hex'],old_lower=str(max(arb(0),old.lower())),old_upper=str(old.upper()),status='inherited')
        lo=max(arb(0),old.lower());hi=old.upper()
        if limit is None or j<limit:
            try:
                new,witness=evaluate(scene,r)
                lo=max(lo,new.lower());hi=min(hi,new.upper())
                if lo>hi:raise RuntimeError('Disjoint new and inherited density certificates; stop instead of retaining a contradictory bound')
                record.update(status='new_time_derivative',witness=witness,new_lower=str(new.lower()),new_upper=str(new.upper()))
            except (ValueError,ZeroDivisionError,OverflowError,AssertionError) as error:
                text=str(error) or type(error).__name__;failures[text]=failures.get(text,0)+1;record.update(status='retained_failure',reason=text)
        record.update(lower=str(lo),upper=str(hi));records.append(record)
        if j%128==0:print('midpoint density',j,len(original),'seconds',round(time.monotonic()-start,1),flush=True)
    lower=sum((arb(r['lower']) for r in records),arb(0)).lower();upper=sum((arb(r['upper']) for r in records),arb(0)).upper()
    v=load(STAGE12/'results/validation.json');g=load(PREV/'results/validation.json')['critical']
    gl=arb(g['full_lower']).lower();gu=arb(g['full_upper']).upper()
    # Two independent exact quantities, each enclosed. This is an error
    # bound for M_D, not the integral of the absolute pointwise deviation.
    error=max(abs(gu-lower).upper(),abs(upper-gl).upper())
    center=(lower+upper)/2;center_error=max(abs(gu-center).upper(),abs(center-gl).upper())
    result=dict(case_index=17,complete_declared_main=True,original_midpoint_deviation_functional_certified=False,
        original_leaves=len(records),new_time_derivative_leaves=sum(r['status']=='new_time_derivative' for r in records),failures_retained=failures,
        midpoint_lower=str(lower),midpoint_upper=str(upper),inherited_product_lower=str(oldlo.lower()),inherited_product_upper=str(oldhi.upper()),
        full_geometry_lower=str(gl),full_geometry_upper=str(gu),exact_predictor_error_upper=str(error),
        exact_predictor_relative_error_upper=str((error/gl).upper()),reported_center=str(center),reported_center_error_upper=str(center_error),
        reported_center_relative_error_upper=str((center_error/gl).upper()),elapsed_seconds=time.monotonic()-start,
        input_sha256={str(p.relative_to(HERE.parent)):digest(p) for p in [STAGE12/'results/cap_refined_s512_cells.jsonl.gz',PREV/'results/validation.json']},
        limitation='Posterior error of the exact declared-main midpoint predictor using the complete geometric area enclosure. Does not certify the original absolute-deviation functional or an asymptotic rate.')
    stem='midpoint_pilot' if limit is not None else 'midpoint_density'
    with gzip.open(OUT/(stem+'_cells.jsonl.gz'),'wt') as stream:
        for r in records:stream.write(json.dumps(r)+'\n')
    dump(OUT/(stem+'.json'),result);print(json.dumps(result,indent=2),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--limit',type=int);a=p.parse_args();run(a.limit)
