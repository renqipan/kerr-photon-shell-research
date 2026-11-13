"""Audit the differentiated tail lemma and practical omitted-area quadrature."""
from single_order import *
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'


def main():
    rows=[];tails=[]
    for k in [1e-6,1e-9]:
        eps=k**(2/3);b=k**(1/3)
        for X in np.geomspace(.04,300,36):
            x=eps*X;h=x+k*k/x**2
            if h>.005:continue
            for s in [1.,2.,4.]:
                delta=cubic_width(X,s);ld=np.log(delta);Jd=leading_phase(X,delta)[2]
                model=-delta*Jd/b
                for label in ['60','critical']:
                    angle=np.pi/3 if label=='60' else ISTAR
                    Theta=theta_stable(k,x,eps*eps*delta,angle,0. if label=='critical' else None)
                    if Theta<=0:continue
                    Z=np.array([np.sqrt(Theta/eps)]) if label=='critical' else None
                    data=fields(k,np.array([X]),np.array([ld]),angle,Z,256)
                    for sign in [-1,1]:
                        qg=data['qmg'] if sign<0 else -data['qmg'];D=data['Ng']+qg
                        val=-D[1,0]
                        if label=='critical':val+=D[0,0]*data['Thg'][1,0]/data['Thg'][0,0]
                        lower=1/(T0*124**1.5*np.sqrt(h+eps*np.sqrt(delta)))
                        rows.append([k,X,s,delta,label,sign,h,val,model,val/model-1,lower])
                        assert val>lower
    save('uniform_log_derivative_tail_audit.csv',['kappa','X','scaled_s','delta','observer','sign','h',
        'minus_event_logw_derivative','model_minus_logw_derivative','relative_difference','conservative_positive_test_bound'],rows)
    old=list(csv.DictReader((OUT/'single_order_finite.csv').open()))
    for label in ['60','critical']:
        r=next(r for r in old if float(r['kappa'])==.001 and int(r['n'])==20 and r['observer']==label)
        fine=cumulative_tail(.001,20,label,float(r['x_omitted_low']),float(r['x_omitted_high']),nodes=1025,xorder=256)
        coarse=float(r['omitted_cumulative_area_bound']);area=float(r['solid_angle'])
        tails.append([.001,20,label,coarse,fine,abs(coarse-fine)/area])
    save('omitted_tail_quadrature_refinement.csv',['kappa','n','observer','tail513_128','tail1025_256',
        'difference_div_main_single_order_area'],tails)
    result=dict(log_derivative_points=len(rows),all_positive_test_bounds_passed=True,
        max_local_model_derivative_relative_difference=max(abs(r[-2]) for r in rows),
        max_tail_refinement_difference_div_main_area=max(r[-1] for r in tails),
        scope='Finite audit of analytic derivative and tail formulas; does not turn a grid into a uniform proof or an interval certificate.')
    assert result['max_tail_refinement_difference_div_main_area']<1e-6
    (OUT/'tail_audit_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
