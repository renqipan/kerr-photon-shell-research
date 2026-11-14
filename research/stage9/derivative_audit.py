"""Independent MP algebra audit of the direct full-shell derivative proof.

These finite checks do not establish uniformity; the inequalities in the proof
record do. Includes c0>0 outer-root configurations absent from stage8's solver.
"""
from pathlib import Path
import sys,csv,json
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'
sys.path.insert(0,str(ROOT.parents[0]/'stage1'/'vendor'))
import mpmath as mp
mp.mp.dps=90


def audit(h,xi,u):
    x=h*xi;z=h*(1-xi);r=1+x;omega=u*u*(u+1)/(u+xi);w=h*h*omega
    k2=h**3*xi**2*(1-xi)
    Q=1+(x**3-7*x*x)/4+k2
    c2=4*r*h-w*mp.sqrt(r)*(x+4)-w*w
    c1=-2*r**mp.mpf('1.5')*(x+2)*w-2*x*w*w
    c0=-4*r**mp.mpf('1.5')*x*(1-z)*w+Q*w*w
    def f(v):return h*v**4+4*r*v**3+c2/h*v*v+c1/(h*h)*v+c0/(h**3)
    lower=u/3;upper=4*u
    assert f(lower)<0 and f(upper)>0
    for _ in range(310):
        middle=(lower+upper)/2
        if f(middle)>0:upper=middle
        else:lower=middle
    rho=h*(lower+upper)/2;S=rho+h;q=rho/S;t=rho/(rho+x)
    A=4*rho**3+12*r*rho*rho+2*c2*rho+c1
    B=6*rho*rho+12*r*rho+c2
    c2d=-w*mp.sqrt(r)*(x+4)-2*w*w
    c1d=-2*r**mp.mpf('1.5')*(x+2)*w-4*x*w*w
    c0d=-4*r**mp.mpf('1.5')*x*(1-z)*w+2*Q*w*w
    rd=-(c2d*rho*rho+c1d*rho+c0d)/A
    Ad=2*B*rd+2*c2d*rho+c1d;Bd=(12*rho+12*r)*rd+c2d
    a=A/(4*r*rho*S);bb=B/(4*r*S);d=2+q-t
    G=2*(1+2*q)/d-t
    ratios=[abs(a-d)/S,abs(bb-(1+2*q))/S,abs(rd/rho-1/d)/S,
        abs(Ad/(4*r*rho*S)-G)/S,abs(Bd/(4*r*rho)-3/d)/S]
    if S<=mp.mpf(2)**-20:
        assert all(value<=bound for value,bound in zip(ratios,[32,8,64,512,256]))
        assert Ad>=r*rho*S and Bd>=2*r*rho
    return [mp.nstr(v,45) for v in [h,xi,u,w,rho,S,*ratios,Ad/(r*rho*S),Bd/(r*rho)]]+[int(c0>0)]


def main():
    rows=[]
    for h in [mp.mpf(2)**-26,mp.mpf('1e-12'),mp.mpf(2)**-65]:
        for xi in [mp.mpf('1e-20'),mp.mpf('1e-8'),mp.mpf('.01'),mp.mpf('.5'),mp.mpf('.99'),1-mp.mpf('1e-8'),1-mp.mpf('1e-20')]:
            for u in [mp.mpf('1e-24'),mp.mpf('1e-12'),mp.mpf('1e-4'),mp.mpf('.1'),mp.mpf(1),mp.mpf(8),mp.mpf(32)]:
                rows.append(audit(h,xi,u))
    with (OUT/'direct_coefficient_MP90.csv').open('w',newline='') as f:
        wr=csv.writer(f,lineterminator='\n');wr.writerow(['h','xi','model_u','w','exact_outer_root','S',
            'a_error_div_S','b_error_div_S','root_log_derivative_error_div_S',
            'A_dot_error_div_S','B_dot_error_div_S','A_dot_over_r_rho_S','B_dot_over_r_rho','c0_positive']);wr.writerows(rows)
    summary=dict(points=len(rows),precision_digits=90,c0_positive_outer_root_cases=sum(r[-1] for r in rows),
        maximum_normalized_coefficient_errors=[max(float(r[j]) for r in rows) for j in range(6,11)],
        analytical_bounds=[32,8,64,512,256],
        scope='Independent finite algebra audit including degenerate paths; uniform proof is in the derivation note, not inferred from this grid.')
    (OUT/'derivative_audit_validation.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
