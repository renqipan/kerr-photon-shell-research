"""Full-shell fixed-observer solid angles; no source filter in this module.

Widths below exp(-580) are censored and replaced by that upper bound.
The analytic whole-screen strip estimate bounds their total area by exp(-290).
"""
from pathlib import Path
import sys,csv,json,argparse,time
sys.path.insert(0,str(Path(__file__).resolve().parent.parents[0]/'stage6'))
from critical_screen import *
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)
FLOOR=580.


def save(name,head,rows):
    with (OUT/name).open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow(head);z.writerows(rows)


def theta_stable(k,x,w,angle,nu=None):
    if nu is not None:return stable_theta(k,x,w,nu)
    r=1+x;z=k*k/x**2;a,l,q,dl,dq=parameters(k,x,w)
    qdiff=(8*x+6*x*x-x**4-4*z*r**3+3*k*k)/(a*a)+dq
    ldiff=(2*k*k/(1+a)-x*x+k*k+2*k*k/x)/a+dl
    base=3+np.cos(angle)**2-4/np.tan(angle)**2
    return base+qdiff-k*k*np.cos(angle)**2-ldiff*(l+2)/np.tan(angle)**2


def screen_density(k,x,w,angle,nu=None):
    a,l,q,_,_=parameters(k,x,w);R=30.;r=1+x;h=x+k*k/x**2
    S=R*R+a*a*np.cos(angle)**2;D=(R-1)**2-k*k
    AA=(R*R+a*a)**2-a*a*D*np.sin(angle)**2;P=R*R+a*a-a*l
    RR=P*P-D*(q+(l-a)**2);Theta=theta_stable(k,x,w,angle,nu)
    C=S*np.sqrt(D)/(np.sqrt(AA)*np.sin(angle));alpha=-C*l/np.sqrt(RR)
    beta2=D*np.maximum(Theta,0.)/RR
    W=(R*R+a*a)*P+a*D*(l-a*np.sin(angle)**2)
    numerator=C*np.sqrt(D)*W/(2*RR*RR)
    tubejac=8*r**1.5*h/(a*x)*(1+w*x/(2*r**1.5))*(1+3*w*x/(8*h*np.sqrt(r)))
    result=2*numerator*tubejac/np.sqrt(np.maximum(Theta,1e-300))/(1+alpha*alpha+beta2)**1.5
    return result,Theta,numerator,tubejac


def logwidth(k,x,s):
    target=s/k**(1/3)
    lo=-np.log(.01)
    if duration(k,x,.01,Rin=30.,Rout=10.)>=target:return lo,False
    if duration(k,x,np.exp(-FLOOR),Rin=30.,Rout=10.)<target:return FLOOR,True
    root=optimize.brentq(lambda t:duration(k,x,np.exp(-t),Rin=30.,Rout=10.)-target,lo,FLOOR,xtol=2e-10)
    return root,False


class FullWidths:
    def __init__(self,k,levels=(2.,2.2,4.),nodes=769,cache=True):
        self.k=k;self.levels=levels;lo,hi=shell_bounds(k)
        self.logx=np.linspace(np.log(lo*(1+1e-9)),np.log(hi*(1-1e-9)),nodes)
        name=f'full_widths_k{k:g}_n{nodes}.csv';path=OUT/name
        if cache and path.exists():data=np.genfromtxt(path,delimiter=',',skip_header=1)
        else:
            data=[]
            for t in self.logx:
                values=[logwidth(k,np.exp(t),s) for s in levels]
                data.append([t,*[z[0] for z in values],*[int(z[1]) for z in values]])
            save(name,['log_x',*['minus_log_w_s'+str(s) for s in levels],*['censored_s'+str(s) for s in levels]],data)
            data=np.array(data)
        assert len(data)==nodes and np.max(abs(data[:,0]-self.logx))<1e-12
        self.spl=[interpolate.CubicSpline(self.logx,data[:,j+1]) for j in range(len(levels))]
        self.censored=np.sum(data[:,1+len(levels):],axis=0).astype(int)

    def width(self,x,s):
        return np.exp(-np.minimum(FLOOR,self.spl[self.levels.index(s)](np.log(x))))

    def edges(self,angle,u,s,nu=None):
        def f(t):
            x=np.exp(t);return theta_stable(self.k,x,u*self.width(x,s),angle,nu)
        ts=np.linspace(self.logx[0],self.logx[-1],257);v=[f(t) for t in ts]
        edges=[optimize.brentq(f,l,h,xtol=1e-13) for l,h,fl,fh in zip(ts[:-1],ts[1:],v[:-1],v[1:]) if fl*fh<0]
        if len(edges)!=2:raise ValueError(('Expected two full-shell visibility roots',self.k,angle,s,u,edges))
        return np.exp(edges)


def finite_measure(band,angle,s,nu=None,order=160,w_order=12):
    z,b=gauss(order);us,bs=gauss(w_order);vals=[];nodes=[]
    for u in (us+1)/2:
        lo,hi=band.edges(angle,u,s,nu);v=(z+1)/2
        x=lo*np.exp(np.log(hi/lo)*np.sin(np.pi*v/2)**2)
        dx=x*np.log(hi/lo)*np.pi/2*np.sin(np.pi*v)
        whi=band.width(x,s);w=u*whi
        den,Theta,_,_=screen_density(band.k,x,w,angle,nu)
        if np.any(Theta<=0):raise ValueError('Unresolved visibility edge')
        vals.append(np.dot(b,den*dx*whi)/2)
        # A diagnostic subset; all quadrature nodes contribute to the integral.
        nodes.extend([[band.k,float(np.rad2deg(angle)),s,u,lo,hi,x[j],w[j],den[j],Theta[j]]
            for j in range(0,len(x),max(1,len(x)//16))])
    return np.dot(bs,vals)/2,nodes


def full_critical_limit(s,nu,order=192,upper=150.):
    edge=optimize.brentq(lambda X:Afunc(X)+THETA_DERIV*nu,.01,100.)
    z,b=gauss(order);t=np.sqrt(upper-edge)*(z+1)/2;X=edge+t*t
    quotient=8+4*(X+edge)/(X*X*edge*edge)
    f=np.array([(v+v**-2)/v*cubic_width(v,s) for v in X])
    value=16*np.pi*T0*kernel_prefactor()*np.sqrt(upper-edge)*np.dot(b,f/np.sqrt(quotient))
    # For X>=upper>=max(2,gamma*abs(nu)), G>=4X and the tail is <=F-tail/(2sqrt(upper)).
    assert upper>=max(2.,THETA_DERIV*abs(nu))
    tail=kernel_prefactor()/(2*np.sqrt(upper))*tail_bound(s,upper)
    return value,tail,edge


def main(ks=(.001,.0001,1e-6,1e-8)):
    start=time.monotonic();rows=[];nodes=[];limits=[];conv=[]
    for s in [2.,2.2,4.]:
        F=limiting_measure(s,order=384)[0]
        for nu in [-.1,0.,.1]:
            value,tail,edge=full_critical_limit(s,nu)
            fine=full_critical_limit(s,nu,order=384)[0]
            limits.append([s,nu,value,tail,edge,value/fine-1])
    save('full_critical_limit.csv',['s','nu','Phi','tail_upper_bound','X_edge','relative_192_384'],limits)
    for k in ks:
        band=FullWidths(k,cache=False)
        for label in ['30','60','80','critical_minus','critical','critical_plus']:
            nu={'critical_minus':-.1,'critical':0.,'critical_plus':.1}.get(label)
            angle=np.deg2rad(float(label)) if nu is None else ISTAR+k**(2/3)*nu
            for j,s in enumerate(band.levels):
                omega,pts=finite_measure(band,angle,s,nu);nodes.extend(pts)
                if nu is None:
                    power=2.;target=limiting_kernel(angle)*limiting_measure(s,order=192)[0]
                else:
                    power=5/3;target=next(r[2] for r in limits if r[0]==s and r[1]==nu)
                radius=np.exp(-FLOOR/2)
                resolved=omega>100*radius
                rows.append([k,label,s,float(np.rad2deg(angle)),power,omega,omega/k**power,target,
                    omega/k**power/target-1 if target else np.nan,int(band.censored[j]),radius,resolved])
        print('Full shell',k,'elapsed',time.monotonic()-start,flush=True)
    save('full_screen_finite.csv',['kappa','observer','s','inclination_deg','normalization_power','solid_angle',
        'normalized_solid_angle','limiting_normalized_solid_angle','relative_limit_difference','censored_training_points',
        'censoring_absolute_area_bound','resolved_above_censoring_bound'],rows)
    save('full_screen_quadrature_samples.csv',['kappa','inclination_deg','s','w_fraction','visible_x_low','visible_x_high',
        'x','w','solid_density','Theta'],nodes)
    # Independent changes in quadrature order and width-training resolution.
    for k in [.001,1e-6]:
        fine=FullWidths(k,nodes=1537,cache=False)
        for label,angle,nu in [('60',np.deg2rad(60.),None),('critical',ISTAR,0.)]:
            for s in [2.,4.]:
                value,_=finite_measure(fine,angle,s,nu,order=256,w_order=20)
                old=next(r for r in rows if r[0]==k and r[1]==label and r[2]==s)
                conv.append([k,label,s,old[5],value,old[5]/value-1])
    save('full_screen_convergence.csv',['kappa','observer','s','omega160_769','omega256_1537','relative_difference'],conv)
    assert max(abs(r[-1]) for r in conv)<1e-5
    assert max(abs(r[-1]) for r in limits)<1e-7
    (OUT/'full_screen_validation.json').write_text(json.dumps(dict(
        max_refinement_difference=max(abs(r[-1]) for r in conv),
        max_critical_limit_quad_difference=max(abs(r[-1]) for r in limits),
        censoring_width_floor=float(np.exp(-FLOOR)),censoring_solid_angle_bound=float(np.exp(-FLOOR/2)),
        scope='Full eta_c>=0 common tube w<=.01, Ro30 ZAMO, Rs10, no source; below-threshold values may be censoring upper replacements.'
    ),indent=2)+'\n')


if __name__=='__main__':main()
