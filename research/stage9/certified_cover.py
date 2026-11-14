"""Complete finite-domain outer budget, by adaptive interval rectangles.

Every leaf is included, excluded, or explicitly unresolved. There is no
interpolation error estimate and no assumption that a sampling grid covers the
domain. The remaining thin w strip has an analytical whole-screen bound.
Unresolved cells can make the certified budget broad: breadth is never hidden.
"""
import argparse,csv,gzip,heapq,json,time
from dataclasses import dataclass
import ball_kerr as B
from ball_kerr import arb,acb,ctx,np
ROOT=B.HERE;OUT=ROOT/'results'


def nonnegative_bounds(a):
    if not a.is_finite():raise ValueError('Nonfinite enclosure')
    return max(arb(0),a.lower()),max(arb(0),a.upper())


@dataclass
class Cell:
    path:str
    xl:float
    xh:float
    wl:float
    wh:float
    bounds:tuple
    status:str
    region:str


class Cover:
    def __init__(self,k,n,degree,offset='0',direct=True):
        self.k=arb(str(k));self.n=n;self.angle=arb(str(degree))*arb.pi()/180
        self.offset=arb(str(offset));self.direct=direct;self.cap=arb('0.4')
        self.coscap=self.cap.cos();self.pi=arb.pi();self.calls=0;self.failures={}
        self.eps=(self.k.log()*arb(2)/3).exp()
        self.sum=[arb(0) for _ in range(6)];self.cells={};self.heap=[];self.serial=0

    def fallback_area(self,x,w,l):
        dx=x.upper()-x.lower();dw=w.upper()-w.lower()
        # Integral h/x dx on the entire x interval, enlarged by the universal
        # exact tube Jacobian bound 100 h/x on the physical shell subset.
        I=dx+self.k*self.k/2*(1/x.lower()**2-1/x.upper()**2)
        A=100*I*dw;span=l.upper()-l.lower()
        return arb('0.008')*(A*span).sqrt()

    def assess(self,path,xl,xh,wl,wh):
        self.calls+=1
        xlo,xhi=arb(xl).exp(),arb(xh).exp();wlo,whi=arb(wl).exp(),arb(wh).exp()
        if wlo>arb('0.01'):
            return Cell(path,xl,xh,wl,wh,(arb(0),)*6,'outside_band','outside')
        if whi>arb('0.01'):whi=arb('0.01')
        x=B.interval(xlo,xhi);w=B.interval(wlo,whi)
        volume=(xhi-xlo)*(whi-wlo)
        a,l,q=B.parameters(self.k,x,w);theta=q+a*a*self.angle.cos()**2-l*l/self.angle.tan()**2
        X=x/self.eps
        region='main' if X.lower()>=arb('0.2') and X.upper()<=72 else ('outside' if X.upper()<=arb('0.2') or X.lower()>=72 else 'boundary')
        zeros=(arb(0),)*6
        if q<0 or theta<0:return Cell(path,xl,xh,wl,wh,zeros,'invisible',region)
        upper=self.fallback_area(x,w,l).upper()
        area=None
        if q>0 and theta>0:
            try:
                density=B.screen_density(self.k,x,w,self.angle)
                area=nonnegative_bounds(density*volume)
                upper=min(upper,area[1])
            except (ValueError,ZeroDivisionError):pass
        unknown=(arb(0),upper,arb(0),upper*self.cap/self.pi,arb(0),upper)
        try:
            base=B.angular_base(self.k,x,w,clip_physical=True)
            necessary=B.time_envelope(self.k,x,w)/base['T']
            if necessary.upper()<self.n-1 or necessary.lower()>self.n+1:
                return Cell(path,xl,xh,wl,wh,zeros,'reference_excluded',region)
            N=B.N_meanvalue(self.k,x,w)
            if N.upper()<self.n-1 or N.lower()>self.n+1:
                return Cell(path,xl,xh,wl,wh,zeros,'event_excluded',region)
            if q.lower()<=0 or theta.lower()<=0 or area is None:
                return Cell(path,xl,xh,wl,wh,unknown,'visibility_boundary',region)
            ad=B.angular(self.k,x,w,self.angle)
            bounds=[arb(0) for _ in range(6)];statuses=[]
            for sign in [-1,1]:
                j=0 if sign<0 else 1
                q0=ad['qminus'] if sign<0 else 1-ad['qminus']
                t=N+q0-(self.n+j-arb('0.5'))
                if t.upper()<0 or t.lower()>1:statuses.append('excluded');continue
                if not (t.lower()>=0 and t.upper()<=1):
                    bounds[1]+=upper/2;bounds[3]+=upper/2*self.cap/self.pi;bounds[5]+=upper/2
                    statuses.append('event_boundary');continue
                lo,hi=area[0]/2,upper/2;bounds[0]+=lo;bounds[1]+=hi
                try:
                    amp=B.polar_amplitude(ad,t);sn=(1-ad['up']*amp.sin()**2).sqrt()
                    if sn.upper()<=self.coscap.lower():avlo=avhi=arb(0)
                    else:
                        avhi=(self.coscap/sn.upper()).acos().upper()/self.pi
                        avlo=(self.coscap/sn.lower()).acos().lower()/self.pi if sn.lower()>self.coscap.upper() else arb(0)
                    bounds[2]+=lo*avlo;bounds[3]+=hi*avhi
                except (ValueError,ZeroDivisionError):
                    bounds[3]+=hi*self.cap/self.pi
                if self.direct:
                    try:
                        roots=B.real_roots(B.coefficients(self.k,x,w))
                        dot,phase=B.cap_dot(self.k,x,w,self.angle,sign,self.n,t,ad,roots,self.offset)
                        if dot.lower()>=self.coscap.upper():bounds[4]+=lo;bounds[5]+=hi;statuses.append('cap_inside')
                        elif dot.upper()<self.coscap.lower():statuses.append('cap_outside')
                        else:bounds[5]+=hi;statuses.append('cap_boundary')
                    except (ValueError,ZeroDivisionError):
                        bounds[5]+=hi;statuses.append('cap_unresolved')
                else:bounds[5]+=hi;statuses.append('no_direct_cap')
            return Cell(path,xl,xh,wl,wh,tuple(bounds),'|'.join(statuses),region)
        except (ValueError,ZeroDivisionError,OverflowError) as exc:
            message=str(exc);self.failures[message]=self.failures.get(message,0)+1
            return Cell(path,xl,xh,wl,wh,unknown,'unresolved:'+message,region)

    def add(self,cell):
        self.cells[cell.path]=cell
        for j,b in enumerate(cell.bounds):self.sum[j]+=b
        geometry=float(cell.bounds[1]-cell.bounds[0]);source=float(cell.bounds[5]-cell.bounds[4])
        average=float(cell.bounds[3]-cell.bounds[2])
        priority=max(geometry,source*4 if self.direct else 0,average*10)
        self.serial+=1
        if priority>0:heapq.heappush(self.heap,(-priority,self.serial,cell.path))

    def split(self):
        while self.heap:
            _,_,path=heapq.heappop(self.heap)
            if path in self.cells:break
        else:return False
        cell=self.cells.pop(path)
        for j,b in enumerate(cell.bounds):self.sum[j]-=b
        xl,xh,wl,wh=cell.xl,cell.xh,cell.wl,cell.wh
        if (xh-xl)*self.n>wh-wl:
            mid=(xl+xh)/2;specs=[(xl,mid,wl,wh),(mid,xh,wl,wh)]
        else:
            mid=(wl+wh)/2;specs=[(xl,xh,wl,mid),(xl,xh,mid,wh)]
        for i,spec in enumerate(specs):self.add(self.assess(path+str(i),*spec))
        return True

    def checkpoint(self,tag):
        # Re-sum nonnegative leaves to avoid cancellation losses in an update sum.
        sums=[sum((c.bounds[j] for c in self.cells.values()),arb(0)) for j in range(6)]
        censor=arb(-40).exp() # w<exp(-80); global strip Omega<=sqrt(W)
        result=dict(kappa=str(self.k),integer_order=self.n,inclination_degree=str(self.angle*180/self.pi),
            observer_azimuth_offset=str(self.offset),precision_bits=ctx.prec,leaves=len(self.cells),
            function_calls=self.calls,w_censor_log=-80,censoring_solid_angle_bound=str(censor),
            domain_logx=[min(c.xl for c in self.cells.values()),max(c.xh for c in self.cells.values())],
            domain_logw=[min(c.wl for c in self.cells.values()),max(c.wh for c in self.cells.values())],direct_cap_evaluated=self.direct,
            geometry_lower=str(sums[0]),geometry_upper=str(sums[1]+censor),
            azimuth_average_lower=str(sums[2]),azimuth_average_upper=str(sums[3]+censor),
            actual_cap_lower=str(sums[4]),actual_cap_upper=str(sums[5]+censor),
            enclosure_kind='Outward ball arithmetic plus positive-cell coverage and analytic thin-strip bound',
            narrow_error_functional_certificate=False,
            scope='Full eta_c>=0 shell, w<=.01, Ro30, Rs10, both signs; unresolved cells explicitly charged',
            status_counts={},region_budgets={},evaluation_failures=self.failures)
        for c in self.cells.values():result['status_counts'][c.status]=result['status_counts'].get(c.status,0)+1
        for region in ['main','boundary','outside']:
            selected=[c for c in self.cells.values() if c.region==region]
            result['region_budgets'][region]=dict(geometry_lower=str(sum((c.bounds[0] for c in selected),arb(0))),
                geometry_upper=str(sum((c.bounds[1] for c in selected),arb(0))),leaves=len(selected))
        name=f'cover_k{float(self.k):g}_n{self.n}_i{float(self.angle*180/self.pi):g}_{tag}'
        (OUT/(name+'.json')).write_text(json.dumps(result,indent=2)+'\n')
        with gzip.open(OUT/(name+'_leaves.csv.gz'),'wt',newline='') as f:
            writer=csv.writer(f,lineterminator='\n');writer.writerow(['path','logx_low_hex','logx_high_hex','logw_low_hex','logw_high_hex',
                'geometry_lower_ball','geometry_upper_ball','average_lower_ball','average_upper_ball','source_lower_ball','source_upper_ball','status','region'])
            for c in sorted(self.cells.values(),key=lambda v:v.path):writer.writerow([c.path,*[v.hex() for v in [c.xl,c.xh,c.wl,c.wh]],
                *[v.str(45,more=True) for v in c.bounds],c.status,c.region])
        return result


def main():
    p=argparse.ArgumentParser();p.add_argument('--kappa',default='.001');p.add_argument('--n',type=int,default=20)
    p.add_argument('--inclination',default='60');p.add_argument('--leaves',type=int,nargs='+',default=[4000,16000])
    p.add_argument('--tag',default='ball')
    p.add_argument('--resume',help='Existing leaf CSV.gz from this scene; all bounds are retained and refined')
    p.add_argument('--no-direct',action='store_true');args=p.parse_args()
    cover=Cover(args.kappa,args.n,args.inclination,direct=not args.no_direct)
    # The physical eta_c>=0 shell lies in kappa<x<3. Slightly enlarge rounded
    # logarithmic endpoints and retain every cell of the enlarged rectangle.
    xl=float(cover.k.log())-1e-12;xh=float(arb(3).log())+1e-12
    if args.resume:
        with gzip.open(args.resume,'rt') as f:
            for row in csv.DictReader(f):
                specs=[float.fromhex(row[key]) for key in ['logx_low_hex','logx_high_hex','logw_low_hex','logw_high_hex']]
                bounds=tuple(arb(row[key]) for key in ['geometry_lower_ball','geometry_upper_ball','average_lower_ball','average_upper_ball','source_lower_ball','source_upper_ball'])
                cover.add(Cell(row['path'],*specs,bounds,row['status'],row['region']))
        cover.calls=2*len(cover.cells)-1
    else:cover.add(cover.assess('',xl,xh,-80.,float(arb('0.01').log())+1e-12))
    start=time.monotonic();last=start
    for budget in args.leaves:
        while len(cover.cells)<budget and cover.split():
            if time.monotonic()-last>20:
                print('cover',len(cover.cells),'seconds',round(time.monotonic()-start,1),'bounds',[str(v) for v in cover.sum],flush=True);last=time.monotonic()
        result=cover.checkpoint(args.tag+'_'+str(budget))
        print('checkpoint',budget,'seconds',time.monotonic()-start,'geometry',result['geometry_lower'],result['geometry_upper'],
            'cap',result['actual_cap_lower'],result['actual_cap_upper'],flush=True)


if __name__=='__main__':main()
