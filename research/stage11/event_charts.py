"""Validated main-domain quadrature with ordinary or polar-fold event strips.

Both moving t=0,1 roots are certified over an entire label interval. A failed
strip is charged to an independent direct rectangle bound, never dropped.
"""
from pathlib import Path
import sys,csv,json,gzip,time,argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from fold_geometry import B,arb,theta,x_from_fold,slope_bounds,screen_fold_density
from expanded_checks import E,critical_shift
from certified_chart import slope_bounds as ordinary_slopes
HERE=Path(__file__).resolve().parent;OUT=HERE/'results';OUT.mkdir(exist_ok=True)


class Scene:
    def __init__(self,row,sharp=False):
        self.row=row;self.k=arb(row['kappa']);self.eps=(self.k.log()*2/3).exp();self.n=int(float(row['n']))
        self.sharp=sharp
        self.fold=row['observer']=='critical';self.nu=float(row['nu'])
        self.angle=(2*arb(3).sqrt()-3).sqrt().acos()+self.eps*arb(row['nu']) if self.fold else arb(row['observer'])*arb.pi()/180
        if self.fold:self.low=float(row['coordinate_low']);self.high=float(row['coordinate_high'])
        else:
            declared_low=arb(row['coordinate_low']);declared_high=arb(row['coordinate_high'])
            self.low=float(declared_low.log());self.high=float(declared_high.log())
            while arb(self.low).exp().upper()>declared_low.lower():self.low=float(np.nextafter(self.low,-np.inf))
            while arb(self.high).exp().lower()<declared_high.upper():self.high=float(np.nextafter(self.high,np.inf))

    def proposals(self,coords,t,sign):
        coords=np.asarray(coords);physical=coords if self.fold else np.exp(coords)
        with critical_shift(self.nu,float(self.k)):
            return E.event_map(float(self.k),self.n,np.full(len(coords),t),sign,self.row['observer'],physical,order=256)

    def slopes(self,a,b,w,xguess,sign=-1):
        if self.sharp:
            from practical_slopes import jacobian
            m,M,x,Mv=jacobian(self,B.interval(arb(a),arb(b)),w,xguess,sign)
            self._last_Mv=Mv
            try:
                if self.fold:oldm,oldM,oldx=slope_bounds(self.k,B.interval(arb(a),arb(b)),w,self.angle,xguess)
                else:oldm,oldM=ordinary_slopes(self.k,x,w,self.angle);oldx=x
                m=max(m,oldm);M=min(M,oldM);x=x.intersection(oldx)
            except (ValueError,ZeroDivisionError):pass
            return m,M,x
        if self.fold:return slope_bounds(self.k,B.interval(arb(a),arb(b)),w,self.angle,xguess)
        x=self.eps*B.interval(arb(a).exp(),arb(b).exp())
        mw,M=ordinary_slopes(self.k,x,w,self.angle)
        return mw,M,x

    def event(self,u,w,sign,xguess):
        if self.fold:
            x=x_from_fold(self.k,arb(u),w,self.angle,xguess)
            return B.event_field(self.k,x,w,self.angle,sign,theta_override=self.eps*arb(u)**2)[0]
        return B.event_field(self.k,self.eps*arb(u).exp(),w,self.angle,sign)[0]

    def edge(self,a,b,sign,t,wguess,xguess,edge_guess_low,edge_guess_high):
        center=arb(float(wguess));uc=(arb(a)+arb(b))/2
        target=self.n+(0 if sign<0 else 1)-arb('.5')+t
        residual=abs(self.event(uc,center,sign,xguess)-target).upper()
        nominal=max(abs(np.log(edge_guess_low/wguess)),abs(np.log(edge_guess_high/wguess)))
        radius=max(arb('1e-9'),arb(float(2*nominal+1e-8)))
        for _ in range(10):
            w=B.interval((center.log()-radius).exp(),(center.log()+radius).exp())
            mw,M,x=self.slopes(a,b,w,xguess,sign)
            required=((residual+M*(arb(b)-arb(a))/2)/mw).upper()
            if required<radius:
                return B.interval((center.log()-required).exp(),(center.log()+required).exp()),dict(
                    mw=str(mw),M=str(M),residual=str(residual),trial_radius=str(radius),proved_radius=str(required))
            radius=max(radius*2,required*arb('1.2'))
        raise ValueError('Event root trial radius did not close')

    def strip(self,a,b,sign,proposals):
        edges=[];certificates=[]
        for t in [1,0]:
            p=proposals[t]
            edge,cert=self.edge(a,b,sign,t,p[1][0],p[1][1],p[0][0],p[2][0])
            edges.append(edge);certificates.append(cert)
        lower,upper=edges
        if not (upper.upper()<arb('.01') and lower.lower()>0):raise ValueError('Common band clips the complete event strip')
        rectlow=(lower.lower().log()-arb('.08')).exp();recthigh=(upper.upper().log()+arb('.08')).exp()
        loggrid=np.linspace(float(rectlow.log().lower())-1e-12,float(recthigh.log().upper())+1e-12,5)
        minimum=arb('1e100');maximum=arb(0)
        for left,right in zip(loggrid[:-1],loggrid[1:]):
            mw,_,_=self.slopes(a,b,B.interval(arb(left).exp(),arb(right).exp()),proposals[0][1][1],sign)
            minimum=min(minimum,mw)
            if self.sharp:maximum=max(maximum,self._last_Mv)
        w=B.interval(lower.lower(),upper.upper())
        if self.fold:
            Z=B.interval(arb(a),arb(b));x=x_from_fold(self.k,Z,w,self.angle,proposals[0][1][1])
            density=screen_fold_density(self.k,Z,w,self.angle,x);measure=arb(b)-arb(a)
        else:
            x=self.eps*B.interval(arb(a).exp(),arb(b).exp())
            density=B.screen_density(self.k,x,w,self.angle)/2;measure=self.eps*(arb(b).exp()-arb(a).exp())
        if not density>0:raise ValueError('Positive strip density not certified')
        widthlo=max(arb(0),upper.lower()-lower.upper());widthhi=upper.upper()-lower.lower()
        mv_witness=None
        if self.sharp and maximum>0:
            lowmv=max(upper.lower()*(1-(-1/maximum).exp()),lower.lower()*(1/maximum).expm1())
            highmv=min(upper.upper()*(1-(-1/minimum).exp()),lower.upper()*(1/minimum).expm1())
            widthlo=max(widthlo,lowmv.lower());widthhi=min(widthhi,highmv.upper())
            mv_witness=dict(event_derivative_upper=str(maximum),event_derivative_lower=str(minimum),
                            width_lower=str(widthlo),width_upper=str(widthhi))
        return dict(low_hex=a.hex(),high_hex=b.hex(),sign=sign,lower_width=str(lower),upper_width=str(upper),
            rectangle_low=str(rectlow),rectangle_high=str(recthigh),edge_certificates=certificates,
            minimum_event_slope=str(minimum),density=str(density),measure=str(measure),
            area_lower=str((density*measure*widthlo).lower()),area_upper=str((density*measure*widthhi).upper()),
            x_box=str(x),status='certified',mean_value_width=mv_witness)

    def fallback(self,a,b,sign,guess):
        if self.fold:
            Z=B.interval(arb(a),arb(b));w=B.interval(0,arb('.01')).nonnegative_part()
            x=x_from_fold(self.k,Z,w,self.angle,guess)
            area=screen_fold_density(self.k,Z,w,self.angle,x)*arb('.01')*(arb(b)-arb(a))
        else:
            x=self.eps*B.interval(arb(a).exp(),arb(b).exp());w=B.interval(0,arb('.01'))
            area=B.screen_density(self.k,x,w,self.angle)/2*arb('.01')*(x.upper()-x.lower())
        if not area.is_finite() or area.upper()<0:raise ValueError('Fallback strip bound failed')
        return dict(low_hex=a.hex(),high_hex=b.hex(),sign=sign,status='fallback',area_lower='0',area_upper=str(area.upper()))

    def collar(self):
        if self.fold:return arb(0)
        from tail_budgets import necessary_width
        mono=json.loads((OUT/f'time_monotonicity_wide_k{float(self.k):g}.json').read_text())
        assert mono['certified']
        declared_low=arb(self.row['coordinate_low']);declared_high=arb(self.row['coordinate_high']);amount=arb(0)
        for low,high in [(arb(self.low).exp().lower(),declared_low.upper()),(declared_high.lower(),arb(self.high).exp().upper())]:
            x=self.eps*B.interval(low,high)
            width,_=necessary_width(self,x,mono,accurate=False)
            density=B.screen_density(self.k,x,B.interval(0,width).nonnegative_part(),self.angle)
            amount+=density*width*self.eps*(high-low)
        return amount.upper()


def run_case(index,row,bins=1024,sharp=False):
    scene=Scene(row,sharp);grid=np.linspace(scene.low,scene.high,bins+1);middle=(grid[:-1]+grid[1:])/2
    proposals={};start=time.monotonic()
    for sign in [-1,1]:
        for t in [0,1]:
            ends=scene.proposals(grid,t,sign);mids=scene.proposals(middle,t,sign)
            proposals[sign,t]=(ends,mids)
    records=[]
    for i,(a,b) in enumerate(zip(grid[:-1],grid[1:])):
        for sign in [-1,1]:
            prop={}
            for t in [0,1]:
                end,mid=proposals[sign,t]
                prop[t]=[(float(end['w'][i]),float(end['x'][i])),(float(mid['w'][i]),float(mid['x'][i])),(float(end['w'][i+1]),float(end['x'][i+1]))]
            try:record=scene.strip(float(a),float(b),sign,prop)
            except (ValueError,ZeroDivisionError,OverflowError) as error:
                record=scene.fallback(float(a),float(b),sign,prop[0][1][1]);record['reason']=str(error)
            record['bin']=i;records.append(record)
        if i and i%256==0:print('chart',index,i,bins,'seconds',round(time.monotonic()-start,1),flush=True)
    lower=sum((arb(r['area_lower']) for r in records),arb(0)).lower();upper=sum((arb(r['area_upper']) for r in records),arb(0)).upper()
    collar=scene.collar();lower=max(arb(0),lower-collar).lower()
    name=f'main_{index:03d}_b{bins}'+('_sharp' if sharp else '')
    with gzip.open(OUT/(name+'_strips.jsonl.gz'),'wt',newline='\n') as stream:
        for record in records:stream.write(json.dumps(record)+'\n')
    result=dict(case_index=index,scene=row,bins=bins,sharp_derivatives=sharp,strips=len(records),certified_strips=sum(r['status']=='certified' for r in records),
        fallback_strips=sum(r['status']=='fallback' for r in records),label_low_hex=float(scene.low).hex(),label_high_hex=float(scene.high).hex(),
        chart_area_lower=str(lower),chart_area_upper=str(upper),label_rounding_collar_upper=str(collar),
        main_area_lower=str(lower),main_area_upper=None,elapsed_seconds=time.monotonic()-start,
        scope='Validated event-component interval quadrature; fallback boxes retained. A separate residual-main cover is required to exclude or charge additional event components. No source BV certificate.')
    (OUT/(name+'.json')).write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2),flush=True)
    return result


def worker(spec):return run_case(*spec)


def main():
    p=argparse.ArgumentParser();p.add_argument('--indices',type=int,nargs='+',default=[17]);p.add_argument('--bins',type=int,default=1024);p.add_argument('--workers',type=int,default=1);p.add_argument('--missing',action='store_true');p.add_argument('--sharp',action='store_true');args=p.parse_args()
    rows=list(csv.DictReader((HERE.parents[0]/'stage9/results/expanded_areas.csv').open()))
    suffix='_sharp' if args.sharp else ''
    indices=[i for i in args.indices if not args.missing or not (OUT/f'main_{i:03d}_b{args.bins}{suffix}.json').exists()]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:list(pool.map(worker,[(i,rows[i],args.bins,args.sharp) for i in indices]))


if __name__=='__main__':main()
