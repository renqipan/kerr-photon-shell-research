"""Complete omitted-domain upper budgets for every stage9 accepted main chart.

The main quadrature is NOT promoted to an interval certificate. Cells proved
entirely inside the declared chart are omitted from this complement integral;
crossing cells are charged in full. Unresolved cells remain upper bounds.
"""
from pathlib import Path
import sys,csv,json,time,argparse
from concurrent.futures import ProcessPoolExecutor
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[0]/'stage9'))
import certified_cover as C
from flint import arb


class OmittedCover(C.Cover):
    def __init__(self,row):
        self.row=row
        super().__init__(row['kappa'],int(float(row['n'])),row['observer'] if row['observer']!='critical' else '47.05859713512008',direct=False)
        if row['observer']=='critical':
            self.angle=(2*arb(3).sqrt()-3).sqrt().acos()+self.eps*arb(row['nu'])
            # On x<1, eta_c>=0 and ell>0, Theta_x>=8h/x>0.
            # The entire declared Z<=24 chart lies on this branch because
            # Theta(1,w)>576 eps for every w in the common band.
            a,l,q=C.B.parameters(self.k,arb(1),C.B.interval(0,arb('.01')))
            assert q+a*a*self.angle.cos()**2-l*l/self.angle.tan()**2>576*self.eps
        self.chartlo=arb(row['coordinate_low']);self.charthi=arb(row['coordinate_high'])
        self.censor_log=min(-80.,float(2*(arb(row['main_area'])*arb('1e-8')).log())-1)

    def classify(self,x,w):
        if self.row['observer']=='critical':
            a,l,q=C.B.parameters(self.k,x,w)
            v=(q+a*a*self.angle.cos()**2-l*l/self.angle.tan()**2)/self.eps
            # The visible main domain is 0<=Z<=24, Z**2=Theta/eps.
            if x.upper()<1 and v.upper()<=self.charthi**2:return 'inside_main'
            if x.lower()>=1 or v.lower()>self.charthi**2:return 'outside_main'
        else:
            v=x/self.eps
            if v.lower()>=self.chartlo and v.upper()<=self.charthi:return 'inside_main'
            if v.upper()<=self.chartlo or v.lower()>=self.charthi:return 'outside_main'
        return 'cross_main'

    def assess(self,path,xl,xh,wl,wh):
        x=C.B.interval(arb(xl).exp(),arb(xh).exp())
        w=C.B.interval(arb(wl).exp(),min(arb(wh).exp(),arb('.01')))
        kind=self.classify(x,w)
        if kind=='inside_main':
            self.calls+=1
            return C.Cell(path,xl,xh,wl,wh,(arb(0),)*6,'inside_declared_main','main')
        cell=super().assess(path,xl,xh,wl,wh)
        cell.region='outside' if kind=='outside_main' else 'boundary'
        # This integral is only an omitted upper budget, not a positive lower
        # bound for the complement when a cell straddles its boundary.
        cell.bounds=tuple(arb(0) if j%2==0 else value for j,value in enumerate(cell.bounds))
        return cell

    def checkpoint(self,tag):
        result=super().checkpoint(tag)
        thin=(arb(self.censor_log)/2).exp()
        # Replace the inherited fixed thin-strip floor by the declared
        # smaller strip; the leaf domain itself starts at censor_log.
        result['w_censor_log']=self.censor_log
        result['censoring_solid_angle_bound']=str(thin)
        for j,key in [(1,'geometry_upper'),(3,'azimuth_average_upper'),(5,'actual_cap_upper')]:
            result[key]=str(sum((v.bounds[j] for v in self.cells.values()),arb(0))+thin)
        name=f'cover_k{float(self.k):g}_n{self.n}_i{float(self.angle*180/self.pi):g}_{tag}'
        (C.OUT/(name+'.json')).write_text(json.dumps(result,indent=2)+'\n')
        return result

    def split(self):
        # A source-phase heuristic proportional to n would spend the budget
        # refining log x while leaving enormous w boxes. This complement
        # integral has no oscillatory source phase: balance the log widths.
        while self.heap:
            _,_,path=C.heapq.heappop(self.heap)
            if path in self.cells:break
        else:return False
        cell=self.cells.pop(path)
        for j,b in enumerate(cell.bounds):self.sum[j]-=b
        xl,xh,wl,wh=cell.xl,cell.xh,cell.wl,cell.wh
        if 4*(xh-xl)>wh-wl:
            mid=(xl+xh)/2;specs=[(xl,mid,wl,wh),(mid,xh,wl,wh)]
        else:
            mid=(wl+wh)/2;specs=[(xl,xh,wl,mid),(xl,xh,mid,wh)]
        for i,spec in enumerate(specs):self.add(self.assess(path+str(i),*spec))
        return True


def run_one(spec):
    index,row,budgets=spec;C.OUT=HERE/'results'/'omissions';C.OUT.mkdir(exist_ok=True)
    cover=OmittedCover(row);start=time.monotonic()
    cover.add(cover.assess('',float(cover.k.log())-1e-12,float(arb(3).log())+1e-12,cover.censor_log,float(arb('.01').log())+1e-12))
    history=[]
    for budget in budgets:
        while len(cover.cells)<budget and cover.split():pass
        history.append(dict(leaves=len(cover.cells),upper=str(sum((v.bounds[1] for v in cover.cells.values()),arb(0))+(arb(cover.censor_log)/2).exp())))
    result=cover.checkpoint(f'omitted_{index:03d}')
    result.update(case_index=index,declared_main_chart={key:row[key] for key in ['kappa','n','observer','nu','coordinate_low','coordinate_high']},
                  partition_split_logx_weight=4,
                  boundary_charged_in_full=True,main_quadrature_interval_certified=False,
                  refinement_history=history,elapsed_seconds=time.monotonic()-start,
                  scope='Upper bound for all single-order rays outside the declared stage9 main chart, including crossing boxes and thin strip; not a full-area certificate for the floating main quadrature.')
    path=C.OUT/f'omitted_{index:03d}.json';path.write_text(json.dumps(result,indent=2)+'\n')
    return index,result['geometry_upper'],time.monotonic()-start


def main():
    p=argparse.ArgumentParser();p.add_argument('--leaves',type=int,nargs='+',default=[2000,8000]);p.add_argument('--workers',type=int,default=4);p.add_argument('--limit',type=int);p.add_argument('--refresh-small',action='store_true');p.add_argument('--refresh-corrected',action='store_true');p.add_argument('--indices',type=int,nargs='+');args=p.parse_args()
    rows=list(csv.DictReader((HERE.parents[0]/'stage9/results/expanded_areas.csv').open()))
    if args.limit:rows=rows[:args.limit]
    specs=[(i,row,args.leaves) for i,row in enumerate(rows)]
    if args.indices is not None:specs=[s for s in specs if s[0] in args.indices]
    if args.refresh_small:
        specs=[s for s in specs if float(s[1]['main_area'])<float(arb(-40).exp())*1e8]
    if args.refresh_corrected:
        specs=[s for s in specs if s[1]['observer']=='critical' or float(s[1]['main_area'])<float(arb(-40).exp())*1e8]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for index,upper,elapsed in pool.map(run_one,specs):
            print('omitted',index,upper,'seconds',round(elapsed,1),flush=True)


if __name__=='__main__':main()
