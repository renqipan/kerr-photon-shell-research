"""Complete residual-main coverage after validated event-strip quadrature.

No assertion of global event monotonicity is made. All possible rays outside
the verified monotonic rectangles are charged by the independent 2D kernel.
The previously certified complement budget is added separately.
"""
from pathlib import Path
import sys,json,csv,gzip,bisect,time,argparse
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'stage10'))
from omitted_domains import OmittedCover,C,arb
from event_charts import Scene,OUT as STAGE_OUT
from fold_geometry import theta


class MainResidual(OmittedCover):
    def __init__(self,row,index,bins):
        super().__init__(row);self.scene=Scene(row);self.index=index;self.bins=bins
        self.chart_file=STAGE_OUT/f'main_{index:03d}_b{bins}.json'
        self.chart=json.loads(self.chart_file.read_text())
        with gzip.open(self.chart_file.with_name(self.chart_file.stem+'_strips.jsonl.gz'),'rt') as stream:
            records=[json.loads(line) for line in stream]
        self.strips={(int(r['bin']),r['sign']):r for r in records}
        self.grid=[float.fromhex(self.strips[i,-1]['low_hex']) for i in range(bins)]+[float.fromhex(self.strips[bins-1,-1]['high_hex'])]

    def accounted(self,x,w):
        if self.scene.fold:
            th=theta(self.k,x,w,self.angle)
            if not th.is_finite():return []
            if th.upper()<0:return [-1,1]
            u=(th.nonnegative_part()/self.eps).nonnegative_part().sqrt()
        else:u=(x/self.eps).log()
        if not u.is_finite():return []
        if u.lower()>arb(self.grid[-1]) or u.upper()<arb(self.grid[0]):return [-1,1]
        low=max(float(u.lower()),self.grid[0]);high=min(float(u.upper()),self.grid[-1])
        # Float conversion is outward-expanded, never rounded inward.
        low=float(C.np.nextafter(low,-C.np.inf));high=float(C.np.nextafter(high,C.np.inf))
        low=max(low,self.grid[0]);high=min(high,self.grid[-1])
        if high<low:return []
        first=max(0,bisect.bisect_right(self.grid,low)-1);last=min(self.bins-1,bisect.bisect_left(self.grid,high))
        if first>last:return []
        ok=[]
        for sign in [-1,1]:
            valid=True
            for j in range(first,last+1):
                strip=self.strips[j,sign]
                if strip['status']!='certified' or w.lower()<arb(strip['rectangle_low']).upper() or w.upper()>arb(strip['rectangle_high']).lower():
                    valid=False;break
            if valid:ok.append(sign)
        return ok

    def assess(self,path,xl,xh,wl,wh):
        x=C.B.interval(arb(xl).exp(),arb(xh).exp())
        w=C.B.interval(arb(wl).exp(),min(arb(wh).exp(),arb('.01'))).nonnegative_part()
        region=self.classify(x,w)
        if region=='outside_main':
            self.calls+=1
            return C.Cell(path,xl,xh,wl,wh,(arb(0),)*6,'outside_declared_main','outside')
        accounted=self.accounted(x,w)
        if len(accounted)==2:
            self.calls+=1
            return C.Cell(path,xl,xh,wl,wh,(arb(0),)*6,'charted_both','main')
        cell=C.Cover.assess(self,path,xl,xh,wl,wh)
        statuses=cell.status.split('|')
        active=[s for s,status in zip([-1,1],statuses) if status!='excluded'] if len(statuses)==2 else [-1,1]
        missed=[s for s in active if s not in accounted]
        amount=cell.bounds[1]*len(missed)/len(active) if active else arb(0)
        cell.bounds=(arb(0),amount,arb(0),arb(0),arb(0),arb(0))
        cell.region='main' if region=='inside_main' else 'boundary'
        cell.status='residual:'+cell.status+':accounted='+','.join(map(str,accounted))
        return cell


def run_one(index,row,bins,budgets):
    C.OUT=STAGE_OUT/'residuals';C.OUT.mkdir(exist_ok=True)
    cover=MainResidual(row,index,bins);start=time.monotonic()
    cover.add(cover.assess('',float(cover.k.log())-1e-12,float(arb(3).log())+1e-12,cover.censor_log,float(arb('.01').log())+1e-12))
    history=[]
    for budget in budgets:
        while len(cover.cells)<budget and cover.split():pass
        upper=sum((c.bounds[1] for c in cover.cells.values()),arb(0))+(arb(cover.censor_log)/2).exp()
        history.append(dict(leaves=len(cover.cells),residual_main_upper=str(upper)))
    result=cover.checkpoint(f'main_residual_{index:03d}_b{bins}')
    result.update(case_index=index,chart_bins=bins,chart_file=str(cover.chart_file.relative_to(STAGE_OUT.parent.parent.parent)),
        residual_main_upper=result['geometry_upper'],history=history,partition_split_logx_weight=4,
        elapsed_seconds=time.monotonic()-start,
        scope='Complete upper budget for possible main-domain single-order rays not accounted for by the verified event rectangles; complement added separately. No source BV claim.')
    (C.OUT/f'residual_{index:03d}_b{bins}.json').write_text(json.dumps(result,indent=2)+'\n')
    print('residual',index,bins,result['residual_main_upper'],'seconds',round(time.monotonic()-start,1),flush=True)
    return result


def worker(spec):return run_one(*spec)


def main():
    p=argparse.ArgumentParser();p.add_argument('--indices',type=int,nargs='+',default=[17]);p.add_argument('--bins',type=int,default=1024);p.add_argument('--leaves',type=int,nargs='+',default=[2000,8000]);p.add_argument('--workers',type=int,default=1);args=p.parse_args()
    rows=list(csv.DictReader((STAGE_OUT.parents[1]/'stage9/results/expanded_areas.csv').open()))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:list(pool.map(worker,[(i,rows[i],args.bins,args.leaves) for i in args.indices]))


if __name__=='__main__':main()
