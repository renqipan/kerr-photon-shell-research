"""Direct refinement of cells dominating the original main BV uncertainty."""
from stage24_common import *
from average_kernel import Functional
import csv,time,argparse,heapq,math
sys.path.insert(0,str(S12))
from intersect_functionals import rectangle,measure,exact,KEYS


def run(splits=128,resume=False):
    start=time.monotonic();source=S23/'results/bv_cells.jsonl.gz';f=Functional(list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[17],17,16384)
    cells={};heap=[];serial=0;history=[];failures=[];replay=[]
    def add(r):
        nonlocal serial
        key=(r['tile'],r['path']);cells[key]=r;serial+=1;score=number(2*(arb(r['upper'])-arb(r['lower']))+arb(r['average_upper'])-arb(r['average_lower']))
        if score>0:heapq.heappush(heap,(-score,serial,key))
    prior_evaluations=prior_splits=0
    if resume:
        prior=load(OUT/'main_bv.json');history=prior['history'];failures=prior['retained_failed_parents'];replay=rows(OUT/'bv_new_cells.jsonl.gz')
        prior_evaluations=prior['new_evaluations'];prior_splits=prior['requested_splits']
        for r in rows(OUT/'bv_cells.jsonl.gz'):add(r)
    else:
        for r in rows(source):add(r)
    for step in range(splits):
        if not heap:break
        _,_,key=heapq.heappop(heap)
        if key not in cells:continue
        r=cells[key];a,b,ta,tb=map(float,rectangle(r));kind=r['kind'];sign=r['sign'];axis='y'
        if kind!='mid':
            if arb(r['beta']).lower()<=0<arb(r['beta']).upper():axis='t'
            else:
                u=f.ulo+(f.uhi-f.ulo)*(a+b)/2;ul=f.ulo+(f.uhi-f.ulo)*a;uh=f.ulo+(f.uhi-f.ulo)*b;tm=(ta+tb)/2
                pl,ph=f.proposal(float(ul),tm,sign),f.proposal(float(uh),tm,sign)
                py=max(abs(math.log(ph[0]/pl[0])),4*abs(math.log(ph[1]/pl[1])))
                pt=abs(math.log(f.proposal(float(u),tb,sign)[0]/f.proposal(float(u),ta,sign)[0]));axis='y' if py>pt else 't'
        rects=[(a,(a+b)/2,ta,tb),((a+b)/2,b,ta,tb)] if axis=='y' else [(a,b,ta,(ta+tb)/2),(a,b,(ta+tb)/2,tb)]
        try:
            children=[]
            for bit,rect in enumerate(rects):
                c=f.cell(kind,*rect,sign,r['path']+axis+str(bit));c.update(tile=r['tile'],parent_path=r['path'],raw_bounds={k:c[k] for k in KEYS})
                scale=exact(measure(rectangle(c),kind)/measure(rectangle(r),kind))
                for j,k in enumerate(KEYS):
                    inherited=arb(r[k])*scale;c[k]=str(max(arb(c[k]).lower(),inherited.lower()) if j%2==0 else min(arb(c[k]).upper(),inherited.upper()))
                assert arb(c['lower'])<=arb(c['upper']) and arb(c['average_lower'])<=arb(c['average_upper']);children.append(c)
        except (ValueError,ZeroDivisionError,OverflowError) as e:failures.append(dict(tile=r['tile'],path=r['path'],reason=str(e)));continue
        del cells[key]
        for c in children:add(c);replay.append(c)
        history.append(dict(tile=r['tile'],path=r['path'],axis=axis,parent_bounds={k:r[k] for k in KEYS},children=[c['path'] for c in children]))
        if step%16==0:print('BV targeted split',step,'successful',len(history),'seconds',round(time.monotonic()-start,1),flush=True)
    totals={k:sum((arb(r[k]) for r in cells.values()),arb(0)) for k in KEYS}
    result=dict(requested_splits=splits+prior_splits,successful_splits=len(history),retained_failed_parents=failures,cells=len(cells),new_evaluations=f.evaluations+prior_evaluations,
        BV_lower=str(totals['lower'].lower()),BV_upper=str(totals['upper'].upper()),average_lower=str(totals['average_lower'].lower()),average_upper=str(totals['average_upper'].upper()),
        source=str(source.relative_to(ROOT)),source_sha256=digest(source),history=history,elapsed_seconds=time.monotonic()-start,whole_declared_main_original_BV=True,whole_shell_inverse_phase_BV=False)
    for name,data in [('bv_cells',cells.values()),('bv_new_cells',replay)]:
        with gzip.open(OUT/(name+'.jsonl.gz'),'wt',newline='\n') as fstream:
            for r in data:fstream.write(json.dumps(r)+'\n')
    dump(OUT/'main_bv.json',result);print('BV complete',result['BV_upper'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--splits',type=int,default=128);p.add_argument('--resume',action='store_true');a=p.parse_args();run(a.splits,a.resume)
