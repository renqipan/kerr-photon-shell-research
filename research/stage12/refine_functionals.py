"""New Kerr evaluations on the widest archived cap-functional cells.

Both the BV and azimuthally averaged integrals drive refinement. Parent
pointwise bounds constrain children, guaranteeing monotone enclosures.
Failed replacements retain the complete parent; nothing is discarded.
"""
from common import *
import csv,heapq,time,argparse,math
from bv_integral import Functional
from intersect_functionals import measure,rectangle,exact,KEYS

def run(splits,resume=None):
    baseline=load(PREV/'results/validation.json')['BV']
    row=list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17]
    f=Functional(row,17,16384);cells={};heap=[];serial=0;inputs={};failed=[];history=[];started=time.monotonic()
    def push(tile,r):
        nonlocal serial
        key=(tile,r['path']);cells[key]=r;serial+=1
        width=max(number(arb(r['upper'])-arb(r['lower'])),number(arb(r['average_upper'])-arb(r['average_lower']))*.5)
        if width>0:heapq.heappush(heap,(-width,serial,key))
    previous_splits=0;previous_evaluations=0
    if resume:
        path=OUT/(resume+'.json');previous=load(path);q=OUT/(resume+'_cells.jsonl.gz')
        previous_splits=previous['splits_requested'];previous_evaluations=previous['new_Kerr_cells'];history=previous['history'];failed=previous['retained_failed_parents']
        inputs=previous['input_sha256'];inputs[str(path.relative_to(HERE.parent))]=digest(path);inputs[str(q.relative_to(HERE.parent))]=digest(q)
        for r in rows(q):tile=r.pop('tile');push(tile,r)
    else:
        for tile,p in enumerate(baseline['selected_tiles']):
            path=PREV/'results'/p;q=path.with_name(path.stem+'_cells.jsonl.gz');inputs[str(q.relative_to(HERE.parent))]=digest(q)
            for r in rows(q):push(tile,r)
    for step in range(splits):
        if not heap:break
        _,_,key=heapq.heappop(heap);tile,path=key
        if key not in cells:continue
        r=cells[key];a,b,ta,tb=map(float,rectangle(r));kind=r['kind'];sign=r['sign']
        if kind=='mid':axis='y'
        elif arb(r['beta']).lower()<=0<arb(r['beta']).upper():axis='t'
        else:
            u=(f.ulo+(f.uhi-f.ulo)*(a+b)/2);tm=(ta+tb)/2
            ul=f.ulo+(f.uhi-f.ulo)*a;uh=f.ulo+(f.uhi-f.ulo)*b
            pl=f.proposal(float(ul),tm,sign);ph=f.proposal(float(uh),tm,sign)
            py=max(abs(math.log(ph[0]/pl[0])),4*abs(math.log(ph[1]/pl[1])))
            pt=abs(math.log(f.proposal(float(u),tb,sign)[0]/f.proposal(float(u),ta,sign)[0]))
            axis='y' if py>pt else 't'
        rects=[(a,(a+b)/2,ta,tb),((a+b)/2,b,ta,tb)] if axis=='y' else [(a,b,ta,(ta+tb)/2),(a,b,(ta+tb)/2,tb)]
        try:
            children=[]
            for bit,rect in enumerate(rects):
                child=f.cell(kind,*rect,sign,path+axis+str(bit));scale=exact(measure(rectangle(child),kind)/measure(rectangle(r),kind))
                # Store the independently computed bounds as well as their
                # intersection with the enclosing parent certificate.
                child['raw_bounds']={k:child[k] for k in KEYS};child['parent_path']=path
                for j,k in enumerate(KEYS):
                    inherited=arb(r[k])*scale
                    v=max(arb(child[k]).lower(),inherited.lower()) if j%2==0 else min(arb(child[k]).upper(),inherited.upper())
                    child[k]=str(v)
                for j in [0,2]:assert arb(child[KEYS[j]]).lower()<=arb(child[KEYS[j+1]]).upper()
                children.append(child)
        except (ValueError,ZeroDivisionError,OverflowError) as error:
            failed.append(dict(tile=tile,path=path,error=str(error)));continue
        del cells[key]
        for child in children:push(tile,child)
        history.append(dict(tile=tile,path=path,axis=axis,parent_bounds={k:r[k] for k in KEYS},children=[c['path'] for c in children]))
        if step%8==0:print('BV refinement',step,'successes',len(history),'seconds',round(time.monotonic()-started,1),flush=True)
    sums=[sum((arb(r[k]) for r in cells.values()),arb(0)) for k in KEYS]
    lo,hi,al,au=[v.lower() if j%2==0 else v.upper() for j,v in enumerate(sums)]
    v=load(PREV/'results/validation.json');GL=arb(v['critical']['full_lower']).lower();GU=arb(v['critical']['full_upper']).upper();tail=arb(v['critical']['complement_upper']).upper()
    sl=max(arb(0),al-hi).lower();su=min(GU,au+hi+tail).upper()
    result=dict(splits_requested=splits+previous_splits,successful_splits=len(history),retained_failed_parents=failed,cells=len(cells),new_Kerr_cells=f.evaluations+previous_evaluations,
                BV_lower=str(lo),BV_upper=str(hi),average_lower=str(al),average_upper=str(au),source_lower=str(sl),source_upper=str(su),
                fraction_lower=str((sl/GU).lower()),fraction_upper=str((su/GL).upper()),elapsed_seconds=time.monotonic()-started,
                input_sha256=inputs,history=history,original_BV_whole_declared_main=True,whole_shell_original_BV=False)
    stem=f'cap_refined_s{splits+previous_splits}'
    with gzip.open(OUT/(stem+'_cells.jsonl.gz'),'wt') as stream:
        for (tile,_),r in sorted(cells.items()):stream.write(json.dumps(dict(tile=tile,**r))+'\n')
    dump(OUT/(stem+'.json'),result);print('finished',stem,'seconds',round(result['elapsed_seconds'],1),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--splits',type=int,default=128);p.add_argument('--resume');a=p.parse_args();run(a.splits,a.resume)
