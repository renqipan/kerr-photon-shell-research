"""Strengthen every archived core box without recomputing its time jet."""
from stage15_common import *
import csv,time
from event_charts import Scene
from normal_form import strengthen

def run():
    started=time.monotonic()
    scene=Scene(list(csv.DictReader((PREV.parent/'stage9/results/expanded_areas.csv').open()))[17])
    directory=OUT/'normalized';directory.mkdir(exist_ok=True)
    totals=dict(boxes=0,sufficient_convex=0,quadratic_convex=0,certified_convex=0,certified_concave=0)
    groups=[]
    for index in range(512):
        source=STAGE14/'results/curvature'/f'curvature_g32_p32_{index:04d}.json'
        meta=load(source);records=rows(source.with_name(source.stem+'_boxes.jsonl.gz'))
        output=[];signs=[]
        for signmeta in meta['signs']:
            sign=signmeta['sign'];selected=[r for r in records if r['sign']==sign]
            counts={k:0 for k in totals};counts['boxes']=len(selected)
            values=[]
            for record in selected:
                old={k:decode(v) for k,v in record['fields'].items()}
                f,t=strengthen(scene,*[decode(record[k]) for k in ['u_exact','x_exact','w_exact']],old)
                for k,v in t.items():counts[k]+=int(v)
                values.append(abs(f['Att']).upper())
                output.append(dict(sign=sign,path=record['path'],fields={k:encode(v) for k,v in f.items()},tests=t))
            width=arb(float.fromhex(signmeta['label_high_hex']))-arb(float.fromhex(signmeta['label_low_hex']))
            upper=None if not values else (max(values)*width/24).upper()
            chosen=arb(signmeta['chosen_upper']).upper() if upper is None else min(arb(signmeta['chosen_upper']).upper(),upper)
            signs.append(dict(signmeta,normalized_upper=None if upper is None else str(upper),chosen_upper=str(chosen),counts=counts,
                              whole_group_convex=bool(selected and counts['certified_convex']==len(selected))))
            for k in totals:totals[k]+=counts[k]
        if output:
            with gzip.open(directory/(source.stem+'_boxes.jsonl.gz'),'wt') as stream:
                for record in output:stream.write(json.dumps(record)+'\n')
        result=dict(index=index,signs=signs,source_sha256=digest(source))
        dump(directory/(source.stem+'.json'),result);groups.append(result)
        if index%32==0:print('normalized',index,totals,flush=True)
    result=dict(totals=totals,groups=groups,elapsed_seconds=time.monotonic()-started)
    dump(OUT/'normalized_summary.json',result)
    print('normalized complete',totals,'seconds',result['elapsed_seconds'],flush=True)

if __name__=='__main__':run()
