"""Recover valid high-order lower bounds by charging only necessary collars."""
import csv,json,gzip,time
from event_charts import Scene,OUT,arb


def main():
    rows=list(csv.DictReader((OUT.parents[1]/'stage9/results/expanded_areas.csv').open()));records=[]
    for i,row in enumerate(rows):
        scene=Scene(row)
        if scene.fold:continue
        collar=scene.collar();candidates=[]
        for path in OUT.glob(f'main_{i:03d}_b*.json'):
            total=arb(0)
            with gzip.open(path.with_name(path.stem+'_strips.jsonl.gz'),'rt') as f:
                for line in f:total+=arb(json.loads(line)['area_lower'])
            lower=max(arb(0),total.lower()-collar.upper()).lower()
            candidates.append(dict(chart=str(path.relative_to(OUT)),main_lower=str(lower)))
        chosen=max(candidates,key=lambda r:float(arb(r['main_lower']).mid()))
        records.append(dict(case_index=i,necessary_collar_upper=str(collar),candidates=candidates,**chosen))
    (OUT/'refined_collars.json').write_text(json.dumps(dict(cases=len(records),records=records,
        scope='Expanded floating log-label collars are intersected with a validated necessary-width tube; component lower sums are reduced by this full collar upper bound.'),indent=2)+'\n')


if __name__=='__main__':main()
