"""Compare independent valid time maps on saved main/complementary boxes."""
from stage17_common import *
import curvature,ordinary_stable
from following_scale import time_jet
from refine_curvature import field
from event_charts import Scene
from types import SimpleNamespace
import csv,time


if __name__=='__main__':
    start=time.monotonic();curvature.time_jet=time_jet;ordinary_stable.time_jet=time_jet
    grid=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()));benchmark=Scene(grid[17]);results=[]
    for source,which in [(S16/'results/curvature/curvature_g8_p64_0192_boxes.jsonl.gz','main'),(S16/'results/complement_midpoint/annulus_008_boxes.jsonl.gz','annulus')]:
        rr=rows(source)
        for index in [0,16,32,48,64,80,96,112]:
            r=rr[index];scene=benchmark if which=='main' else SimpleNamespace(k=benchmark.k,eps=benchmark.eps,angle=benchmark.angle,n=20,fold=False)
            upper=None if r['slope_upper_exact'] is None else decode(r['slope_upper_exact'])
            try:
                f=field(scene,decode(r['u_exact']) if which=='main' else arb(0),decode(r['x_exact']),decode(r['w_exact']),r['sign'],slope_bounds=(decode(r['slope_lower_exact']),upper))
                old={k:decode(v) for k,v in r['fields'].items()}
                for k in ['Ev','Evv','Evvv','Att']:assert f[k].overlaps(old[k]),(source.name,index,k)
                values={k:dict(old=str(old[k]),new=str(f[k]),old_width_over_new_width=number(old[k].rad()/f[k].rad())) for k in ['Ev','Evv','Evvv','Att']}
                results.append(dict(source=str(source.relative_to(ROOT)),index=index,passed=True,values=values))
                print(which,index,'Att width ratio',values['Att']['old_width_over_new_width'],flush=True)
            except (ValueError,ZeroDivisionError,OverflowError) as error:
                results.append(dict(source=str(source.relative_to(ROOT)),index=index,passed=False,failure_retained=str(error)))
    dump(OUT/'time_map_pilot.json',dict(records=results,elapsed_seconds=time.monotonic()-start))
