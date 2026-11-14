"""Replay a full finite cover at a declared critical inclination.

Uses the stage9 complete 2D covering kernel, including its fold-area bound;
does not reuse the ordinary event chart at a polar turning point.
"""
from pathlib import Path
import sys,time,json,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[0]/'stage9'))
import certified_cover as C
from flint import arb


def main():
    p=argparse.ArgumentParser();p.add_argument('--leaves',type=int,nargs='+',default=[4000,16000]);args=p.parse_args()
    C.OUT=HERE/'results'
    degree='47.05859713512008'
    cover=C.Cover('.001',20,degree,direct=True)
    cover.angle=(2*arb(3).sqrt()-3).sqrt().acos()
    xl=float(cover.k.log())-1e-12;xh=float(arb(3).log())+1e-12
    cover.add(cover.assess('',xl,xh,-80.,float(arb('.01').log())+1e-12))
    start=time.monotonic();last=start
    for budget in args.leaves:
        while len(cover.cells)<budget and cover.split():
            if time.monotonic()-last>25:
                print('critical',len(cover.cells),'seconds',round(time.monotonic()-start,1),flush=True);last=time.monotonic()
        result=cover.checkpoint('stage10_'+str(budget))
        result['critical_angle_exact_radians']=str((2*arb(3).sqrt()-3).sqrt().acos())
        result['angle_definition']='acos(sqrt(2*sqrt(3)-3)), evaluated as an Arb ball; decimal degrees are display only'
        result['elapsed_seconds']=time.monotonic()-start
        (C.OUT/f'critical_budget_{budget}.json').write_text(json.dumps(result,indent=2)+'\n')
        print(budget,result['geometry_lower'],result['geometry_upper'],result['actual_cap_lower'],result['actual_cap_upper'],flush=True)


if __name__=='__main__':main()
