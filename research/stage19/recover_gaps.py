"""Recover archived fallback strips by complete dyadic label subdivision."""
from stage19_common import *
from event_charts import Scene
import csv,time,argparse,numpy as np


class AdaptiveScene(Scene):
    """Subdivide the width direction when a broad derivative box fails."""
    def slopes(self,a,b,w,xguess,sign=-1):
        def prove(box,level):
            try:
                result=super(AdaptiveScene,self).slopes(a,b,box,xguess,sign);return (*result,self._last_Mv)
            except (ValueError,ZeroDivisionError):
                if level>=6:raise
                middle=((box.lower().log()+box.upper().log())/2).mid().exp()
                m1,M1,x1,V1=prove(B.interval(box.lower(),middle),level+1);m2,M2,x2,V2=prove(B.interval(middle,box.upper()),level+1)
                return min(m1,m2),max(M1,M2),x1.union(x2),max(V1,V2)
        m,M,x,Mv=prove(w,0);self._last_Mv=Mv;return m,M,x


def recover(case,depth=7,adaptive=False,pilot=False):
    start=time.monotonic();inventory=load(S18/'results/grid_strip_inventory.json')['cases'][case]
    source=ROOT/inventory['source'];old=rows(source);cls=AdaptiveScene if adaptive else Scene;sc=cls(list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[case],sharp=True)
    results=[];failures=[]
    def certify(parent,a,b,sign,path,level):
        try:
            coords=np.array([a,(a+b)/2,b]);prop={}
            for t in [0,1]:
                samples=sc.proposals(coords,t,sign);prop[t]=[(float(samples['w'][j]),float(samples['x'][j])) for j in range(3)]
            result=sc.strip(a,b,sign,prop);result.update(parent_bin=parent,path=path);results.append(result)
        except (ValueError,ZeroDivisionError,OverflowError) as e:
            if level<depth:
                c=(a+b)/2;certify(parent,a,c,sign,path+'0',level+1);certify(parent,c,b,sign,path+'1',level+1)
            else:failures.append(dict(parent_bin=parent,sign=sign,path=path,low_hex=a.hex(),high_hex=b.hex(),reason=str(e)))
    done=0
    for r in old:
        if r['status']!='certified':
            certify(r['bin'],float.fromhex(r['low_hex']),float.fromhex(r['high_hex']),r['sign'],'',0);done+=1
            if done%32==0:print('gap parents',case,done,'children',len(results),'unresolved',len(failures),flush=True)
            if pilot:break
    # Algebraic kernel is installed only after all practical root proofs.
    import algebraic_c3 as kernel
    from fold_geometry import x_from_fold
    kernel.install(sc)
    for r in results:
        a,b=arb(float.fromhex(r['low_hex'])),arb(float.fromhex(r['high_hex']));u=B.interval(a,b)
        w=B.interval(arb(r['rectangle_low']).lower(),arb(r['rectangle_high']).upper());mw=arb(r['minimum_event_slope']).lower()
        x=x_from_fold(sc.k,u,w,sc.angle,number(r['x_box'])) if sc.fold else sc.eps*u.exp()
        f=kernel.curvature_bound(sc,u,x,w,r['sign'],mw);r['curvature_upper_exact']=encode(f['H'])
        r['C3_fields_exact']={k:encode(v) for k,v in f.items()}
    path=OUT/f'gap_case_{case:03d}_strips.jsonl.gz'
    with gzip.open(path,'wt',newline='\n') as stream:
        for r in results:stream.write(json.dumps(r)+'\n')
    result=dict(case=case,source=str(source.relative_to(ROOT)),source_sha256=digest(source),archived_gap_parents=inventory['fallback'],adaptive_width_subdivision=adaptive,pilot=pilot,
        new_certified_children=len(results),unresolved_leaves=failures,complete_archived_gap_recovery=bool(not failures and not pilot),
        physical_outside_exclusions_reproved=False,elapsed_seconds=time.monotonic()-start)
    dump(OUT/f'gap_case_{case:03d}.json',result);print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--case',type=int,default=5);p.add_argument('--depth',type=int,default=7);p.add_argument('--adaptive-width',action='store_true');p.add_argument('--pilot',action='store_true');a=p.parse_args();recover(a.case,a.depth,a.adaptive_width,a.pilot)
