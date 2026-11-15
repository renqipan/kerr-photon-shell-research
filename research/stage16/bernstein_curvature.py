"""Keep the shared inverse event slope in a tensor Bernstein polynomial.

A_tt=Pvv*u^3+(3*Pv*e+P*E3)*u^4+3*P*e^2*u^5,
where u=1/(-Ev)>0 and e=Evv. No inverse phase speed occurs.
All ranges are mathematical enclosures, not sampled extrema.
"""
from stage16_common import *
from math import comb


def power_coefficients(lo,hi,power,degree):
    width=hi-lo
    return [sum((arb(comb(power,k))*lo**(power-k)*width**k*arb(comb(i,k))/comb(degree,k)
                 for k in range(min(power,i)+1)),arb(0)) for i in range(degree+1)]


def rectangle(P,Pv,Pvv,E3,ul,uh,el,eh):
    c3=power_coefficients(ul,uh,3,5);c4=power_coefficients(ul,uh,4,5);c5=power_coefficients(ul,uh,5,5)
    e1=power_coefficients(el,eh,1,2);e2=power_coefficients(el,eh,2,2)
    lower=arb('inf');upper=arb('-inf')
    # The other four variables enter separately affinely. Pvv and E3
    # have positive coefficients, so their extremal endpoints are known.
    for p in [P.lower(),P.upper()]:
        for pv in [Pv.lower(),Pv.upper()]:
            for i in range(6):
                for j in range(3):
                    rest=3*pv*c4[i]*e1[j]+3*p*c5[i]*e2[j]
                    lower=min(lower,(Pvv.lower()*c3[i]+p*E3.lower()*c4[i]+rest).lower())
                    upper=max(upper,(Pvv.upper()*c3[i]+p*E3.upper()*c4[i]+rest).upper())
    return B.interval(lower,upper)


def enclose(fields,parts=2):
    P,Pv,Pvv=fields['P'],fields['Pv'],fields['Pvv'];m=-fields['Ev'];E2=fields['Evv'];E3=fields['Evvv']
    assert P>0 and m>0
    ul,uh=1/m.upper(),1/m.lower();el,eh=E2.lower(),E2.upper()
    us=[ul+(uh-ul)*j/parts for j in range(parts+1)];es=[el+(eh-el)*j/parts for j in range(parts+1)]
    if el<0 and eh>0:es=sorted(es+[arb(0)],key=float)
    values=[rectangle(P,Pv,Pvv,E3,a.lower(),b.upper(),c.lower(),d.upper()) for a,b in zip(us[:-1],us[1:]) for c,d in zip(es[:-1],es[1:])]
    result=B.interval(min(v.lower() for v in values),max(v.upper() for v in values))
    result=result.intersection(fields['Att'])
    if not result.is_finite():raise RuntimeError('Disjoint Bernstein and inherited curvature enclosures')
    return result


def process(path,output,parts=2):
    records=rows(path);changed=[];convex=oldconvex=0
    for r in records:
        fields={k:decode(v) for k,v in r['fields'].items()}
        if 'P' not in fields:
            from normal_form import strengthen
            from event_charts import Scene
            import csv
            scene=Scene(list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[17])
            fields,_=strengthen(scene,decode(r['u_exact']),decode(r['x_exact']),decode(r['w_exact']),fields)
        att=enclose(fields,parts);oldconvex+=int(fields['Att']>=0);convex+=int(att>=0)
        changed.append(dict(sign=r['sign'],path=r['path'],Att_exact=encode(att),old_Att_exact=encode(fields['Att']),
            source_fields={k:r['fields'][k] for k in ['Ev','Evv','Evvv']},certified_convex=bool(att>=0)))
    output.parent.mkdir(exist_ok=True)
    with gzip.open(output,'wt',newline='\n') as f:
        for r in changed:f.write(json.dumps(r)+'\n')
    return dict(source=str(path.relative_to(ROOT)),sha256=digest(path),output=str(output.relative_to(OUT)),boxes=len(changed),old_convex=oldconvex,new_convex=convex)


def main():
    import argparse,time
    p=argparse.ArgumentParser();p.add_argument('--parts',type=int,default=2);p.add_argument('--pilot',action='store_true');a=p.parse_args();start=time.monotonic();records=[]
    sources=sorted((S15/'results/normalized').glob('*_boxes.jsonl.gz'))+sorted((S15/'results/curvature').glob('*_boxes.jsonl.gz'))
    if a.pilot:sources=sources[:12]
    for i,path in enumerate(sources):
        out=OUT/'bernstein'/(path.parent.name+'_'+path.name)
        if out.exists():
            rr=rows(out);records.append(dict(source=str(path.relative_to(ROOT)),sha256=digest(path),output=str(out.relative_to(OUT)),boxes=len(rr),old_convex=sum(decode(r['old_Att_exact'])>=0 for r in rr),new_convex=sum(r['certified_convex'] for r in rr)));continue
        records.append(process(path,out,a.parts))
        if i%16==0:print('Bernstein',i,len(sources),'boxes',sum(r['boxes'] for r in records),'seconds',round(time.monotonic()-start,1),flush=True)
    dump(OUT/'bernstein_summary.json',dict(parts=a.parts,sources=records,boxes=sum(r['boxes'] for r in records),
        old_convex_boxes=sum(r['old_convex'] for r in records),new_convex_boxes=sum(r['new_convex'] for r in records),elapsed_seconds=time.monotonic()-start))


if __name__=='__main__':main()
