"""Certify a new enclosure of the entire outer branch at each new inclination."""
from cover import *
from tail_budgets import scene_ranges,necessary_width,area_bound,period_lower
from outside_strips import practical_time_upper

COUNT=256


def outer(nu,verify=False):
    ctx.prec=160
    s=scene(nu)
    mono=json.loads((GEOM/'time_monotonicity_wide_k0.001.json').read_text())
    assert mono['certified'] and arb(mono['kappa']).overlaps(s.k)
    assert theta(s.k,2*s.k,B.interval(0,arb('.01')).nonnegative_part(),s.angle)<0
    (lo,hi,branch),=scene_ranges(s)
    assert branch=='outer' and lo>=arb(mono['x_low']).upper() and hi<=arb(mono['x_high']).lower()
    assert hi==3 and 2*s.k<lo<1
    grid=[(lo.log()+(hi.log()-lo.log())*j/COUNT).exp() for j in range(COUNT+1)]
    path=OUT/f'tail_{nu}.jsonl.gz'
    if verify:
        with gzip.open(path,'rt') as f:
            rows=list(map(json.loads,f))
        assert len(rows)==COUNT
    else:
        rows=[]
    result=arb(0)
    start=perf_counter()
    for j,(a,b) in enumerate(zip(grid[:-1],grid[1:])):
        x=B.interval(a.lower(),b.upper())
        w=B.interval(0,arb('.01')).nonnegative_part()
        aa,ll,qq=B.parameters(s.k,x,w)
        th=qq+aa*aa*s.angle.cos()**2-ll*ll/s.angle.tan()**2
        if th<0:
            row=dict(j=j,x_box=str(x),charge='0',method='invisible')
        else:
            if not verify:
                width,_=necessary_width(s,x,mono,accurate=False)
                width=arb(float(width)*1.001)
                # Search inside the positive-reference cover with the sharper
                # finite-endpoint estimate. Accepted candidates are replayed below.
                tmin=period_lower(s.k,x)
                if x<arb('1.3'):
                    for _ in range(24):
                        trial=width*arb('.75')
                        try:
                            ref=B.N_meanvalue(s.k,x,trial)*B.angular_base(s.k,x,trial)['T']
                        except (ValueError,ZeroDivisionError):
                            break
                        if not ref.upper()/tmin<s.n-1:
                            break
                        width=trial
                    width=arb(float(width))
            else:
                width=arb(float.fromhex(rows[j]['width_hex']))
            assert 0<width<arb('.01')
            cap,_=practical_time_upper(s,x,width,mono)
            tmin=period_lower(s.k,x)
            if not cap/tmin<s.n-1:
                cap=(B.N_meanvalue(s.k,x,width)*B.angular_base(s.k,x,width)['T']).upper()
            bound=(cap/tmin).upper()
            assert bound<s.n-1
            amount,method=area_bound(s,x,width)
            assert method!='rearrangement' and amount>=0
            row=dict(j=j,x_box=str(x),width_hex=float(width).hex(),
                     N_upper=str(bound),charge=str(amount),method=method)
            result+=amount
        if verify:
            assert row==rows[j]
        else:
            rows.append(row)
        if j%32==0 and not verify:
            print(nu,j,float(x.mid()),float(result),round(perf_counter()-start,2),flush=True)
    if not verify:
        with gzip.GzipFile(path,'wb',mtime=0) as f:
            for row in rows:
                f.write((json.dumps(row,separators=(',',':'))+'\n').encode())
    return result.upper()


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for arg in sys.argv[1:]:
        print(arg,outer(int(arg)),flush=True)
