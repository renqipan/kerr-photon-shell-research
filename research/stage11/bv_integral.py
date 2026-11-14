"""Whole declared-domain interval integration of the ORIGINAL cap BV.

The t support outside [.25,.75] is excluded by a separate analytic half-K
certificate. Midpoint and both signed-variation terms are all retained.
Every successful cell carries an event-root trial inequality. Failed cells
must be subdivided; an unfinished run cannot emit a global certificate.
"""
from pathlib import Path
import json,gzip,csv,time,argparse,heapq,math,bisect
from concurrent.futures import ProcessPoolExecutor
from event_charts import Scene,OUT,B,arb,np
from bv_kernel import field,beta_box


def window_certificate(scene):
    w=B.interval(0,arb('.01')).nonnegative_part()
    if scene.fold:
        from fold_geometry import x_from_fold_bracket
        lo=x_from_fold_bracket(scene.k,arb(0),w,scene.angle).lower()
        hi=x_from_fold_bracket(scene.k,arb(24),w,scene.angle).upper()
    else:lo=scene.eps*arb(scene.row['coordinate_low']);hi=scene.eps*arb(scene.row['coordinate_high'])
    grid=np.geomspace(float(lo.lower())*(1-1e-13),float(hi.upper())*(1+1e-13),257)
    records=[]
    for a,b in zip(grid[:-1],grid[1:]):
        ad=B.angular_base(scene.k,B.interval(arb(float(a)),arb(float(b))),w)
        assert ad['up'].lower()>arb('.34') and ad['m'].lower()>arb('-.2') and ad['m'].upper()<0
        records.append(dict(x_low_hex=float(a).hex(),x_high_hex=float(b).hex(),up_lower=str(ad['up'].lower()),m_lower=str(ad['m'].lower())))
    margin=arb('.34')/(1+arb('1.2').sqrt())-arb('.4').sin()**2
    assert margin>0
    return dict(x_low=str(lo),x_high=str(hi),boxes=records,quarter_support_margin=str(margin),
                identity='sn(K/2|m)^2=1/(1+sqrt(1-m)); beta=0 outside t in [.25,.75]')


class Functional:
    def __init__(self,row,index,bins):
        self.scene=Scene(row);self.index=index;self.bins=bins
        self.ulo=arb(row['coordinate_low']) if self.scene.fold else arb(row['coordinate_low']).log()
        self.uhi=arb(row['coordinate_high']) if self.scene.fold else arb(row['coordinate_high']).log()
        path=OUT/f'main_{index:03d}_b{bins}_strips.jsonl.gz'
        with gzip.open(path,'rt') as stream:records=[json.loads(line) for line in stream]
        self.strips={(r['bin'],r['sign']):r for r in records}
        self.grid=[float.fromhex(self.strips[i,-1]['low_hex']) for i in range(bins)]+[float.fromhex(self.strips[bins-1,-1]['high_hex'])]
        self.cache={};self.evaluations=0

    def proposal(self,u,t,sign):
        key=(float(u),float(t),sign)
        if key not in self.cache:
            z=self.scene.proposals(np.array([float(u)]),float(t),sign)
            self.cache[key]=(float(z['w'][0]),float(z['x'][0]))
        return self.cache[key]

    def root_box(self,u,t,sign):
        low=float(np.nextafter(float(u.lower()),-np.inf));high=float(np.nextafter(float(u.upper()),np.inf))
        middle=(low+high)/2;tm=float(t.mid());wc,xc=self.proposal(middle,tm,sign)
        estimates=[self.proposal(uu,tt,sign)[0] for uu in [low,high] for tt in [float(t.lower()),float(t.upper())]]
        residual=abs(self.scene.event(arb(middle),arb(wc),sign,xc)-(self.scene.n+(0 if sign<0 else 1)-arb('.5')+t.mid())).upper()
        radius=arb(float(1.2*max(abs(math.log(v/wc)) for v in estimates)+1e-8))
        for _ in range(8):
            w=B.interval((arb(wc).log()-radius).exp(),(arb(wc).log()+radius).exp())
            method='practical_reference'
            try:
                from practical_slopes import jacobian as practical
                mw,M,x,_=practical(self.scene,B.interval(arb(low),arb(high)),w,xc,sign)
                if not (residual+M*(arb(high)-arb(low))/2+(t.upper()-t.lower())/2)/mw<radius:
                    raise ValueError('Practical root radius needs sharper Jacobian')
            except (ValueError,ZeroDivisionError):
                from event_derivatives import jacobian
                mw,M,x=jacobian(self.scene,B.interval(arb(low),arb(high)),w,xc,sign);method='direct_integral'
            required=((residual+M*(arb(high)-arb(low))/2+(t.upper()-t.lower())/2)/mw).upper()
            if required<radius:
                w=B.interval((arb(wc).log()-required).exp(),(arb(wc).log()+required).exp())
                # The new negative-derivative rectangle must connect to the
                # canonical chart rectangle at every overlapping label.
                first=max(0,bisect.bisect_right(self.grid,low)-1);last=min(self.bins-1,bisect.bisect_left(self.grid,high))
                for j in range(first,last+1):
                    r=self.strips[j,sign]
                    if r['status']!='certified' or w.lower()>=arb(r['rectangle_high']).lower() or w.upper()<=arb(r['rectangle_low']).upper():
                        raise ValueError('Local root not connected to canonical certified event strip')
                if self.scene.fold:
                    from fold_geometry import x_from_fold
                    x=x_from_fold(self.scene.k,u,w,self.scene.angle,xc)
                else:x=self.scene.eps*u.exp()
                return x,w,dict(method=method,mw=str(mw),M=str(M),residual=str(residual),trial_radius=str(radius),proved_radius=str(required),
                              w_center=str(arb(wc)),u_cert_low=str(arb(low)),u_cert_high=str(arb(high)),t_radius=str((t.upper()-t.lower())/2))
            radius=max(radius*2,required*arb('1.2'))
        raise ValueError('BV event-root trial did not close')

    def cell(self,kind,a,b,ta,tb,sign,path):
        self.evaluations+=1;y=B.interval(arb(a),arb(b));u=self.ulo+(self.uhi-self.ulo)*y
        t=arb('.5') if kind=='mid' else B.interval(arb(ta),arb(tb))
        x,w,cert=self.root_box(u,t,sign)
        jac=arb(1) if self.scene.fold else x
        measure=(self.uhi-self.ulo)*(arb(b)-arb(a))
        beta=arb('.4') if kind=='mid' else beta_box(self.scene.k,x,w,t)
        record=dict(path=path,kind=kind,y_low_hex=a.hex(),y_high_hex=b.hex(),t_low_hex=ta.hex(),t_high_hex=tb.hex(),sign=sign,
                    u_box=str(u),x_box=str(x),w_box=str(w),root_certificate=cert,beta=str(beta))
        if beta.is_zero():
            record.update(lower='0',upper='0',average_lower='0',average_upper='0',status='zero_cap_latitude');return record
        Theta=(self.scene.eps*u**2).nonnegative_part() if self.scene.fold else None
        data=field(self.scene.k,x,w,self.scene.angle,self.scene.n,sign,t,self.scene.fold,Theta,first_only=kind=='mid')
        if kind=='mid':amount=2*arb('.4')*data['B']*jac*measure
        else:
            derivative=-data['Bt'] if kind=='left' else data['Bt']
            positive=B.interval(max(arb(0),derivative.lower()),max(arb(0),derivative.upper())).nonnegative_part()
            amount=2*beta*positive*jac*measure*(arb(tb)-arb(ta))
        record.update(lower=str(max(arb(0),amount.lower())),upper=str(amount.upper()),status='certified',
                      B=str(data['B']),Bt=str(data['Bt']) if 'Bt' in data else None,phase_speed=str(data['speed']),event_slope=str(data['event_z']),cosine_t=str(data['cosine_t']),
                      phase_speed_lower=str(data['speed'].lower()),negative_event_slope_lower=str((-data['event_z']).lower()),cosine_t_lower=str(data['cosine_t'].lower()))
        average=arb(0) if kind=='mid' else data['A']*beta/arb.pi()*jac*measure*(arb(tb)-arb(ta))
        record.update(average_lower=str(max(arb(0),average.lower())),average_upper=str(average.upper()))
        return record


def pilot():
    rows=list(csv.DictReader((OUT.parents[1]/'stage9/results/expanded_areas.csv').open()))
    f=Functional(rows[13],13,1024);print(json.dumps(window_certificate(f.scene)),flush=True)
    u=arb('1.26').log();center=float((u-f.ulo)/(f.uhi-f.ulo))
    for half in [.01,.002,.0005]:
        for kind,ta,tb in [('mid',.5,.5),('left',.375,.40625),('right',.59375,.625)]:
            start=time.monotonic()
            try:
                r=f.cell(kind,center-half,center+half,ta,tb,-1,'pilot')
                print(kind,half,r['lower'],r['upper'],'seconds',time.monotonic()-start,flush=True)
            except (ValueError,ZeroDivisionError) as e:print(kind,half,'FAILED',str(e),flush=True)


def run_tile(spec):
    index,bins,tile,tiles,tolerance,maxcells,tag,*optional=spec
    options=optional[0] if optional else {}
    import direct_radial_jets as radial_settings
    radial_settings.REL_TOL=options.get('radial_tolerance','0.0002');radial_settings.EVAL_LIMIT=options.get('radial_evaluations',2000)
    radial_settings.SECOND_ABS_TOL=options.get('radial_second_absolute_tolerance','1e-25')
    rows=list(csv.DictReader((OUT.parents[1]/'stage9/results/expanded_areas.csv').open()));f=Functional(rows[index],index,bins)
    initial_low=tile/tiles;initial_high=(tile+1)/tiles;cells={};heap=[];serial=0;failures={};started=time.monotonic()
    def add(record):
        nonlocal serial
        cells[record['path']]=record;serial+=1
        width=float(arb(record['upper'])-arb(record['lower']))
        # Averaged source integral is also enclosed; do not ignore its width.
        width=max(width,float(arb(record['average_upper'])-arb(record['average_lower']))*.15)
        if width>0:heapq.heappush(heap,(-width,serial,record['path']))
        if serial%250==0:print('BV progress',tile,'added',serial,'leaves',len(cells),'seconds',round(time.monotonic()-started,1),flush=True)
    def axis(kind,a,b,ta,tb,record=None):
        if kind=='mid':return 'y'
        if record is not None and arb(record['beta']).lower()<=0 and arb(record['beta']).upper()>0 and tb-ta>1/4096:return 't'
        middle=float((f.ulo+(f.uhi-f.ulo)*(a+b)/2).mid());tm=(ta+tb)/2;sign=-1 if record is None else record['sign']
        ul=float((f.ulo+(f.uhi-f.ulo)*a).mid());uh=float((f.ulo+(f.uhi-f.ulo)*b).mid())
        pl=f.proposal(ul,tm,sign);ph=f.proposal(uh,tm,sign)
        py=max(abs(math.log(ph[0]/pl[0])),4*abs(math.log(ph[1]/pl[1])))
        pt=abs(math.log(f.proposal(middle,tb,sign)[0]/f.proposal(middle,ta,sign)[0]))
        return 'y' if py>pt else 't'
    def certify(kind,a,b,ta,tb,sign,path,depth=0):
        # Small initial parameter rectangles avoid costly failed analytic
        # extensions of wide boxes. These dyadic splits retain full coverage.
        if tag and (b-a)*float(f.uhi-f.ulo)>options.get('initial_label_width',.125):
            mid=(a+b)/2;certify(kind,a,mid,ta,tb,sign,path+'y0',depth+1);certify(kind,mid,b,ta,tb,sign,path+'y1',depth+1);return
        if tag and kind!='mid' and tb-ta>options.get('initial_t_width',1/64):
            mid=(ta+tb)/2;certify(kind,a,b,ta,mid,sign,path+'t0',depth+1);certify(kind,a,b,mid,tb,sign,path+'t1',depth+1);return
        try:add(f.cell(kind,a,b,ta,tb,sign,path));return
        except (ValueError,ZeroDivisionError,OverflowError) as error:
            failures[str(error)]=failures.get(str(error),0)+1
            if depth>=24:raise RuntimeError(f'Uncertified BV cell {path}: {error}')
            which=axis(kind,a,b,ta,tb)
            if which=='y':
                mid=(a+b)/2;certify(kind,a,mid,ta,tb,sign,path+'y0',depth+1);certify(kind,mid,b,ta,tb,sign,path+'y1',depth+1)
            else:
                mid=(ta+tb)/2;certify(kind,a,b,ta,mid,sign,path+'t0',depth+1);certify(kind,a,b,mid,tb,sign,path+'t1',depth+1)
    if options.get('resume_from'):
        source=OUT/'bv'/f"bv_{index:03d}_tile{tile:03d}_of{tiles}{options['resume_from']}"
        previous=json.loads(source.with_suffix('.json').read_text());assert previous['all_leaf_cells_certified'] and previous['chart_bins']==bins
        with gzip.open(source.with_name(source.name+'_cells.jsonl.gz'),'rt') as stream:
            for line in stream:add(json.loads(line))
    else:
        for sign in [-1,1]:
            certify('mid',initial_low,initial_high,.5,.5,sign,f'{sign}:mid:')
            for kind,ta,tb in [('left',.25,.5),('right',.5,.75)]:
                certify(kind,initial_low,initial_high,ta,tb,sign,f'{sign}:{kind}:')
    history=[]
    while True:
        lower=sum((arb(r['lower']) for r in cells.values()),arb(0));upper=sum((arb(r['upper']) for r in cells.values()),arb(0))
        avglo=sum((arb(r['average_lower']) for r in cells.values()),arb(0));avghi=sum((arb(r['average_upper']) for r in cells.values()),arb(0))
        if upper-lower<arb(tolerance) or len(cells)>=maxcells or not heap:break
        _,_,path=heapq.heappop(heap)
        if path not in cells:continue
        r=cells.pop(path);a,b,ta,tb=[float.fromhex(r[key]) for key in ['y_low_hex','y_high_hex','t_low_hex','t_high_hex']]
        which=axis(r['kind'],a,b,ta,tb,r)
        if which=='y':
            mid=(a+b)/2;certify(r['kind'],a,mid,ta,tb,r['sign'],path+'y0');certify(r['kind'],mid,b,ta,tb,r['sign'],path+'y1')
        else:
            mid=(ta+tb)/2;certify(r['kind'],a,b,ta,mid,r['sign'],path+'t0');certify(r['kind'],a,b,mid,tb,r['sign'],path+'t1')
    directory=OUT/'bv';directory.mkdir(exist_ok=True);name=f'bv_{index:03d}_tile{tile:03d}_of{tiles}'+tag
    with gzip.open(directory/(name+'_cells.jsonl.gz'),'wt',newline='\n') as stream:
        for key in sorted(cells):stream.write(json.dumps(cells[key])+'\n')
    result=dict(case_index=index,chart_bins=bins,tile=tile,tiles=tiles,y_low_hex=initial_low.hex(),y_high_hex=initial_high.hex(),
        cells=len(cells),evaluations=f.evaluations,BV_lower=str(lower.lower()),BV_upper=str(upper.upper()),
        average_lower=str(avglo.lower()),average_upper=str(avghi.upper()),tolerance=tolerance,
        tolerance_attained=bool(upper-lower<arb(tolerance)),all_leaf_cells_certified=True,
        radial_mapping=radial_settings.MAPPING,radial_relative_tolerance=radial_settings.REL_TOL,radial_evaluation_budget=radial_settings.EVAL_LIMIT,
        radial_second_absolute_tolerance=radial_settings.SECOND_ABS_TOL,
        failed_trials_subdivided=failures,elapsed_seconds=time.monotonic()-started,
        scope='Original mid plus both signed-variation terms on the complete declared label tile; cap support outside [.25,.75] separately certified.')
    (directory/(name+'.json')).write_text(json.dumps(result,indent=2)+'\n')
    print('BV tile',tile,'cells',len(cells),'bounds',result['BV_lower'],result['BV_upper'],'seconds',round(result['elapsed_seconds'],1),flush=True)
    return result


def main():
    p=argparse.ArgumentParser();p.add_argument('--pilot',action='store_true');p.add_argument('--index',type=int,default=17);p.add_argument('--bins',type=int,default=16384);p.add_argument('--tiles',type=int,default=32);p.add_argument('--selected-tiles',type=int,nargs='+');p.add_argument('--absolute-width',default='1e-11');p.add_argument('--max-cells',type=int,default=1200);p.add_argument('--workers',type=int,default=3);p.add_argument('--tag',default='');p.add_argument('--missing',action='store_true')
    p.add_argument('--radial-tolerance',default='0.0002');p.add_argument('--radial-evaluations',type=int,default=2000)
    p.add_argument('--radial-second-absolute-tolerance',default='1e-25')
    p.add_argument('--initial-label-width',type=float,default=.125);p.add_argument('--initial-t-width',type=float,default=1/64);p.add_argument('--resume-from')
    args=p.parse_args()
    if args.pilot:pilot();return
    rows=list(csv.DictReader((OUT.parents[1]/'stage9/results/expanded_areas.csv').open()));f=Functional(rows[args.index],args.index,args.bins)
    window=window_certificate(f.scene);(OUT/f'bv_window_{args.index:03d}.json').write_text(json.dumps(window,indent=2)+'\n')
    tiles=args.selected_tiles if args.selected_tiles is not None else list(range(args.tiles))
    if args.missing:tiles=[i for i in tiles if not (OUT/'bv'/f'bv_{args.index:03d}_tile{i:03d}_of{args.tiles}{args.tag}.json').exists()]
    options=dict(radial_tolerance=args.radial_tolerance,radial_evaluations=args.radial_evaluations,
                 radial_second_absolute_tolerance=args.radial_second_absolute_tolerance,
                 initial_label_width=args.initial_label_width,initial_t_width=args.initial_t_width,resume_from=args.resume_from)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(run_tile,[(args.index,args.bins,i,args.tiles,str(arb(args.absolute_width)/args.tiles),args.max_cells,args.tag,options) for i in tiles]))


if __name__=='__main__':main()
