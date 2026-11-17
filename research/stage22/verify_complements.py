"""Replay complete ordinary/outer covers and the original-functional mass charge."""
from stage22_common import *
from finite_complements import SimpleNamespace,outer,jacobian,theta,parameter_derivatives
import csv,time


def replay_root(sc,a,b,sign,kind,r,proof):
    label=B.interval(a.lower(),b.upper());ta,tb=decode(r['t_low_exact']),decode(r['t_high_exact']);target=sc.n+(sign>0)-arb('.5')+(ta+tb)/2
    c=r['certificate'];vc=decode(c['v_center_exact']);u=(label/sc.eps).log() if kind=='ordinary' else None
    if c.get('residual_method')=='uniform label box':
        event=B.event_field(sc.k,sc.eps*u.exp(),vc.exp(),sc.angle,sign)[0] if kind=='ordinary' else outer.event(sc,label,vc.exp(),sign)
    else:
        event=B.event_field(sc.k,sc.eps*u.mid().exp(),vc.exp(),sc.angle,sign)[0] if kind=='ordinary' else outer.event(sc,label.mid(),vc.exp(),sign)
    residual=abs(event-target).upper();assert encode(residual)==c['residual_exact']
    if c.get('method')=='complete necessary slab':
        lo,hi=decode(proof['log_low_exact']),decode(proof['log_high_exact']);assert lo<vc<hi
        m=min(decode(q['negative_event_slope_lower_exact']) for q in proof['slopes'] if q['sign']==sign)
        required=((residual+(tb-ta)/2)/m).upper()
        vl=max(lo,(vc-required).lower());vh=min(hi,(vc+required).upper());w=B.interval(vl.exp().lower(),vh.exp().upper())
        for it in c.get('slope_iterations',[]):
            assert encode(w)==it['w_exact']
            local,_,_,_=jacobian(sc,u,w,float(label.mid()),sign) if kind=='ordinary' else outer.slope(sc,label,w,sign)
            assert encode(local)==it['local_slope_exact'] and local>m;m=local
            required=((residual+(tb-ta)/2)/m).upper()
            vl=max(lo,(vc-required).lower());vh=min(hi,(vc+required).upper());w=B.interval(vl.exp().lower(),vh.exp().upper())
        assert encode(required)==c['proved_radius_exact']
        x=label if kind=='ordinary' else outer.inverse(sc,label,w)
        G=B.screen_density(sc.k,x,w,sc.angle)/2 if kind=='ordinary' else outer.density(sc,label,w,x)
        A=B.interval(0,(G.upper()*w.upper()/m).upper()).nonnegative_part()
    else:
        trial=decode(c['trial_exact']);w0=B.interval((vc-trial).exp().lower(),(vc+trial).exp().upper())
        m,M,_,_=jacobian(sc,u,w0,float(label.mid()),sign) if kind=='ordinary' else outer.slope(sc,label,w0,sign)
        radius=u.rad() if kind=='ordinary' else label.rad()
        extra=arb(0) if c.get('residual_method')=='uniform label box' else M*radius
        required=((residual+extra+(tb-ta)/2)/m).upper();assert required<trial and encode(required)==c['proved_radius_exact']
        w=B.interval((vc-required).exp().lower(),(vc+required).exp().upper())
        m,_,x,Mv=jacobian(sc,u,w,float(label.mid()),sign) if kind=='ordinary' else outer.slope(sc,label,w,sign)
        G=B.screen_density(sc.k,x,w,sc.angle)/2 if kind=='ordinary' else outer.density(sc,label,w,x)
        A=B.interval((G.lower()*w.lower()/Mv).lower(),(G.upper()*w.upper()/m).upper())
    assert m>0 and G>0 and encode(m)==c['event_slope_lower_exact'] and encode(G)==c['density_exact']
    assert encode(w)==r['w_exact'] and encode(x)==r['x_exact'] and encode(A)==r['A_exact'];return A


def run(case):
    report=load(OUT/f'complement_{case:03d}.json');assert report['all_passed'] and not report['unresolved_tiles'];directory=OUT/f'complement_{case:03d}'
    sc=SimpleNamespace(k=arb('.001'),eps=arb('.01'),angle=(2*arb(3).sqrt()-3).sqrt().acos(),n=report['n'],fold=False)
    mono_path=S11/'results/time_monotonicity_wide_k0.001.json';mono=load(mono_path);assert digest(mono_path)==report['source_sha256'][str(mono_path.relative_to(ROOT))]
    fullw=B.interval(0,arb('.01')).nonnegative_part();assert theta(sc.k,arb('.45'),fullw,sc.angle).upper()<sc.eps*24**2
    xall=B.interval(arb('2.2'),arb('2.7'));assert parameter_derivatives(sc.k,xall,fullw,sc.angle)['tx']<0
    assert theta(sc.k,arb('2.2'),fullw,sc.angle).lower()>arb('16.5') and theta(sc.k,arb('2.7'),fullw,sc.angle).upper()<0
    assert theta(sc.k,arb('2.31'),fullw,sc.angle).upper()<arb('16.5')
    assert parameter_derivatives(sc.k,B.interval(arb('2.7'),arb('3.000001')),fullw,sc.angle)['tx']<0
    G=M=arb(0);count=slopes=0;hashes={};started=time.monotonic()
    for kind in ['ordinary','outer']:
        chart=SimpleNamespace(**vars(sc));chart.eps=arb(1) if kind=='outer' else sc.eps
        files=sorted(directory.glob(kind+'_*.json'));assert len(files)==64
        for i,p in enumerate(files):
            data=load(p);parts=data['parts'];a,b=(arb('.45')+arb('1.86')*i/parts,arb('.45')+arb('1.86')*(i+1)/parts) if kind=='ordinary' else (arb('16.5').sqrt()*i/parts,arb('16.5').sqrt()*(i+1)/parts)
            assert data['index']==i and data['low_exact']==encode(a) and data['high_exact']==encode(b)
            label=B.interval(a.lower(),b.upper());proof=data['completeness'];x=label if kind=='ordinary' else outer.inverse(chart,label,fullw)
            assert encode(x)==proof['full_x_exact'];assert x.lower()>=arb(mono['x_low']).upper() and x.upper()<=arb(mono['x_high']).lower()
            T=B.angular_base(sc.k,x,fullw)['T'];assert encode(T)==proof['full_period_exact']
            if kind=='ordinary':assert theta(sc.k,x,fullw,sc.angle)>0
            lo,hi=decode(proof['log_low_exact']),decode(proof['log_high_exact'])
            lower=(B.N_meanvalue(sc.k,x,lo.exp())*B.angular_base(sc.k,x,lo.exp())['T']).lower()/T.upper()
            upper=(B.N_meanvalue(sc.k,x,hi.exp())*B.angular_base(sc.k,x,hi.exp())['T']).upper()/T.lower()
            assert lower>sc.n+1 and upper<sc.n-1 and hi.exp()<arb('.01')
            assert encode(lower.lower())==proof['low_width_N_lower_exact'] and encode(upper.upper())==proof['high_width_N_upper_exact']
            for sign in [-1,1]:
                vv=sorted([r for r in proof['slopes'] if r['sign']==sign],key=lambda r:r['width_index']);assert len(vv)==64
                assert vv[0]['log_low_exact']==encode(lo) and vv[-1]['log_high_exact']==encode(hi)
                for r,s in zip(vv[:-1],vv[1:]):assert r['log_high_exact']==s['log_low_exact']
                for r in vv:
                    l,h=decode(r['log_low_exact']),decode(r['log_high_exact']);w=B.interval(l.exp().lower(),h.exp().upper())
                    m,_,_,_=jacobian(chart,(x/chart.eps).log(),w,float(x.mid()),sign) if kind=='ordinary' else outer.slope(chart,label,w,sign)
                    assert m>0 and encode(m)==r['negative_event_slope_lower_exact'];slopes+=1
            length=b-a
            for r in data['signs']:
                cells=r.get('phase_cells',[r['full_phase']] if 'full_phase' in r else [])
                assert cells[0]['t_low_exact']==encode(arb(0)) and cells[-1]['t_high_exact']==encode(arb(1))
                for x0,x1 in zip(cells[:-1],cells[1:]):assert x0['t_high_exact']==x1['t_low_exact']
                for c in cells:
                    A=replay_root(chart,a,b,r['sign'],kind,c,proof);G+=(A.upper()*length*(decode(c['t_high_exact'])-decode(c['t_low_exact']))).upper();count+=1
                A=replay_root(chart,a,b,r['sign'],kind,r['midpoint'],proof);M+=(A.upper()*length).upper();count+=1
            hashes[str(p.relative_to(ROOT))]=digest(p)
    from verify_bv import close
    close(G.upper(),report['complement_geometry_upper']);close(M.upper(),report['complement_midpoint_mass_upper']);close((G+M).upper(),report['complement_original_functional_upper'])
    result=dict(all_passed=True,case=case,replayed_roots=count,replayed_period_aware_slope_boxes=slopes,tiles=128,source_sha256=hashes,
        whole_shell_original_midpoint=True,elapsed_seconds=time.monotonic()-started)
    dump(OUT/f'complement_audit_{case:03d}.json',result);print('complete complement replay',case,'roots',count,flush=True);return result


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--cases',type=int,nargs='+',default=[3,10,24]);a=p.parse_args()
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(max_workers=2) as pool:list(pool.map(run,a.cases))
