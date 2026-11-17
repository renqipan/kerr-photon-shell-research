"""A full original-functional shell certificate at ordinary inclination 50 deg."""
from stage23_common import *
import finite_complements as fc,verify_complements as replay
from types import SimpleNamespace,FunctionType
from fold_geometry import x_from_fold
from physical_atlas import canonical,sharp_inverse
from verify_bv import close
import csv,time,argparse


CASE=5


def inner_inverse(sc,Z,w):return sharp_inverse(sc.k,Z,w,sc.angle,.004)


def inner_density(sc,Z,w,x):
    k,angle=sc.k,sc.angle;a,l,q=B.parameters(k,x,w);R=30;ss=R*R+a*a*angle.cos()**2;D=(R-1)**2-k*k
    AA=(R*R+a*a)**2-a*a*D*angle.sin()**2;P=R*R+a*a-a*l;RR=P*P-D*(q+(l-a)**2)
    cc=ss*D.sqrt()/(AA.sqrt()*angle.sin());alpha=-cc*l/RR.sqrt();beta2=D*sc.eps*Z**2/RR
    W=(R*R+a*a)*P+a*D*(l-a*angle.sin()**2);num=cc*D.sqrt()*W/(2*RR*RR)
    r=1+x;h=x+(k/x)**2;jac=8*r*r.sqrt()*h/(a*x)*(1+w*x/(2*r*r.sqrt()))*(1+3*w*x/(8*h*r.sqrt()))
    tx=fc.parameter_derivatives(k,x,w,angle)['tx'];assert tx>0
    result=sc.eps.sqrt()*2*num*jac/((1+alpha*alpha+beta2)**arb('1.5')*tx);assert result>0;return result


OUTER=fc.outer
ns=OUTER.__dict__.copy();ns['inverse']=inner_inverse;ns['density']=inner_density
for name in ['slope','event']:
    f=getattr(OUTER,name);ns[name]=FunctionType(f.__code__,ns,name,f.__defaults__)
INNER=SimpleNamespace(inverse=inner_inverse,density=inner_density,slope=ns['slope'],event=ns['event'])


def geometry():
    case=CASE;row=list(csv.DictReader((ROOT/'research/stage9/results/expanded_areas.csv').open()))[case]
    assert row['observer']=='50' and row['kappa']=='0.001' and int(float(row['n'])) in [12,20]
    sc=SimpleNamespace(k=arb('.001'),eps=arb('.01'),angle=50*arb.pi()/180,n=int(float(row['n'])),fold=False)
    rr,_=canonical(case);ul=min(float.fromhex(r['low_hex']) for r in rr);uh=max(float.fromhex(r['high_hex']) for r in rr)
    xl=sc.eps*arb(ul).exp();xh=sc.eps*arb(uh).exp();w=B.interval(0,arb('.01')).nonnegative_part()
    assert fc.theta(sc.k,2*sc.k,w,sc.angle)<0
    assert fc.theta(sc.k,xl,w,sc.angle).upper()<arb('.36') and xh>arb('.45')
    # Physical q_c>=0, x>=k, ell>0 imply the near-branch
    # Theta_x>=8h/x; the inner fold covers the entire lower collar.
    for j in range(128):
        x=B.interval(arb('.002')+arb('.028')*j/128,arb('.002')+arb('.028')*(j+1)/128)
        assert fc.parameter_derivatives(sc.k,x,w,sc.angle)['tx']>0
    assert fc.theta(sc.k,arb('.03'),w,sc.angle).lower()>arb('.36')
    assert fc.parameter_derivatives(sc.k,B.interval(arb('2.2'),arb('2.7')),w,sc.angle)['tx']<0
    assert fc.theta(sc.k,arb('2.2'),w,sc.angle).lower()>20 and fc.theta(sc.k,arb('2.31'),w,sc.angle).upper()<20
    assert fc.theta(sc.k,arb('2.7'),w,sc.angle).upper()<0
    assert fc.parameter_derivatives(sc.k,B.interval(arb('2.7'),arb('3.000001')),w,sc.angle)['tx']<0
    return sc,dict(main_x_low_exact=encode(xl),main_x_high_exact=encode(xh),inner_label_top=6,outer_label_top_squared=20,
        partition='Physical visible shell is covered by the canonical declared main, inner fold 0<=Z<=6, ordinary .45<=x<=2.31, and outer fold 0<=U<=sqrt(20). Positive overlap charges area and isolated midpoint separately.')


def tile(chart,kind,index,a,b,verify,path=''):
    directory=OUT/f'complement_{CASE:03d}';file=directory/(f'{kind}_{index:03d}'+('_'+path if path else '')+'.json')
    mode='ordinary' if kind=='ordinary' else 'outer'
    if file.exists():data=load(file)
    elif verify:
        assert len(path)<6
        middle=((a+b)/2).mid()
        return tile(chart,kind,index,a,middle,verify,path+'0')+tile(chart,kind,index,middle,b,verify,path+'1')
    else:
        try:
            proof=fc.necessary(chart,a,b,mode);signs=[]
            for sign in [-1,1]:
                cells=[fc.root(chart,a,b,arb(j)/8,arb(j+1)/8,sign,mode,proof) for j in range(8)]
                signs.append(dict(sign=sign,phase_cells=cells,midpoint=fc.root(chart,a,b,arb('.5'),arb('.5'),sign,mode,proof)))
            data=dict(case=CASE,kind=kind,index=index,parts=64,path=path,low_exact=encode(a),high_exact=encode(b),completeness=proof,signs=signs);dump(file,data)
        except (AssertionError,ValueError,ZeroDivisionError,OverflowError):
            assert len(path)<6,(kind,index,path)
            middle=((a+b)/2).mid()
            return tile(chart,kind,index,a,middle,verify,path+'0')+tile(chart,kind,index,middle,b,verify,path+'1')
    assert data['low_exact']==encode(a) and data['high_exact']==encode(b)
    if verify:assert data['completeness']==fc.necessary(chart,a,b,mode)
    return [(file,data)]


def run(verify=False,parts=64):
    started=time.monotonic();sc,cover=geometry();directory=OUT/f'complement_{CASE:03d}';directory.mkdir(exist_ok=True)
    G=M=arb(0);roots=slopes=tiles=0;hashes={};mono=load(S11/'results/time_monotonicity_wide_k0.001.json');assert mono['certified']
    for kind in ['inner','ordinary','outer']:
        chart=SimpleNamespace(**vars(sc));chart.eps=arb(1) if kind=='outer' else sc.eps
        kernel=INNER if kind=='inner' else OUTER;fc.outer=kernel;replay.outer=kernel
        mode='ordinary' if kind=='ordinary' else 'outer'
        for i in range(parts):
            top=arb(6) if kind=='inner' else arb(20).sqrt()
            a,b=(arb('.45')+arb('1.86')*i/parts,arb('.45')+arb('1.86')*(i+1)/parts) if kind=='ordinary' else (top*i/parts,top*(i+1)/parts)
            for file,data in tile(chart,kind,i,a,b,verify):
                a0,b0=decode(data['low_exact']),decode(data['high_exact']);x=decode(data['completeness']['full_x_exact'])
                assert x.lower()>=arb(mono['x_low']).upper() and x.upper()<=arb(mono['x_high']).lower()
                for r in data['signs']:
                    assert len(r['phase_cells'])==8
                    for j,c in enumerate(r['phase_cells']):
                        assert c['t_low_exact']==encode(arb(j)/8) and c['t_high_exact']==encode(arb(j+1)/8)
                        A=replay.replay_root(chart,a0,b0,r['sign'],mode,c,data['completeness']) if verify else decode(c['A_exact'])
                        G+=(A.upper()*(b0-a0)/8).upper();roots+=1
                    c=r['midpoint'];assert c['t_low_exact']==c['t_high_exact']==encode(arb('.5'))
                    A=replay.replay_root(chart,a0,b0,r['sign'],mode,c,data['completeness']) if verify else decode(c['A_exact'])
                    M+=(A.upper()*(b0-a0)).upper();roots+=1
                slopes+=len(data['completeness']['slopes']);hashes[str(file.relative_to(ROOT))]=digest(file);tiles+=1
            if i%16==0:print('ordinary full shell', 'replay' if verify else 'generate',kind,i,flush=True)
    fc.outer=replay.outer=OUTER
    main=arb(load(S21/'results/physical_functionals.json')['cases'][CASE]['declared_physical_main_original_functional_upper']).upper()
    if verify:
        report=load(OUT/f'complement_{CASE:03d}.json');assert report['geometry']==cover
        for actual,key in [(G,'complement_geometry_upper'),(M,'complement_midpoint_mass_upper'),(G+M,'complement_original_functional_upper'),(main+G+M,'whole_shell_original_functional_upper')]:close(actual.upper(),report[key])
        report=dict(all_passed=True,case=CASE,tiles=tiles,replayed_roots=roots,replayed_period_aware_slope_boxes=slopes,source_sha256=hashes,elapsed_seconds=time.monotonic()-started)
        dump(OUT/f'complement_audit_{CASE:03d}.json',report)
    else:
        report=dict(all_passed=True,case=CASE,n=sc.n,observer_degrees=50,completed_tiles=tiles,unresolved_tiles=[],geometry=cover,
            reference_label='u=log(x/eps), as in the inherited ordinary-inclination main. Auxiliary inner/outer fold charts charge only positive area and isolated midpoint mass, which are coarea invariant.',
            complement_geometry_upper=str(G.upper()),complement_midpoint_mass_upper=str(M.upper()),complement_original_functional_upper=str((G+M).upper()),
            main_original_functional_upper=str(main),whole_shell_original_functional_upper=str((main+G+M).upper()),full_shell_original_midpoint=True,
            source_sha256={'research/stage11/results/time_monotonicity_wide_k0.001.json':digest(S11/'results/time_monotonicity_wide_k0.001.json')},elapsed_seconds=time.monotonic()-started)
        dump(OUT/f'complement_{CASE:03d}.json',report)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');p.add_argument('--case',type=int,choices=[5,12],default=5);a=p.parse_args();CASE=a.case;run(a.verify)
