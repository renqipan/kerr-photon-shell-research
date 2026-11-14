"""Record the observed obstruction to a tight whole-domain BV certificate."""
from pathlib import Path
import json,time
import jet_kerr as J
import integral_jets as I
from expanded_checks import E,critical_shift,np
from interval_jets import arb
OUT=Path(__file__).resolve().parent/'results'


def main():
    with critical_shift(0,.001):
        z=E.event_map(.001,20,np.array([.5]),-1,'60',np.array([1.26]),order=256)
    x,w=map(float,[z['x'][0],z['w'][0]])
    base=J.field(arb(.001),arb(x),arb(w),arb(np.pi/3),20,-1)
    records=[]
    for mode in ['duplication','integral_96','integral_768']:
        if mode.startswith('integral'):
            I.PANELS=int(mode.split('_')[1]);J.rf=I.rf
            J.F=lambda s,m:s*I.rf(1-s*s,1-m*s*s,1)
            J.Pi=lambda n,s,m:J.F(s,m)+n*s**3/3*I.rj(1-s*s,1-m*s*s,1,1-n*s*s)
        for radius in ['0','1e-11','1e-8','1e-6','1e-4','1e-3']:
            start=time.monotonic();r=arb(radius)
            try:
                value=J.field(arb(.001),arb(x)*(1+arb(0,r)),arb(w)*(1+arb(0,r)),arb(np.pi/3),20,-1)
                assert all(value[key].contains(base[key].mid()) for key in ['A','B','Bt','speed'])
                records.append(dict(method=mode,relative_input_radius=radius,status='finite_local_enclosure',
                    B=str(value['B']),Bt=str(value['Bt']),phase_speed=str(value['speed']),
                    relative_B_interval_width=float((value['B'].upper()-value['B'].lower())/base['B'].mid())))
            except (ValueError,ZeroDivisionError) as e:
                records.append(dict(method=mode,relative_input_radius=radius,status='needs_subdivision',reason=str(e)))
            records[-1]['seconds']=time.monotonic()-start
    result=dict(records=records,whole_domain_BV_integral_certified=False,
        conclusion='Exact local Taylor coefficients remove finite differencing, but their interval dependency and radial/angular cancellation prevent a tight whole-domain integration at this resolution. A successful scalar check is not a global certificate.')
    (OUT/'box_diagnostics.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))


if __name__=='__main__':main()
