"""Validate actual selected 2D rays with independent angular/Hamilton ODEs."""
import csv,json
from pathlib import Path
from fast_screen import *
from normal_tube import separated_endpoint,trace_to_source
from high_precision import reference
import mpmath as mp
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'


def main():
    with (OUT/'connected_area_samples.csv').open() as f:rows=list(csv.DictReader(f))
    checks=[];ham=[];precision=[]
    for deg in [30.,60.,80.]:
        subset=[r for r in rows if float(r['inclination_deg'])==deg]
        for j in [0,len(subset)//3,2*len(subset)//3]:
            r=subset[j];x=float(r['critical_x']);w=float(r['w']);sign=int(r['sign']);angle=np.deg2rad(deg)
            z=separated_endpoint(.001,x,w,angle,sign)
            checks.append([deg,x,w,sign,float(r['N_half']),z['N_half'],
                float(r['source_theta'])-z['source_theta'],float(r['cap_dot'])-z['cap_dot'],z['source_hit']])
            if w>1e-5:
                hh=trace_to_source(.001,x,w,angle,sign,rtol=2e-12)
                ham.append([deg,x,w,sign,hh['duration_error'],hh['cap_dot']-z['cap_dot'],
                    hh['max_normalized_H'],hh['max_Carter_drift'],hh['radial_turns'],hh['source_hit']])
            if deg==30. and j==0:
                exact=reference(.001,x,w,dps=90)
                md,rph=radial_integrals(.001,np.array([x]),np.array([w]),order=192)
                with mp.workdps(100):
                    err=float(abs(mp.mpf(float(md[0]))/exact[0]-1))
                    perr=float(abs(mp.mpf(float(-rph[0]))-exact[1]))
                precision.append([deg,x,w,float(md[0]),mp.nstr(exact[0],92),err,
                    float(-rph[0]),mp.nstr(exact[1],92),perr])
    def save(name,header,data):
        with (OUT/name).open('w',newline='') as f:
            z=csv.writer(f,lineterminator='\n');z.writerow(header);z.writerows(data)
    save('selected_2D_endpoint_checks.csv',['inclination_deg','x','w','sign','N_fast','N_reference',
        'theta_difference','dot_difference','reference_source_hit'],checks)
    save('selected_2D_full_hamilton.csv',['inclination_deg','x','w','sign','duration_error','dot_difference',
        'normalized_H','Carter_drift','radial_turns','source_hit'],ham)
    save('selected_2D_mp90.csv',['inclination_deg','x','w','double_mino','mp90_mino','relative_error',
        'double_radial_phi','mp90_radial_phi','absolute_phi_error'],precision)
    result=dict(endpoint_rays=len(checks),full_Hamilton_rays=len(ham),
        max_endpoint_dot_difference=max(abs(r[7]) for r in checks),
        max_full_Hamilton_duration_error=max(abs(r[4]) for r in ham),
        max_full_Hamilton_dot_difference=max(abs(r[5]) for r in ham),
        max_mp90_radial_phi_error=max(r[-1] for r in precision))
    print('Selected 2D physical checks',result,flush=True)
    assert result['max_endpoint_dot_difference']<1e-7
    assert result['max_full_Hamilton_duration_error']<1e-6
    assert result['max_full_Hamilton_dot_difference']<1e-4
    assert result['max_mp90_radial_phi_error']<1e-7
    assert all(r[-1] for r in checks) and all(r[-1] and r[-2]==1 for r in ham)
    (OUT/'selected_area_physics_validation.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
