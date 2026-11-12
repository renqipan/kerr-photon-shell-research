"""Independent coordinate and interpolation refinements for the 2D area."""
import json,csv
from pathlib import Path
from fast_screen import *
from screen_area import area_sample,write
from validate_screen import load_band
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'


def main():
    fine=load_band();coarse=Band(nodes=1025)
    training=[];coordinates=[]
    for deg in [30.,60.,80.]:
        angle=np.deg2rad(deg)
        a=area_sample(fine,angle,16,173)[0];b=area_sample(coarse,angle,16,173)[0]
        training.append([deg,*a,*b,*b/a-1])
        for seed in [173,439,781,991]:
            for coord in ['log','linear']:
                val,hits,_,_=area_sample(fine,angle,16,seed,coordinate=coord)
                coordinates.append([deg,seed,coord,*val,*hits])
        print('Area diagnostics',deg,flush=True)
    write('area_band_training_convergence.csv',['inclination_deg','fine_band_area','fine_band_solid',
        'fine_source_area','fine_source_solid','coarse_band_area','coarse_band_solid',
        'coarse_source_area','coarse_source_solid','band_area_difference','band_solid_difference',
        'source_area_difference','source_solid_difference'],training)
    write('area_coordinate_checks.csv',['inclination_deg','seed','coordinate','band_area','band_solid',
        'source_area','source_solid','minus_hits','plus_hits'],coordinates)
    result=dict(max_training_relative_area_change=max(max(abs(np.array(r[-4:]))) for r in training))
    assert result['max_training_relative_area_change']<.001
    (OUT/'area_diagnostic_validation.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
