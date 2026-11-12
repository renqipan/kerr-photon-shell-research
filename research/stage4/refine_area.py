"""Additional independent scrambles for the most oscillatory 80-degree case."""
from screen_area import *
from validate_screen import load_band


def main():
    band=load_band();rows=[]
    for seed in [1237,1871,2389,3001]:
        val,hits,_,fb=area_sample(band,np.deg2rad(80.),20,seed)
        rows.append([80.,20,seed,2**20,*val,*hits,fb])
        write('area_extra_scrambles.csv',['inclination_deg','power','seed','samples_per_sign',
            'band_screen_area','band_solid_angle','source_screen_area','source_solid_angle',
            'minus_sign_hits','plus_sign_hits','edge_fallbacks'],rows)
        print('Additional 80-degree scramble',seed,val,flush=True)


if __name__=='__main__':main()
