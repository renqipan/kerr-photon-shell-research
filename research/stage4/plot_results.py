from pathlib import Path
import os,csv
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results'
os.environ.setdefault('MPLCONFIGDIR',str(ROOT/'.cache'/'matplotlib'))
from fast_screen import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def read(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))


def main():
    limit=read('full_shell_cubic_limit.csv');finite=read('finite_full_shell_limit.csv')
    fig,ax=plt.subplots(1,3,figsize=(14,4),constrained_layout=True)
    s=[float(r['s']) for r in limit]
    ax[0].loglog(s,[float(r['F_over_saddle']) for r in limit],'o-')
    ax[0].axhline(1,color='k',ls=':')
    ax[0].set(xlabel='Scaled order s',ylabel='F(s) / leading saddle',title='Full-shell crossover')
    ax[1].semilogx(s,[float(r['tag_transition_fraction']) for r in limit],'o-',label='Critical label')
    ax[1].semilogx(s,[float(r['turn_transition_fraction']) for r in limit],'s-',label='Actual periapsis')
    ax[1].set(xlabel='Scaled order s',ylabel='Conditional fraction',title='Scaled radial interval [0.5, 4]')
    ax[1].legend(fontsize=8)
    for ss in [2.,4.,8.]:
        r=sorted([v for v in finite if float(v['s'])==ss],key=lambda z:float(z['kappa']))
        ax[2].loglog([float(z['kappa']) for z in r],[abs(float(z['matched_difference'])) for z in r],'o-',label=f's={ss:g}')
    ax[2].axhline(.01,color='k',ls='--',label='1%')
    ax[2].set(xlabel='Kappa',ylabel='Absolute relative deviation',title='Finite-R matching: tested grid')
    ax[2].legend(fontsize=8)
    fig.savefig(OUT/'full_shell_limit.png',dpi=170);plt.close(fig)
    area=read('area_estimates.csv');samples=read('connected_area_samples.csv')
    fig,ax=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
    r=[z for z in area if z['quantity']=='source_solid_angle']
    ax[0].errorbar([float(z['inclination_deg']) for z in r],[float(z['mean']) for z in r],
        yerr=[float(z['empirical_t95_halfwidth']) for z in r],fmt='o',capsize=6)
    ax[0].set_yscale('log');ax[0].set_xticks([30,60,80])
    ax[0].set(xlabel='Observer inclination (deg)',ylabel='Source-connected solid angle (sr)',
        title='8 <= polar duration <= 9; geometric area')
    for deg in [30.,60.,80.]:
        r=[z for z in samples if float(z['inclination_deg'])==deg]
        ax[1].scatter([float(z['critical_x']) for z in r],[float(z['N_half']) for z in r],
            s=1,alpha=.45,label=f'{deg:g} deg')
    ax[1].set_xscale('log');ax[1].set(xlabel='Critical radius label x',ylabel='Continuous polar duration',
        title='Connected 2D rays: diagnostic subset')
    ax[1].legend(markerscale=5,fontsize=8)
    fig.savefig(OUT/'source_screen_areas.png',dpi=170);plt.close(fig)
    fig,ax=plt.subplots(1,3,figsize=(13,4),constrained_layout=True)
    for j,deg in enumerate([30.,60.,80.]):
        r=[z for z in samples if float(z['inclination_deg'])==deg]
        sc=ax[j].scatter([float(z['screen_alpha']) for z in r],[float(z['screen_beta']) for z in r],
            c=[float(z['N_half']) for z in r],s=1,cmap='viridis',vmin=8,vmax=9)
        ax[j].set(xlabel='ZAMO gnomonic alpha',ylabel='ZAMO gnomonic beta',title=f'{deg:g} deg: connected directions')
        ax[j].set_aspect('equal')
    fig.colorbar(sc,ax=ax,label='Continuous polar duration')
    fig.savefig(OUT/'connected_screen_directions.png',dpi=170);plt.close(fig)


if __name__=='__main__':main()
