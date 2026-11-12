"""Two-dimensional finite-source screen area, with scrambled Sobol refinement.

Area and solid angle only. No radiative flux. Scramble scatter is a numerical
error diagnostic, not a rigorous confidence guarantee for arbitrary functions.
"""
import csv,json,time,argparse
from pathlib import Path
from fast_screen import *
from scipy.stats import qmc
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'results';OUT.mkdir(exist_ok=True)


def write(name,header,rows):
    with (OUT/name).open('w',newline='') as f:
        z=csv.writer(f,lineterminator='\n');z.writerow(header);z.writerows(rows)


def area_sample(band,angle,power,seed,order=128,edges=65,keep=False,coordinate='log'):
    us=np.linspace(0,1,edges)
    bound=np.array([band.visible_edges(angle,u) for u in us])
    L=interpolate.CubicSpline(us,bound[:,0]);H=interpolate.CubicSpline(us,bound[:,1])
    points=qmc.Sobol(d=2,scramble=True,seed=seed).random_base2(power)
    sums=np.zeros(4);hitcount=np.zeros(2,dtype=int);samples=[];fallback=0
    for start in range(0,len(points),512):
        u,v=points[start:start+512].T
        low=L(u);high=H(u)
        if coordinate=='log':
            x=low*np.exp(np.log(high/low)*np.sin(np.pi*v/2)**2)
            xv=x*np.log(high/low)*np.pi/2*np.sin(np.pi*v)
        else:
            x=low+(high-low)*np.sin(np.pi*v/2)**2
            xv=(high-low)*np.pi/2*np.sin(np.pi*v)
        w,dt=band.offsets(x,u)
        a,l,q,_,_=parameters(band.k,x,w)
        T=q+a*a*np.cos(angle)**2-l*l/np.tan(angle)**2
        # Independently resolve extremely close visibility-edge samples.
        for j in np.flatnonzero(T<1e-11):
            ll,hh=band.visible_edges(angle,float(u[j]));fallback+=1
            if coordinate=='log':
                x[j]=ll*np.exp(np.log(hh/ll)*np.sin(np.pi*v[j]/2)**2)
                xv[j]=x[j]*np.log(hh/ll)*np.pi/2*np.sin(np.pi*v[j])
            else:
                x[j]=ll+(hh-ll)*np.sin(np.pi*v[j]/2)**2
                xv[j]=(hh-ll)*np.pi/2*np.sin(np.pi*v[j])
        w,dt=band.offsets(x,u)
        mino,radphi=radial_integrals(band.k,x,w,order=order)
        a,l,q,_,_=parameters(band.k,x,w)
        for si,sign in enumerate([-1,1]):
            th,ph,Tpolar=angular_endpoint(a,l,q,angle,sign,mino)
            dot=np.sin(th)*np.cos(radphi+ph)
            al,be,Theta,jac=screen_geometry(band.k,x,w,angle,sign)
            if np.any(Theta<=0):raise ValueError('Unresolved visibility boundary')
            weight=jac*w*xv*dt
            solid=weight/(1+al*al+be*be)**1.5
            hit=dot>=np.cos(.4)
            sums[0]+=sum(weight);sums[1]+=sum(solid)
            sums[2]+=sum(weight*hit);sums[3]+=sum(solid*hit)
            hitcount[si]+=sum(hit)
            if keep:
                # Diagnostic geometry subset, not the samples used to
                # estimate area: all points above contribute to the sums.
                for j in np.flatnonzero(hit)[:1]:
                    samples.append([seed,start+j,sign,x[j],w[j],mino[j]/Tpolar[j],
                        al[j],be[j],th[j],float((-(radphi[j]+ph[j])+np.pi)%(2*np.pi)-np.pi),
                        dot[j],weight[j],solid[j]])
    return sums/len(points),hitcount,samples,fallback


def main(powers=(18,20)):
    band=Band(nodes=2049)
    write('band_edges.csv',['log_x','minus_log_w_N8','minus_log_w_N9'],
        [[x,band.t[0](x),band.t[1](x)] for x in band.logx])
    rows=[];samples=[];start=time.monotonic()
    for deg in [30.,60.,80.]:
        angle=np.deg2rad(deg)
        for power in powers:
            for seed in [173,439,781,991]:
                val,hits,samp,fallback=area_sample(band,angle,power,seed,keep=(power==max(powers) and seed==173))
                rows.append([deg,power,seed,2**power,*val,*hits,fallback])
                samples.extend([[deg,power,*r] for r in samp])
            print('Area',deg,power,'means',np.mean([r[4:8] for r in rows if r[0]==deg and r[1]==power],axis=0),
                  'elapsed',time.monotonic()-start,flush=True)
            write('area_scrambles.csv',['inclination_deg','power','seed','samples_per_sign',
                'band_screen_area','band_solid_angle','source_screen_area','source_solid_angle',
                'minus_sign_hits','plus_sign_hits','edge_fallbacks'],rows)
    write('connected_area_samples.csv',['inclination_deg','power','seed','index','sign','critical_x','w',
        'N_half','screen_alpha','screen_beta','source_theta','source_phi','cap_dot',
        'area_weight','solid_angle_weight'],samples)
    checks=[]
    for deg in [30.,60.,80.]:
        for order,edges in [(192,65),(128,129)]:
            power=min(powers)
            val,hits,_,fb=area_sample(band,np.deg2rad(deg),power,173,order=order,edges=edges)
            base=next(r for r in rows if r[0]==deg and r[1]==power and r[2]==173)
            checks.append([deg,order,edges,*val,*np.array(val)/np.array(base[4:8])-1])
    write('area_quadrature_checks.csv',['inclination_deg','radial_order','edge_nodes',
        'band_area','band_solid_angle','source_area','source_solid_angle',
        'band_area_difference','band_solid_difference','source_area_difference','source_solid_difference'],checks)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--powers',nargs='+',type=int,default=[18,20])
    main(tuple(p.parse_args().powers))
