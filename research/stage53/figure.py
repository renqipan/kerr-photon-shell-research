"""Visualize the moving boundary and finite-order phase discrepancies."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from coefficients import OUT,HERE,S50
from comparison import read


def draw(directory,filename):
    data=read(directory,'comparison')
    hold=read(S50/'results','holdout')
    c=read(directory,'coefficients')['inner']
    rows=[r for r in data['rows'] if r['name']=='inner' and r['mode']==2]
    full,half=rows
    assert [full['transmission'],half['transmission']]==[1.,.5]
    h=np.asarray(data['h'])
    ink='#1e354a'
    blue='#145e85'
    rust='#b5481d'
    slate='#53667a'
    plt.rcParams.update({'font.size':10.4,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelcolor':ink,'axes.edgecolor':'#8C9CA7','text.color':ink,
                         'xtick.color':ink,'ytick.color':ink,'mathtext.fontset':'stix',
                         'axes.titleweight':'bold','axes.titlepad':12})
    fig,(a,b)=plt.subplots(1,2,figsize=(11.5,4.85))
    fig.subplots_adjust(left=.076,right=.978,bottom=.16,top=.765,wspace=.24)
    fig.text(.076,.925,'Finite-order effects in the second harmonic',fontsize=15,fontweight='bold')
    fig.text(.978,.925,r'$R/M\in[1.24,10]$    •    $s=2$    •    $\tau_{\rm edge}=0.45$',ha='right',fontsize=11)
    a.set_title('Half transmission and the blocking boundary',loc='left')
    a.set_xlabel(r'$h=\sqrt{x_e}$  (higher orders to the left)',fontsize=11)
    a.set_ylabel(r'$|c_2|$',fontsize=15)
    x=np.linspace(0.,h[0],140)
    linear=c['mag0'][1][1]+x*c['mag1'][1][1]
    quad=linear+x*x*c['mag2'][1][1]
    a.plot(x,linear,ls=':',color=slate,lw=1.8,label='Linear')
    a.plot(x,quad-x*x*c['boundary_mag2'][1][1],ls='--',color=blue,lw=1.5,label='Quadratic, fixed boundary')
    a.plot(x,quad,color=rust,lw=2,label='Quadratic, moving boundary')
    a.scatter(h,half['curve']['magnitude'],s=30,edgecolor=rust,linewidths=1.3,facecolor='white',
              zorder=4,label='Cycle mean')
    a.scatter(0.,c['mag0'][1][1],color=rust,marker='s',s=18,zorder=4)
    a.set_xlim(-.0035,.116)
    a.set_ylim(.214,.231)
    a.set_xticks(np.arange(0.,.12,.02))
    a.legend(fontsize=9.3,frameon=False,loc='lower left')
    b.set_title('Windowed phase relative to the cycle mean',loc='left')
    b.set_xlabel('Polar order',fontsize=11)
    b.set_ylabel('Phase difference (mrad)',fontsize=11)
    ix=np.arange(5)
    b.axhline(0.,lw=1.,color=slate)
    for j,(row,color) in enumerate(zip(rows,(blue,rust),strict=True)):
        base=np.asarray(row['curve']['phase'][:5])
        phase=np.asarray(row['direct']['phase'])
        err=np.asarray(row['direct']['phase_half'])
        b.errorbar(ix+(2*j-1)*.095,1000*(phase-base),1000*err,color=color,elinewidth=1.1,
                   ls='none',marker='o',ms=5,mfc='white',mec=color,mew=1.3,capsize=2.6)
        b.errorbar(4.48+.19*j,1000*(hold['phase']['value'][j][1]-base[-1]),
                   1000*hold['phase']['halfwidth'][j][1],color=color,elinewidth=1.1,
                   ls='none',marker='D',ms=4.8,mfc=color,capsize=2.5)
    b.set_xticks(ix,[f'{n:,}' for n in data['n'][:5]],fontsize=9.5)
    b.set_xlim(-.38,4.89)
    b.set_ylim(-36,27)
    for ax in (a,b):
        ax.set_axisbelow(True)
        ax.grid(axis='y',lw=.6,color='#DAE1E7')
    handles=[Line2D([],[],color=blue,lw=2,label='Transparent'),
             Line2D([],[],color=rust,lw=2,label='Half'),
             Line2D([],[],color=slate,marker='o',mfc='white',ls='none',label='Paired'),
             Line2D([],[],color=slate,marker='D',ls='none',label='Separate')]
    b.legend(handles=handles,frameon=False,ncol=2,loc='lower left',fontsize=9.3,
             handlelength=1.45,columnspacing=1.2)
    filename.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(filename,dpi=170)
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--directory',type=Path,default=OUT)
    parser.add_argument('--output',type=Path,default=HERE/'figures/second.png')
    args=parser.parse_args()
    draw(args.directory,args.output)
