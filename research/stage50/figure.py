"""Four panels separating the approaches of disk magnitude and phase."""
from pathlib import Path
import argparse
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from paired import OUT, HERE


def draw(filename,out):
    report=json.loads(filename.read_text())
    extra=json.loads((filename.parent/'holdout.json').read_text())
    h=np.r_[0.,report['h'][::-1]]
    rows=report['rows']
    colors={1.:'#155681',.5:'#B6411D'}
    gray='#314759'
    plt.rcParams.update({'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.labelcolor':gray,'axes.edgecolor':'#8C9CA7','text.color':'#1D3449',
                         'xtick.color':gray,'ytick.color':gray,'mathtext.fontset':'stix',
                         'axes.titleweight':'bold','axes.titlepad':12})
    fig,axes=plt.subplots(2,2,figsize=(10.6,6.5),sharex=True)
    fig.subplots_adjust(top=.8,bottom=.14,left=.10,right=.965,wspace=.25,hspace=.23)
    fig.text(.10,.95,'Approach to the disk harmonics',fontsize=15,fontweight='bold')
    fig.text(.965,.95,r'$R/M\in[1.24,10]$   •   $s=2$   •   $\tau_{\rm edge}=0.45$',ha='right',fontsize=11)
    for row in rows:
        j=row['m']-1
        tr=row['transmission']
        color=colors[tr]
        ax,phase=axes[j]
        for panel,metric,avgkey,prediction,limit in (
            (ax,'magnitude','average_amplitude','predicted_amplitude',row['limit']),
            (phase,'phase_offset','average_phase','predicted_phase',0.)):
            # The square points at h=0 are analytical limits.
            panel.plot(h,np.r_[limit,row[prediction][::-1]],color=color,ls='--',lw=1.4)
            panel.plot(h,np.r_[limit,row[avgkey][::-1]],color=color,lw=1.8,alpha=.9)
            panel.plot(0.,limit,marker='s',ms=4.5,color=color)
            panel.errorbar(h[1:],row[metric]['value'][::-1],row[metric]['halfwidth'][::-1],
                           ls='none',marker='o',markersize=5.,mec=color,mfc='white',mew=1.2,
                           elinewidth=1.15,ecolor=color,capsize=2.5)
            check=extra['magnitude' if metric=='magnitude' else 'phase']
            idx=0 if tr==1. else 1
            panel.errorbar(h[1]-.002,check['value'][idx][j],check['halfwidth'][idx][j],
                           marker='D',markersize=4.6,color=color,capsize=2.,elinewidth=1.)
        ax.set_ylabel(r'$|c_'+str(j+1)+r'|$',fontsize=15)
        phase.set_ylabel(r'$\arg(c_'+str(j+1)+r'/c_{'+str(j+1)+r',*})$  (rad)',fontsize=12)
    axes[0,0].set_title('Normalized magnitude',loc='left')
    axes[0,1].set_title('Phase relative to the limit',loc='left')
    for panel in axes.flat:
        panel.set_xlim(-.003,.117)
        panel.set_xticks(np.arange(0,.12,.02))
        panel.set_axisbelow(True)
        panel.grid(axis='y',lw=.6,color='#DAE1E7')
    for panel in axes[-1]:
        panel.set_xlabel(r'$h=\sqrt{x_e}$   (higher orders to the left)',fontsize=11.5)
    handles=[Line2D([],[],color=colors[tr],lw=2.2,label=label)
             for tr,label in ((1.,'Transparent'),(.5,'Half transmission'))]
    handles.extend([Line2D([],[],color=gray,marker='o',mfc='white',ls='none',label='Paired samples'),
                    Line2D([],[],color=gray,marker='D',ls='none',label='Extra sample'),
                    Line2D([],[],color=gray,ls='-',label='Cycle average'),
                    Line2D([],[],color=gray,ls='--',label='First correction')])
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.088,.925),frameon=False,
               ncol=6,fontsize=10.0,columnspacing=1.3,handlelength=1.5,handletextpad=.5)
    out.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(out,dpi=180)
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,default=OUT/'estimates.json')
    parser.add_argument('--output',type=Path,default=HERE/'figures/paired.png')
    args=parser.parse_args()
    draw(args.input,args.output)
