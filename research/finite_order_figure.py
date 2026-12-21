"""Draw the post-revision results from the archived Stage 52–54 intervals."""
import argparse
import json
from pathlib import Path

from flint import arb
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT=Path(__file__).resolve().parent
NAVY='#172f42'
BLUE='#176c9d'
TEAL='#007d77'
ORANGE='#bc5521'
GREY='#546774'


def read(path):
    return json.loads(path.read_text())


def segment(ax,y,bounds,color):
    a,b=bounds
    assert a<b
    ax.plot([a,b],[y,y],lw=3.6,color=color,solid_capstyle='butt')
    ax.plot([a,b],[y,y],linestyle='none',marker='|',ms=10,mew=1.5,color=color)


def label(ax,x,title,description):
    ax.text(0,1.21,x,ha='left',va='baseline',transform=ax.transAxes,
            fontsize=10,color=GREY,weight='bold')
    ax.text(0,1.09,title,ha='left',va='baseline',transform=ax.transAxes,
            fontsize=15,color=NAVY,weight='bold')
    ax.text(0,1.006,description,ha='left',va='baseline',transform=ax.transAxes,
            fontsize=10.5,color=GREY)
    ax.spines[['top','left','right']].set_visible(False)
    ax.spines['bottom'].set_color('#9eb0bd')
    ax.set_axisbelow(True)
    ax.tick_params(axis='both',length=0,pad=7,labelsize=10)
    ax.grid(axis='x',color='#e0e8ec',lw=.8)


def figure(caps,out):
    plt.rcParams.update({'text.color':NAVY,'axes.labelcolor':NAVY,
                         'xtick.color':NAVY,'ytick.color':NAVY,'font.size':11,
                         'axes.labelpad':10,'mathtext.fontset':'dejavusans'})
    fig,axes=plt.subplots(1,3,figsize=(15.5,4.8))
    fig.subplots_adjust(left=.072,right=.981,bottom=.267,top=.754,wspace=.46)
    ax=axes[0]
    label(ax,'A    INTERVAL BOUNDS','Late arrival probability',
          r'Effective power over a fourfold increase in $n$')
    times=read(ROOT/'stage52/results/scaling.json')['rows']
    for i,row in enumerate(times[1:]):
        for key,d,color in (('finite',.14,BLUE),('eight',-.14,ORANGE)):
            bounds=list(map(float,map(arb,row[key]['power_from_previous'])))
            segment(ax,1-i+d,bounds,color)
    ax.set(xlim=(.13,.17),xticks=[.13,.14,.15,.16,.17],ylim=(-.45,1.45),
           yticks=[1,0],yticklabels=['2,560 to\n10,240','10,240 to\n40,960'],xlabel='Effective exponent')
    ax.axvline(1/6,color=GREY,ls='--',lw=1.1)
    ax.text(1/6-.0009,1.28,r'$1/6$',ha='right',color=GREY)
    ax.legend([Line2D([],[],lw=3.5,color=c) for c in (BLUE,ORANGE)],
              [r'At $I_e$',r'At $8$'],bbox_to_anchor=(.5,-.31),loc='upper center',
              ncol=2,frameon=False,fontsize=10)
    ax=axes[1]
    label(ax,'B    SAMPLING SENSITIVITY',r'Inner disk, $m=2$',
          r'Five-order phase fit and marginal 95% half-widths')
    test=read(ROOT/'stage53/results/holdout_slope.json')['rows']
    theory=read(ROOT/'stage53/results/comparison.json')['rows']
    handles=[]
    for j,tr in enumerate([1.,.5]):
        case,=[d for d in test if d['transmission']==tr and d['mode']==2]
        model,=[d for d in theory if d['name']=='inner' and d['transmission']==tr and d['mode']==2]
        for name,d,c,marker in [('base',.18,BLUE,'o'),('alternative',0.,ORANGE,'D')]:
            x=case[name]['value']
            h=case[name]['halfwidth']
            h1=ax.errorbar(x,1-j+d,xerr=h,fmt=marker,color=c,lw=1.6,capsize=4,ms=6)
            if j==0:
                handles.append(h1)
        pt,=ax.plot(model['exponent']['quadratic'],1-j-.18,'s',ms=7,color=TEAL)
        if j==0:
            handles.append(pt)
    ax.set(xlim=(.304,.341),xticks=[.31,.32,.33,.34],ylim=(-.45,1.45),
           yticks=[1,0],yticklabels=['Full','Half'],xlabel='Effective exponent')
    ax.axvline(1/3,color=GREY,ls='--',lw=1.1)
    ax.text(1/3-.0009,1.28,r'$1/3$',ha='right',color=GREY)
    ax.legend(handles,['Paired','New last point','Quadratic'],bbox_to_anchor=(.5,-.31),
              loc='upper center',frameon=False,ncol=3,columnspacing=1,handlelength=1.5,fontsize=9.5)
    ax=axes[2]
    # Show the central contrast on its own scale, without stretching the
    # impression of the ratio across an unmarked discontinuity.
    label(ax,'C    INTERVAL BOUNDS','Equatorial cap',
          r'$n=20,\ \kappa=10^{-3},\ s=2$   ·   two scales')
    ax.axis('off')
    near=ax.inset_axes([0,.53,1,.46])
    wide=ax.inset_axes([0,0,1,.30])
    for part in (near,wide):
        part.spines[['top','left','right']].set_visible(False)
        part.spines['bottom'].set_color('#9eb0bd')
        part.set_axisbelow(True)
        part.tick_params(axis='both',length=0,pad=6,labelsize=10)
        part.grid(axis='x',color='#e0e8ec',lw=.8)
    nu=[]
    for j,index in enumerate((-16,-8,16,17,18)):
        r=read(caps/f'certificate_{index}.json')
        assert r['n']==20 and r['s']=='2' and float(r['kappa'])==.001
        nu.append(float(r['nu']))
        interval=[100*float(arb(v)) for v in r['fraction']]
        segment(near if j>=2 else wide,j,interval,TEAL)
    assert nu==[-16.,-8.,-.5,0.,.5]
    near.set(xlim=(3.825,3.93),xticks=[3.84,3.86,3.88,3.90,3.92],ylim=(1.47,4.5),
             yticks=[2,3,4],yticklabels=[rf'$\nu={v:g}$' for v in nu[2:]])
    wide.set(xlim=(2.23,3.61),xticks=[2.4,2.8,3.2,3.6],ylim=(-.5,1.5),
             yticks=[0,1],yticklabels=[rf'$\nu={v:g}$' for v in nu[:2]],
             xlabel=r'Conditional fraction $G_{\rm cap}/G$ (%)')
    ax.text(.5,-.388,r'$i=i_*+\nu\kappa^{2/3}$',transform=ax.transAxes,
            color=GREY,ha='center',fontsize=11)
    out.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(out,dpi=185,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=ROOT/'figures/finite_order.png')
    p.add_argument('--caps',type=Path,default=ROOT/'stage54/results')
    args=p.parse_args()
    figure(args.caps,args.output)
