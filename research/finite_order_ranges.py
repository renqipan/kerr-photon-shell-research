"""Draw the exact-s cap, the CDF bounds and two independent disk designs."""
import argparse
import gzip
import json
from pathlib import Path

from flint import arb
from matplotlib.lines import Line2D
from finite_order_figure import read, segment, label, plt, BLUE, NAVY, TEAL, ORANGE, GREY, ROOT


def cap_ranges(ax):
    label(ax,'A    INTERVAL BOUNDS','Cap fraction at fixed $s=2$',
          r'Offset $\nu$ from the critical inclination   ·   two scales')
    ax.axis('off')
    top=ax.inset_axes([0,.565,1,.42])
    bottom=ax.inset_axes([0,0,1,.42])
    for part,offsets in ((top,[-.5,0,.5]),(bottom,[-16,-14,-8])):
        part.spines[['top','left','right']].set_visible(False)
        part.spines['bottom'].set_color('#9eb0bd')
        part.set_axisbelow(True)
        part.tick_params(axis='both',length=0,pad=6,labelsize=10)
        part.grid(axis='x',color='#e0e8ec',lw=.8)
        part.set(ylim=(-.55,2.55),yticks=[0,1,2],
                 yticklabels=[rf'$\nu={v:g}$' for v in offsets])
    top.set(xlim=(3.83,3.99),xticks=[3.84,3.88,3.92,3.96])
    bottom.set(xlim=(2.20,4.16),xticks=[2.4,2.8,3.2,3.6,4.0],
               xlabel=r'Conditional fraction $G_{\rm cap}/G$ (%)')
    for n,stage,indices,color,shift in (
            (20,54,[-16,None,-8,16,17,18],TEAL,.14),
            (93,55,[54,None,55,51,52,53],BLUE,-.14)):
        for j,i in enumerate(indices):
            if i is None:
                if n==93:
                    continue
                row=read(ROOT/'stage56/results/window/turnover.json')
            else:
                row=read(ROOT/f'stage{stage}/results/certificate_{i}.json')
            assert row['n']==n and row['s']=='2' and float(row['nu'])==[-16,-14,-8,-.5,0,.5][j]
            part=top if j>=3 else bottom
            interval=[100*float(arb(v)) for v in row['fraction']]
            assert part.get_xlim()[0]<interval[0]<interval[1]<part.get_xlim()[1]
            segment(part,j%3+(shift if i is not None else 0),interval,color)
    ax.legend([Line2D([],[],lw=3.5,color=c) for c in (TEAL,BLUE)],
              ['$n=20$','$n=93$'],loc='upper center',bbox_to_anchor=(.5,-.26),
              frameon=False,ncol=2,fontsize=10)


def time_ranges(ax):
    label(ax,'B    UNIFORM CDF ERROR','Two paths in spin and angle',
          'Bounds for both corrected time laws')
    data=ROOT/'stage57/results'
    rows=json.loads(gzip.decompress((data/'bands.json.gz').read_bytes()))
    xs=[r['n'][0] for r in rows]+[rows[-1]['n'][1]]
    high=[max(float(arb(r['transport'][k+'_physical_upper'])) for k in ('signed','positive'))
          for r in rows]
    cap=read(data/'critical_path.json')
    assert max(float(arb(cap[k+'_at_half_max'])) for k in ('signed','positive'))<.829
    ax.set(xscale='log',yscale='log',xlim=(1200,100000),ylim=(7.e-8,1.05),
           xlabel='Polar order $n$')
    ax.spines['left'].set_visible(True)
    ax.spines['left'].set_color('#9eb0bd')
    ax.set_xticks([1200,1.e4,1.e5],['1,200','10,000','100,000'])
    ax.set_yticks([1.e-6,1.e-4,1.e-2,1.])
    ax.minorticks_off()
    ax.grid(axis='y',color='#e0e8ec',lw=.8)
    ax.step(xs,high+high[-1:],where='post',lw=2,color=BLUE)
    ax.fill_between(xs,7.e-8,high+high[-1:],step='post',color=BLUE,alpha=.09)
    ax.axhline(.171,lw=2,color=ORANGE)
    ax.axhspan(.171,1.,color=ORANGE,alpha=.09)
    ax.text(1580,.31,r'Error $>0.171$',color=ORANGE,fontsize=10,va='bottom')
    ax.text(1580,.05,r'$\tau_{\rm edge}=4(3/2)^{3/2}n^{-2}$',color=ORANGE,fontsize=10)
    ax.text(2700,.00029,r'$\tau_{\rm edge}\in[0.449,0.451]$',color=BLUE,fontsize=10)
    ax.text(2700,.000062,r'Error $<0.885\,n^{-4/3}$',color=BLUE,fontsize=10)
    ax.text(.5,-.342,'Lower and upper bounds on separate paths',
            fontsize=9.5,color=GREY,ha='center',transform=ax.transAxes)


def phase_ranges(ax):
    label(ax,'C    INNER DISK','Second-harmonic phase',
          'Effective exponents from two order ranges')
    data=ROOT/'stage58/results'
    proof=read(data/'bounds.json')['exponents']
    sample=read(data/'exponents.json')
    assert sample['orders']==[1280,5120,20480,81920,327680]
    handles=[]
    for y,tr in [(1,1.),(0,.5)]:
        exact,=[r for r in proof if r['transmission']==tr and r['m']==2]
        diag,=[r for r in sample['rows'] if r['transmission']==tr and r['m']==2]
        segment(ax,y+.21,list(map(float,exact['intervals'][-1])),TEAL)
        if y==1:
            handles.append(Line2D([],[],lw=3.5,color=TEAL))
        for key,d,c,marker in [('observed',0,BLUE,'o'),('corrected',-.21,ORANGE,'D')]:
            x=diag[key]
            h=ax.errorbar(x['value'],y+d,xerr=x['halfwidth'],fmt=marker,
                          color=c,lw=1.4,markersize=5,capsize=5)
            if y==1:
                handles.append(h)
    ax.set(ylim=(-.47,1.57),xlim=(.3275,.33485),xticks=[.328,.330,.332,.334],
           yticks=[0,1],yticklabels=['Half','Full'],xlabel='Effective exponent')
    ax.axvline(1/3,color=GREY,lw=1.1,ls='--')
    ax.text(1/3-.00014,1.36,'$1/3$',color=GREY,fontsize=10,ha='right')
    ax.legend(handles,['3 orders','5 orders',r'5 corrected'],ncol=3,
              frameon=False,loc='upper center',bbox_to_anchor=(.5,-.26),
              fontsize=9.5,columnspacing=1,handlelength=1.4,handletextpad=.55)


def draw(out):
    plt.rcParams.update({'text.color':NAVY,'axes.labelcolor':NAVY,
        'xtick.color':NAVY,'ytick.color':NAVY,'font.size':11,'axes.labelpad':10,
        'mathtext.fontset':'dejavusans'})
    fig,axes=plt.subplots(1,3,figsize=(16,5.2))
    fig.subplots_adjust(left=.064,right=.974,bottom=.255,top=.766,wspace=.39)
    for func,axis in zip((cap_ranges,time_ranges,phase_ranges),axes):
        func(axis)
    out.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(out,dpi=185,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'figures/finite_order_ranges.png')
    draw(parser.parse_args().output)
