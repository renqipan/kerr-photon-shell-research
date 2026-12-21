"""Plot finite physical exponent enclosures separately from the fixed sample."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from flint import arb,ctx

HERE=Path(__file__).resolve().parent


def draw(folder,file):
    ctx.prec=128
    data=json.loads((folder/'bounds.json').read_text())['exponents']
    sample=json.loads((folder/'exponents.json').read_text())['rows']
    tr=['Transparent','Half transmission']
    colors=['#16648b','#ad421c']
    ink='#183547'
    plt.rcParams.update({'font.size':10,'axes.spines.right':False,'axes.spines.top':False,
                         'text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.labelcolor':ink,
                         'axes.edgecolor':'#a6b3bb','mathtext.fontset':'stix'})
    fig,(left,right)=plt.subplots(1,2,figsize=(11.8,4.9))
    fig.subplots_adjust(left=.115,right=.967,bottom=.22,top=.76,wspace=.47)
    fig.text(.04,.92,'The finite phase exponent of the second harmonic',fontsize=15,weight='bold')
    fig.text(.967,.92,r'$1.24\leq R/M\leq 10$    •    $s=2$    •    $\tau_{\rm edge}=0.45$',ha='right',fontsize=11)
    left.set_title('Physical enclosures',weight='bold',fontsize=12,loc='left',pad=12)
    right.set_title('Five-order sample with 95% half-widths',weight='bold',fontsize=12,loc='left',pad=12)
    for i,(x,y) in enumerate(zip(data[1::2],sample[1::2],strict=True)):
        assert x['m']==y['m']==2 and y['transmission']==x['transmission']==[1.,.5][i]
        color=colors[i]
        delta=(1-2*i)*.118
        for j,(lower,upper) in enumerate(x['intervals']):
            a,b=float(arb(lower)),float(arb(upper))
            left.plot([a,b],[2-j+delta]*2,color=color,lw=2.7,marker='|',ms=9,mew=1.3,
                      solid_capstyle='butt')
        for j,label in enumerate(('observed','corrected')):
            v=y[label]
            right.errorbar(v['value'],1-j+delta,xerr=v['halfwidth'],color=color,
                           lw=1.5,capsize=4,ms=4,mew=1.2,marker='o')
    left.set_yticks([2,1,0],['2,560 → 10,240','10,240 → 40,960','All three orders'])
    right.set_yticks([1,0],['Original phase',r'After $h^2$ subtraction'])
    left.set_ylim(-.49,2.5)
    right.set_ylim(-.47,1.5)
    left.set_xlim(.3257,.3341)
    right.set_xlim(.3289,.3346)
    left.set_xticks([.326,.328,.330,.332,.334])
    right.set_xticks([.329,.330,.331,.332,.333,.334])
    for panel in (left,right):
        panel.axvline(1/3,ls='--',lw=1.2,color='#526575')
        panel.grid(axis='x',color='#e0e5e9',lw=.7)
        panel.set_axisbelow(True)
        panel.tick_params(axis='y',length=0)
        panel.set_xlabel(r'Finite-range exponent $\alpha$',fontsize=11)
    symbols=[Line2D([],[],color=c,lw=2.5,label=v) for c,v in zip(colors,tr)]
    symbols.append(Line2D([],[],color='#526575',lw=1.2,ls='--',label=r'Asymptotic $1/3$'))
    fig.legend(handles=symbols,loc='lower center',ncol=3,frameon=False)
    file.parent.mkdir(exist_ok=True,parents=True)
    fig.savefig(file,dpi=145)
    plt.close(fig)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--directory',type=Path,default=HERE/'results')
    p.add_argument('--output',type=Path,default=HERE/'figures/phase.png')
    args=p.parse_args()
    draw(args.directory,args.output)
