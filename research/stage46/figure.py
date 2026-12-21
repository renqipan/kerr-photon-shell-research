"""Plot the reference path with the sampled error and launch diagnostics."""
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullLocator

from corrected_cdf import ROOT


def reference(path):
    return [r for r in json.loads((ROOT/path).read_text())['rows']
            if r['s']==2 and r['tau_edge']==.45]


def draw():
    rows = reference('validation/boundary.json')
    models = reference('results/refined.json')
    terms = reference('results/onset.json')
    n = np.asarray([r['n'] for r in rows])
    assert all(np.array_equal(n,[r['n'] for r in sub]) for sub in (models,terms))
    blue, red, gray, green = '#124A83','#C34C19','#394A58','#007968'
    plt.rcParams.update({'font.size':10.5, 'axes.spines.top': False, 'axes.spines.right':False,
                         'axes.labelcolor':gray, 'axes.edgecolor':'#8C9CA7', 'text.color':'#1D3449',
                         'xtick.color':gray,'ytick.color':gray, 'mathtext.fontset':'stix',
                         'axes.titleweight':'bold','axes.titlesize':12, 'axes.titlepad':13})
    fig, axs = plt.subplots(1,3,figsize=(12.7,4.35))
    fig.subplots_adjust(left=.062,right=.986,top=.812,bottom=.19,wspace=.30)
    for ax in axs:
        ax.set_xscale('log')
        ax.set_xlim(380,4.9e9)
        ax.set_xticks(10.**np.arange(3,10,2))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.grid(axis='y',which='major',lw=.55,color='#D2DBE2')
        ax.set_axisbelow(True)
        ax.set_xlabel(r'Polar order $n$')
    ax=axs[0]
    ax.set_title('a   Two arrival thresholds',loc='left')
    ax.set_yscale('log')
    for key,pred,c,marker,label in (('p8','p8_over_leading',red,'s',r'$D_t\leq 8$'),
                                    ('onset','onset_over_leading',blue,'o',r'$D_t\leq I_e$')):
        values = np.array([r[key] for r in rows])
        lead = values/np.array([r[pred] for r in rows])
        ax.plot(n,lead,ls='--',c=c,lw=1.4)
        ax.plot(n,values,ls='none',c=c,marker=marker,ms=5.8,label=label)
    ax.plot([],[],ls='--',c=gray,label=r'Leading terms $\propto n^{-1/6}$')
    ax.set_ylim(.008,.56)
    ax.set_ylabel('Cumulative probability')
    ax.set_yticks([.01,.02,.05,.1,.2,.5],['0.01','0.02','0.05','0.1','0.2','0.5'])
    ax.legend(frameon=True,framealpha=1,edgecolor="none",loc='lower left',fontsize=9.8,handlelength=1.45,borderpad=.1)
    ax=axs[1]
    ax.set_title('b   Observer launch correction',loc='left')
    ax.plot(n, [r['launch_ratio'] for r in terms], c=green,marker='o',ms=5.2,lw=1.7)
    ax.axhline(1,c=gray,ls='--',lw=1.2)
    ax.set_ylim(.58,1.045)
    ax.set_yticks(np.arange(.6,1.01,.1))
    ax.set_ylabel(r'$(P_e-P_{\rm quadratic})/\Delta P_{\rm launch}$', fontsize=13)
    ax.text(.96,.06,'Predicted limit  1',ha='right',transform=ax.transAxes,fontsize=10)
    ax=axs[2]
    ax.set_title('c   Sampled CDF errors',loc='left')
    ax.set_yscale('log')
    for key,l,c,marker in (('gamma','Gamma limit',gray,'^'),('tilted','Weighted bin',blue,'o'),
                          ('radial','Radial correction',red,'s'),('refined','Full correction',green,'D')):
        ax.plot(n,[r['max_abs'][key] for r in models],c=c,marker=marker,ms=4.6,lw=1.45,label=l)
    ax.set_ylim(1e-13,1)
    ax.set_ylabel('Maximum absolute difference')
    ax.yaxis.set_major_locator(LogLocator(base=10,numticks=6))
    ax.legend(frameon=True,framealpha=1,edgecolor="none",loc='lower left',borderpad=.1,fontsize=9.0,handlelength=1.5)
    fig.text(.062,.949,r'Finite polar orders at the moving edge     /     $s=2$  and  $\tau_{\rm edge}=0.45$',
             fontsize=12,color=gray)
    path = ROOT/'figures/finite_order.png'
    path.parent.mkdir(exist_ok=True)
    fig.savefig(path, dpi=170)
    plt.close(fig)


if __name__=='__main__':
    draw()
