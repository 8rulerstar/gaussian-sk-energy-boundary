"""Plot analytic boundary curves. Coordinates emitted here are floating point."""
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import brentq
from scipy.special import log_ndtr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
HERE=Path(__file__).resolve().parent

def s(t):
    return np.exp(-t*t/2 - np.log(2*np.pi)/2 - log_ndtr(t))
def g(t):
    return np.log(2)+log_ndtr(t)+s(t)**2/2
def ea(t):
    return np.sqrt(np.maximum(g(t),0))
def ba(t):
    return 2*ea(t)-t-s(t)
def es(t):
    return (1+s(t)*(t+s(t)))/2
def bs(t):
    return 2*es(t)-t-s(t)
ts=brentq(lambda t:ea(t)-s(t),0,.5)
tx=brentq(lambda t:ea(t)-es(t),.5,.9)
bc, bh=ba(tx),ba(ts)
rows=[]
for b in np.unique(np.r_[np.linspace(0,bc,190),np.linspace(bc,bh,95)]):
    if b==bh:
        tl=tu=ts
    else:
        tl=brentq(lambda t:ba(t)-b,-.83,ts)
        tu=brentq(lambda t:ba(t)-b,ts,2)
    e_spec=es(brentq(lambda t:bs(t)-b,.4,1.1)) if b<=bc else float('nan')
    rows.append((b,ea(tl),e_spec,ea(tu)))
with open(HERE/'phase-coordinates.csv','w') as f:
    w=csv.writer(f)
    w.writerow(('b','lower_annealed_edge','spectral_transition_in_band','upper_annealed_edge'))
    w.writerows(rows)
a=np.array(rows)
b,l,c,u=a.T
trans=np.where(np.isfinite(c),c,u)
fig,ax=plt.subplots(figsize=(7.2,4.55),layout='constrained')
ax.set_facecolor('#f4f4f3')
green,red='#acd9ce','#eeac87'
ax.fill_between(b,l,trans,color=green)
ax.fill_between(b,trans,u,color=red)
# Numerical position of the Parisi depth in the plotted normalization.
# The washout statement uses e > P_SK strictly.
parisi_depth = .76317
empty_from = np.maximum(trans, parisi_depth)
hatch_color = '#594636'
ax.fill_between(b, empty_from, u, where=u > empty_from, interpolate=True,
                facecolor='none', edgecolor=hatch_color, hatch='////', linewidth=0)
last = np.flatnonzero(u > parisi_depth)[-1]
b_cut = np.interp(parisi_depth, u[last:last+2][::-1], b[last:last+2][::-1])
ax.plot([0, b_cut], [parisi_depth, parisi_depth], '--', color=hatch_color, lw=1)
ax.plot(b,l,color='#25484b',lw=1.5)
ax.plot(b,u,color='#25484b',lw=1.5)
ax.plot(b,c,color='#923e26',lw=1.8)
ax.plot([bc],[es(tx)],'o',color='#923e26',ms=4)
ax.annotate(r'$b_\times$',(bc,es(tx)),xytext=(-7,18),textcoords='offset points',fontsize=11,color='#6e2f1c',
            arrowprops=dict(arrowstyle='-',lw=.65,color='#6e2f1c'),ha='center')
ax.annotate(r'$h_\ast$',(bh,ea(ts)),xytext=(8,-20),textcoords='offset points',fontsize=10,
            arrowprops=dict(arrowstyle='-',lw=.65,color='#25484b'),ha='center')
ax.set_xlim(0,.365)
ax.set_ylim(.263,.815)
ax.set_xticks(np.arange(0,.351,.05))
ax.set_ylabel('Energy per spin  $e$')
ax.set_xlabel('Stability margin  $b$')
ax.spines[['top','right']].set_visible(False)
ax.legend(handles=[Patch(facecolor=green,label='Quenched = annealed'),
                   Patch(facecolor=red,label='Quenched upper rate < annealed'),
                   Patch(facecolor=red,edgecolor=hatch_color,hatch='////',
                         label=r'No states w.h.p. ($e>P_{\rm SK}\simeq .76317$)'),
                   Line2D([0],[0],color='#923e26',label=r'$2e+V_b(e)=2$'),
                   Line2D([0],[0],color='#25484b',label=r'$\Sigma_b(e)=0$')],
          loc='lower right',frameon=True,framealpha=.97,fontsize=9)
fig.savefig(HERE/'phase-diagram.pdf')
fig.savefig(HERE/'phase-diagram.png',dpi=200)
