"""Direct checks of both upper endpoints of every constant-t fiber.
The center coefficient is capped above by zero, min(0, c2), and each fiber must give a negative bound.
Requires only this directory and the vendored upstream modules.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from decimal import Decimal as D
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE/'upstream')]
import axis_middle
from frontier import P, box, density, trial_coefficients, frontier_derivatives, ZERO
from interval_normal import _normal_cdf
from dgz_lower_edge import disk_total, cover_1d
from global_band import base, quartic_bound_at
from spectral_curve import spectral_data, spectral_derivatives, twice_complexity

RANGES={'annealed':(D('-.782277802'),D('.771416315')),
        'spectral':(D('.771416314'),D('1.088166368'))}
QC=D('.02')
def zero_baseline(t):
    return ZERO,ZERO,ZERO

def central(t,kind):
    s,r,s2,g=base(t)
    e=g.sqrt() if kind=='annealed' else (1+r)/2
    lam=e-s
    a,b=trial_coefficients(t,s,lam,r)
    W=e.square()-s.square()
    caps=(a.magnitude(),b.magnitude(),lam.magnitude(),s.upper,W.magnitude())
    for radius in map(D,('.22','.16','.12','.09','.075','.06','.05','.045','.04','.035')):
        disk=disk_total(t,radius,*caps)
        if disk is not None:
            break
    else:
        return None
    quartic,c2=quartic_bound_at(t,s,e,lam,r,a,b,int(disk)+1,QC,radius,32)
    upper=(P(min(D(0),c2.upper))/P(QC).square()+P(quartic.upper)).upper
    return upper if upper<0 else None

def middle(job):
    kind,t0,t1,q0,q1=job
    profile,baseline=(frontier_derivatives,zero_baseline) if kind=='annealed' else (spectral_derivatives,twice_complexity)
    return axis_middle.cover((t0,t1,q0,q1),profile,baseline)

def main():
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=7)
    args=p.parse_args()
    jobs=[]
    for kind,(tmin,tmax) in RANGES.items():
        n,w=cover_1d(lambda t:central(t,kind),tmin,tmax)
        print('central',kind,tmin,tmax,QC,n,w,sep=',',flush=True)
        cuts=[tmin+(tmax-tmin)*i/10 for i in range(11)]
        for a,b in zip(cuts,cuts[1:]):
            jobs += [(kind,a,b,u,v) for u,v in zip(axis_middle.Q_CUTS,axis_middle.Q_CUTS[1:])]
    with ProcessPoolExecutor(args.workers) as pool:
        tasks={pool.submit(middle,j):j for j in jobs}
        for task in as_completed(tasks):
            n,w=task.result()
            print('middle',*tasks[task],n,w,sep=',',flush=True)
if __name__=='__main__':
    main()
