"""Directed-interval cover of the b=0 axis, with q bounded away from 0 and 1."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from decimal import Decimal as D
from functools import lru_cache
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent / "upstream"))
import frontier
import dgz_lower_edge as edge
from frontier import ZERO, box, middle_bound
from global_band import base

T_MIN, T_MAX = D("-.782277802"), D("1.088166368")
Q_CUTS = tuple(map(D, (".02", ".035", ".055", ".08", ".12", ".18", ".30", ".50", ".70", ".85", ".94", ".975", ".99", ".998", ".9998")))

@lru_cache(maxsize=8192)
def axis(t):
    s, r, s2, g = base(t)
    e, e1, e2 = (t+s)/2, (1-r)/2, s2/2
    w2 = 2*(e1.square()+e*e2-r.square()-s*s2)
    derivatives = (ZERO,ZERO,ZERO,e-s,e1+r,e2-s2,e.square()-s.square(),2*(e*e1+s*r),w2)
    g2 = -r*(1-r)+s*s2
    baseline = (2*(g-e.square()),2*(s*(1-r)-2*e*e1),2*(g2-2*(e1.square()+e*e2)))
    return derivatives, baseline

def deriv(t):
    return axis(t)[0]

def baseline(t):
    return axis(t)[1]

def cover(job, derivatives=deriv, subtract=baseline):
    t0,t1,q0,q1 = job
    frontier.point_trial = edge._point_trial
    modes = ("sum-tail","sum-cdf","exact","drop") if q0>=D(".975") else ("exact",)
    pending = [(t0,t1,q0,q1,0)]
    count, worst = 0, D("-Infinity")
    while pending:
        a,b,u,v,depth = pending.pop()
        bound = D("Infinity")
        for mode in modes:
            try:
                bound = min(bound,middle_bound(box(a,b),box(u,v),mode,derivatives,subtract))
            except ArithmeticError:
                continue
            if bound < 0:
                break
        if bound < 0:
            count += 1
            worst = max(worst,bound)
            continue
        if depth >= 52:
            raise ValueError((a,b,u,v,bound))
        if b-a > 2*(v-u):
            m=(a+b)/2
            pending += [(a,m,u,v,depth+1),(m,b,u,v,depth+1)]
        else:
            m=(u+v)/2
            pending += [(a,b,u,m,depth+1),(a,b,m,v,depth+1)]
    return count,worst

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--pieces",type=int,default=10)
    parser.add_argument("--omit-top", action="store_true",
                        help="Cover q<.12 only for t<=.8, if separate central verification covers the rest")
    args=parser.parse_args()
    jobs=[]
    for q0,q1 in zip(Q_CUTS,Q_CUTS[1:]):
        tmax = D(".8") if args.omit_top and q0<D(".12") else T_MAX
        ts=[T_MIN+(tmax-T_MIN)*i/args.pieces for i in range(args.pieces+1)]
        jobs.extend((a,b,q0,q1) for a,b in zip(ts,ts[1:]))
    # Large overlap first, then balanced scheduling over t.
    jobs.sort(key=lambda z:(z[0],-z[2]))
    with ProcessPoolExecutor(args.workers) as pool:
        tasks={pool.submit(cover,j):j for j in jobs}
        for task in as_completed(tasks):
            n,w=task.result()
            print(*tasks[task],n,w,sep=",",flush=True)
if __name__ == "__main__":
    main()
