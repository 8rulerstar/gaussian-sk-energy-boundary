"""Signed dense-grid search for the annealed ordered-pair excess. Numerical only."""
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from functools import partial
import sys
from pair_rate import pair, one

def sweep(p, denominator):
    raw=[]
    for sign in (-1,1):
        last=None
        for k in range(1,denominator):
            q=sign*k/denominator
            excess,za,zb,trial,it,residual=pair(p,q,last)
            last=(za,zb)
            raw.append((p,q,excess,excess/(q*q),za,zb,trial,residual))
    raw.sort(key=lambda x:x[1])
    return p,raw

def main():
    den=int(sys.argv[1]) if len(sys.argv)>1 else 2000
    here=Path(__file__).resolve().parent
    with ProcessPoolExecutor(max_workers=4) as ex, (here/'pair-grid.csv').open('w') as rf, (here/'pair-summary.csv').open('w') as sf:
        writer=csv.writer(rf)
        tab=csv.writer(sf)
        writer.writerow('p,q,pair_excess,excess_over_q_squared,shift_plus,shift_minus,constant_trial_excess,max_abs_saddle_residual'.split(','))
        tab.writerow('p,annealed_exponent,sup_open_punctured_from_zero_limit_if_strict,grid_max,grid_argmax,max_abs_q_0.1_to_0.95,argmax_abs_q_0.1_to_0.95,max_grid_ratio,ratio_argmax,max_grid_constant_trial_excess,max_residual'.split(','))
        for p,rows in ex.map(partial(sweep,denominator=den), range(3,20)):
            writer.writerows(rows)
            best=max(rows,key=lambda r:r[2])
            interior=max((r for r in rows if .1<=abs(r[1])<=.95),key=lambda r:r[2])
            ratio=max(rows,key=lambda r:r[3])
            tab.writerow((p,one(p)[1],0,best[2],best[1],interior[2],interior[1],ratio[3],ratio[1],max(r[6] for r in rows),max(r[7] for r in rows)))
            sf.flush()
            print(p,interior[2],ratio[3],flush=True)
if __name__=='__main__':
    main()
