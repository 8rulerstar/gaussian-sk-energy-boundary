"""Summarize signed maxima and check two independent real CDF evaluations."""
from math import asin, pi, sqrt
import csv
from pathlib import Path
import pair_rate as pr

def alternative_joint(z,rho):
    # Integrate the boundary density in the common level from the exact origin.
    value=.25+asin(rho)/(2*pi)
    k=sqrt((1-rho)/(1+rho))
    z=min(z,12.0)
    breaks=sorted({0.,min(z,8/k),z,*range(1,int(z)+1)})
    for left,right in zip(breaks,breaks[1:]):
        h=(right-left)/2
        mid=(right+left)/2
        value+=h*sum(w*2*pr.density(mid+h*x)*pr.normal(k*(mid+h*x)) for x,w in pr.RULE)
    return value

def main():
    here=Path(__file__).resolve().parent
    with (here/'pair-grid.csv').open() as f:
        grid={}
        starts={}
        for row in csv.DictReader(f):
            grid.setdefault(int(row['p']),{})[float(row['q'])]=float(row['pair_excess'])
            starts[int(row['p']),float(row['q'])]=(float(row['shift_plus']),float(row['shift_minus']))
    old=pr.joint
    with (here/'signed-sweep-summary.csv').open('w') as out:
        writer=csv.writer(out)
        writer.writerow(('p','annealed','full_grid_max','q_at_full_grid_max','negative_restricted_max','q_at_negative_restricted_max','positive_restricted_max','q_at_positive_restricted_max','q_minus_.5','q_plus_.5','q_minus_.9995','q_plus_.9995','max_independent_eval_discrepancy'))
        worst=0
        for p,vals in grid.items():
            qn=max((q for q in vals if -.99<=q<=-.01),key=vals.get)
            qp=max((q for q in vals if .01<=q<=.99),key=vals.get)
            qall=max(vals,key=vals.get)
            qs=[-.9995,-.995,-.99,-.95,-.8,-.5,-.01,.01,.5,.8,.95,.99,.995,.9995]
            errors=[]
            pr.joint=alternative_joint
            for q in qs:
                pr.joint=old
                a,b=starts[p,q]
                pr.joint=alternative_joint
                errors.append(abs(vals[q]-pr.pair(p,q,(a,b))[0]))
            pr.joint=old
            md=max(errors)
            worst=max(worst,md)
            writer.writerow((p,pr.one(p)[1],vals[qall],qall,vals[qn],qn,vals[qp],qp,vals[-.5],vals[.5],vals[-.9995],vals[.9995],md))
        print('Methods: Gaussian-correlation angular integral versus level-derivative integral; 238 signed checks.')
        print('Max absolute excess discrepancy:',worst)
if __name__=='__main__':
    main()
