"""Central overlaps on the b=0 axis, conditional only on D=2e+V-2<=0.
Usage: python3 axis_central.py. Standard library only.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().with_name("upstream")))

from decimal import Decimal as D
from frontier import P, density, trial_coefficients, box
from interval_normal import _normal_cdf
from dgz_lower_edge import disk_total, cover_1d
from global_band import quartic_bound_at

def central(t, qc, radii, order):
    s = density(t)/_normal_cdf(t)
    e = (t+s)/2
    lam = e-s
    r = s*(t+s)
    a,b = trial_coefficients(t,s,lam,r)
    W = e.square()-s.square()
    args = (a.magnitude(), b.magnitude(), lam.magnitude(), s.upper, W.magnitude())
    for radius in radii:
        disk = disk_total(t, radius, *args)
        if disk is not None:
            break
    else:
        return None
    R,C = quartic_bound_at(t,s,e,lam,r,a,b,int(disk)+1,qc,radius,order)
    # Normalize by q^4. D<=0 implies the exact quadratic coefficient <=0.
    C_upper = min(D(0), C.upper)
    normalized = (P(C_upper)/P(qc).square()+P(R.upper)).upper
    return normalized if normalized < 0 else None

def run(lo, hi, qc, radii, order):
    out = cover_1d(lambda t: central(t, qc, radii, order), lo, hi)
    print(lo, hi, 'q <=',qc, 'Taylor order',order,'accepted intervals',out[0],
          'upper for (U-2Sigma)/q^4',out[1], flush=True)

def decimals(values):
    return tuple(map(D, values.split()))

if __name__ == '__main__':
    if len(sys.argv) < 2 or sys.argv[1]=='low':
        run(D('-.783'),D('.8'), D('.02'), decimals('.16 .12 .09 .075 .06 .05 .045 .04 .035'), 32)
    if len(sys.argv) < 2 or sys.argv[1]=='high':
        run(D('.8'),D('1.089'),D('.15'), decimals('.34 .30 .28 .26 .24'), 36)
