"""Directed endpoint enclosures for the b=0 subcritical interval."""
from decimal import Decimal as D
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'upstream'))
from frontier import P, box, certify_parameter_range
from global_band import base

def vals(t):
    s,r,_,g=base(t)
    e=(t+s)/2
    return e, g-e.square(), 2*e-1-r, e-s, s

def main():
    l0,l1=D('-.782277802'),D('-.782277801')
    c0,c1=D('1.088166367'),D('1.088166368')
    assert vals(P(l0))[1].upper<0 < vals(P(l1))[1].lower
    assert vals(P(l1))[3].upper<0
    assert vals(P(c0))[2].upper<0 < vals(P(c1))[2].lower
    assert vals(P(c0))[4].upper<1
    # (sqrt(G))' > 0 and ((1+r)/2)' = -s''/2 < 0 throughout.
    # The sign of G' = s(1-r) also follows from the truncated variance.
    intervals=512
    cuts=[l0+(c1-l0)*i/intervals for i in range(intervals+1)]
    mins=[]
    for a,b in zip(cuts,cuts[1:]):
        s,r,s2,g=base(box(a,b))
        assert g.lower>0 and r.upper<1 and s2.lower>0
        mins.append(s2.lower)
    print('Upper fiber curves: 512 intervals, minimum s-second lower bound',min(mins))
    certify_parameter_range()
    for name,(a,b) in zip(['Lower annealed root','Zero curvature root'],[(l0,l1),(c0,c1)]):
        e=vals(box(a,b))[0]
        print(f'{name}: t in [{a},{b}], e in [{e.lower},{e.upper}]')
if __name__=='__main__':
    main()
