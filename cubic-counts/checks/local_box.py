"""[Interval certificate] Rational mean-value bound around the product stationary point."""
from contracts import CORE_RADIUS
from dataclasses import dataclass
from fractions import Fraction as F
from typing import NamedTuple

@dataclass(frozen=True)
class Q:
    lo:F
    hi:F
    def __add__(a,b):
        if isinstance(b,Jet):return NotImplemented
        b=asq(b)
        return Q(a.lo+b.lo,a.hi+b.hi)
    __radd__=__add__
    def __neg__(a):return Q(-a.hi,-a.lo)
    def __sub__(a,b):return a+-asq(b)
    def __rsub__(a,b):return asq(b)+-a
    def __mul__(a,b):
        if isinstance(b,Jet):return NotImplemented
        b=asq(b); v=[x*y for x in (a.lo,a.hi) for y in (b.lo,b.hi)]
        return Q(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=asq(b)
        assert b.hi*b.lo>0
        return a*Q(1/b.hi,1/b.lo)
    def mag(a):return max(abs(a.lo),abs(a.hi))
def asq(x):return x if isinstance(x,Q) else Q(F(x),F(x))

class Jet(NamedTuple):
    v:Q
    g:tuple
    def __add__(a,b):
        b=jet(b)
        return Jet(a.v+b.v,tuple(x+y for x,y in zip(a.g,b.g)))
    __radd__=__add__
    def __neg__(a):return Jet(-a.v,tuple(-x for x in a.g))
    def __sub__(a,b):return a+-jet(b)
    def __rsub__(a,b):return jet(b)+-a
    def __mul__(a,b):
        b=jet(b)
        return Jet(a.v*b.v,tuple(a.v*y+x*b.v for x,y in zip(a.g,b.g)))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=jet(b)
        v=a.v/b.v
        return Jet(v,tuple((x-v*y)/b.v for x,y in zip(a.g,b.g)))
def jet(x):return x if isinstance(x,Jet) else Jet(asq(x),(asq(0),)*4)

def residual(h,rad):
    a=[Jet(Q(F(1,4)-rad,F(1,4)+rad),tuple(asq(i==j) for j in range(4))) for i in range(4)]
    den=1-16*a[0]*a[1]*a[2]*a[3]
    a2=[x*x for x in a]
    def off(bit):
        ell=[a2[i^h^bit]+2*a[i^h^bit]*a2[i^3] for i in range(4)]
        return [(ell[i]+4*a[i^h^bit]*a[i^3]*ell[i^3])/den for i in range(4)]
    bs,cs=off(1),off(2)
    ds=[a2[i^h^3] for i in range(4)]
    return [a[i^h]-a2[i]-2*a[i]*(bs[i]+cs[i]+ds[i])-2*bs[i]*cs[i] for i in range(4)]

def inverse(A):
    n=len(A)
    M=[row+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        p=next(i for i in range(j,n) if M[i][j])
        M[p],M[j]=M[j],M[p]
        M[j]=[x/M[j][j] for x in M[j]]
        for i in range(n):
            if i!=j:
                coef=M[i][j]
                M[i]=[x-coef*y for x,y in zip(M[i],M[j])]
    return [r[n:] for r in M]

INNER_RADIUS = CORE_RADIUS
LIMIT = F(1)

def check():
    for h in (0,3):
        center=residual(h,F(0))
        assert all(f.v==asq(0) for f in center)
        J=[list(f.g) for f in residual(h,INNER_RADIUS)]
        P=inverse([[v.lo for v in f.g] for f in center])
        row_bounds=[sum((asq(i==j)-sum(P[i][k]*J[k][j] for k in range(4))).mag() for j in range(4)) for i in range(4)]
        ratio=max(row_bounds)
        assert ratio<LIMIT, f'central Jacobian enclosure exceeds requested bound: sign={h}, bound={float(ratio):.9g}, requested={float(LIMIT):.9g}'
        assert INNER_RADIUS == CORE_RADIUS, 'central proof radius misses handoff'
        print('[Interval certificate] h=',h,'row-sum upper <',F((ratio*1000000).__ceil__(),1000000),'and below requested threshold',LIMIT)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable Python assertions.')
    check()
