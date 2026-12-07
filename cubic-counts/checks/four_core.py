"""[Interval certificate] Exhaust the cubic message equations on a dyadic grid."""
from contracts import CORE_RADIUS, EXPECTED_LOCAL_LEAVES
from fractions import Fraction
import sys
sys.dont_write_bytecode = True

S=1<<50
OUTER_RADIUS = CORE_RADIUS
cut=25*S//64
prod_max=625*S//65536
def mul(a,b,up):
    return (a*b+(S-1 if up else 0))//S
def div(a,b,up):
    return (a*S+(b-1 if up else 0))//b

def bounds(a,h,up):
    def m(x,y):return mul(x,y,up)
    p=m(m(a[0],a[1]),m(a[2],a[3]))
    if not up and p>prod_max:return None
    den=S-16*min(prod_max,p)
    a2=[m(x,x) for x in a]
    ds=[a2[i^h^3] for i in range(4)]
    def off(bit):
        ell=[a2[i^h^bit]+2*m(a[i^h^bit],a2[i^3]) for i in range(4)]
        return [div(ell[i]+4*m(m(a[i^h^bit],a[i^3]),ell[i^3]),den,up) for i in range(4)]
    bs,cs=off(1),off(2)
    mapped=[a2[i]+2*m(a[i],bs[i]+cs[i]+ds[i])+2*m(bs[i],cs[i]) for i in range(4)]
    energy=sum(m(xs[i],xs[i^h^bit]) for bit,xs in enumerate((a,bs,cs,ds)) for i in range(4))
    return tuple(mapped[i^h] for i in range(4)),energy

def narrow(lo,hi,h):
    for k in range(12):
        # Permute via global spin flips and replica exchange.
        lo=max(lo),max(lo[1],lo[2]),lo[2],lo[3]
        hi=hi[0],min(hi[0],hi[1]),min(hi[0],hi[1],hi[2]),min(hi[0],hi[3])
        if any(x>y for x,y in zip(lo,hi)):return None
        low=bounds(lo,h,False)
        if low is None or low[1]>cut:return None
        high=bounds(hi,h,True)
        nextlo=tuple(map(max,lo,low[0]))
        nexthi=tuple(map(min,hi,high[0]))
        if nextlo==lo and nexthi==hi:break
        lo,hi=nextlo,nexthi
    if any(x>y for x,y in zip(lo,hi)):return None
    return lo,hi

def search(h):
    start=((S//4,0,0,0),(S,S,S,S))
    stack=[start]
    count=local=0
    radius=OUTER_RADIUS*S
    assert radius.denominator == 1
    while stack:
        lo,hi=stack.pop()
        count+=1
        res=narrow(lo,hi,h)
        if res is None:continue
        lo,hi=res
        if min(lo)>=S//4-radius and max(hi)<=S//4+radius:
            assert all(S//4-CORE_RADIUS*S<=l<=r<=S//4+CORE_RADIUS*S for l,r in zip(lo,hi)), "handoff exceeds certified central box"
            local+=1
            continue
        j=max(range(4),key=lambda i:hi[i]-lo[i])
        mid=(hi[j]+lo[j])//2
        if mid in (lo[j],hi[j]):
            raise ArithmeticError(('box',h,lo,hi))
        rp=list(lo);rp[j]=mid
        lp=list(hi);lp[j]=mid
        stack.extend([(tuple(rp),hi),(lo,tuple(lp))])
        if count%100000==0:print('[Interval certificate] checked',h,count,'open',len(stack),flush=True)
    assert local==EXPECTED_LOCAL_LEAVES[h], f"central leaf count mismatch: sign={h}, counted={local}, expected={EXPECTED_LOCAL_LEAVES[h]}"
    assert OUTER_RADIUS == CORE_RADIUS, "outer and local radius must agree"
    return count,local

if __name__=='__main__':
    for h in (0,3):
        n,l=search(h)
        print('[Interval certificate] h=',h,'boxes',n,'leaves in local box',l,flush=True)
