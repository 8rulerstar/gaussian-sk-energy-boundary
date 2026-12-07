"""[Interval certificate] Direct 16-message cube, with exact rational local inverse."""
import sys,csv
sys.dont_write_bytecode=True
from pathlib import Path
from itertools import product
from fractions import Fraction as F
from collections import Counter
from time import perf_counter
DIR=Path(__file__).absolute().parent
UNIT=1<<36
CAP=25*UNIT//64
RAD=UNIT//2048
def signs_ok(i,s,h):
    for mask in (1,2):
        defect=sum(bool((j^i^h)&mask) for j in s)
        if defect>1:return False
    return True

def terms(h):
    eq=[];nrows=0
    for i,j in product(range(4),repeat=2):
        cols=Counter()
        for k,l in product(range(4),repeat=2):
            if signs_ok(j,[i,k,l],h):
                cols[tuple(sorted((4*j+k,4*j+l)))]+=1
        eq.append(tuple((a,b,n) for (a,b),n in cols.items()))
    for i in range(4):
        nrows+=len({tuple(sorted(s)) for s in product(range(4),repeat=3) if signs_ok(i,s,h)})
    assert nrows==20
    return eq

def inverse(mat):
    n=len(mat);a=[[F(v) for v in r]+[F(j==i) for j in range(n)] for i,r in enumerate(mat)]
    for j in range(n):
        i=next(k for k in range(j,n) if a[k][j]);a[i],a[j]=a[j],a[i]
        a[j]=[x/a[j][j] for x in a[j]]
        for i in range(n):
            if i==j:continue
            v=a[i][j]
            if v:a[i]=[u-v*w for u,w in zip(a[i],a[j])]
    return [r[n:] for r in a]

def center(h,eq):
    xc=[UNIT//(4*2**((i^j^h).bit_count())) for i,j in product(range(4),repeat=2)]
    assert all(xc[k]*UNIT==sum(n*xc[a]*xc[b] for a,b,n in ts) for k,ts in enumerate(eq))
    jac=[[int(i==j)*F(1) for j in range(16)] for i in range(16)]
    # Derivative bound for row sum of J(X)-J(xc) on the radius-RAD cube.
    rad=[0]*16
    for i,ts in enumerate(eq):
        for a,b,n in ts:
            jac[i][a]-=F(n*xc[b],UNIT);jac[i][b]-=F(n*xc[a],UNIT)
            rad[i]+=2*n*F(RAD,UNIT)
    inv=inverse(jac)
    norm=max(sum(abs(x)*v for x,v in zip(row,rad)) for row in inv)
    assert norm<1
    return xc,norm

def energy(lo):
    return sum(lo[i*4+j]*lo[j*4+i] for i,j in product(range(4),repeat=2))

def narrow(L,H,qidx,core,eq,xc):
    for _ in range(38):
        if energy(L)>UNIT*CAP:return None,'energy'
        # By a global spin flip, label the maximum agreeing field by zero.
        vmax=H[qidx[0]]
        for d in qidx:H[d]=min(H[d],vmax)
        L[qidx[0]]=max(L[d] for d in qidx)
        # Lower/upper polynomial sums are directed, all terms nonnegative.
        changed=False
        for i,ts in enumerate(eq):
            v=max(L[i],sum(n*L[a]*L[b] for a,b,n in ts)//UNIT)
            w=min(H[i],(sum(n*H[a]*H[b] for a,b,n in ts)+UNIT-1)//UNIT)
            if v>w:return None,'infeasible'
            if v!=L[i] or w!=H[i]:
                changed=True;L[i]=v;H[i]=w
        if all(x-RAD<=l<=u<=x+RAD for x,l,u in zip(xc,L,H)):
            if all(l<=x<=u for x,l,u in zip(xc,L,H)):
                assert energy(xc)>=UNIT*CAP, 'central solution in retained box violates claimed lower bound'
                return None,'central_with_solution'
            return None,'central'
        if not changed:break
    return (L,H),'open'

def run(h):
    eq=terms(h);xc,norm=center(h,eq)
    # Ranges from the budget and elementary monotone estimates in the note.
    qidx=[4*i+(i^h) for i in range(4)]
    upper=[(1 if (i^j^h) in (0,3) else 18)*UNIT for i,j in product(range(4),repeat=2)]
    lower=[0]*16;lower[qidx[0]]=UNIT//4
    queue=[(lower,upper)];stats=Counter()
    while queue:
        L,H=queue.pop()
        candidate,status=narrow(L,H,qidx,None,eq,xc)
        stats[status]+=1
        if candidate is None:continue
        # Branch on a full-message coordinate if row tightening becomes indecisive.
        main=max(qidx,key=lambda d:H[d]-L[d])
        if H[main]-L[main]<RAD//8:
            main=max(range(16),key=lambda d:H[d]-L[d])
        mid=(L[main]+H[main])//2
        if not L[main]<mid<H[main]:raise ArithmeticError((h,L,H))
        left=H.copy();left[main]=mid
        right=L.copy();right[main]=mid
        queue.extend(((L.copy(),left),(right,H.copy())))
    assert stats['central_with_solution']>0, 'coverage lost the exact central solution'
    print('[Interval certificate]',h,stats,'local full-message contraction',norm,flush=True)
    return h,*[stats[k] for k in ('open','central','central_with_solution','energy','infeasible')],str(norm)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    with (DIR/'recheck.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow(['h','subdivided','central','central_with_solution','energy_eliminated','empty','local_contraction_upper'])
        for h in (0,3):wr.writerow(run(h));f.flush()
    print('[Interval certificate] complete lower-bound check passed at budget', F(CAP,UNIT),flush=True)
