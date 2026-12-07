"""[Interval certificate] Ferromagnetic annealed maximum over all spin densities."""
import sys
sys.dont_write_bytecode=True
import csv
from pathlib import Path
from decimal import Decimal as D
from functools import lru_cache
from math import comb
DIR=Path(__file__).absolute().parent
from interval_normal import Interval as I,LOG_OF_TWO
P=I.point
HALF=P('.5')
CASES=((3,1),)
def pol(c,z):
    t=P(c[-1])
    for a in reversed(c[:-1]):t=t*z+a
    return t
@lru_cache(maxsize=20000)
def Kpt(d,h,z):
    z=P(z)
    A=pol([comb(d-1,k) for k in range(h)],z)
    return z*(1+comb(d-1,h)*z.positive_integer_power(h)/A)
@lru_cache(maxsize=10000)
def invpoint(d,h,v):
    lo,hi=D(0),D(128)
    assert Kpt(d,h,lo).upper<=v<=Kpt(d,h,hi).lower
    for _ in range(70):
        mid=(lo+hi)/2
        e=Kpt(d,h,mid)-v
        if e.upper<0:lo=mid
        elif e.lower>0:hi=mid
        else:
            rad=e.magnitude()
            l=P(mid)-rad; r=P(mid)+rad
            return I(max(lo,l.lower),min(hi,r.upper))
    return I(lo,hi)
def partner(d,h,z):
    kval=I(Kpt(d,h,z.lower).lower,Kpt(d,h,z.upper).upper)
    u=1/kval
    return I(invpoint(d,h,u.lower).lower,invpoint(d,h,u.upper).upper)
@lru_cache(maxsize=20000)
def statval(d,h,x):
    z=P(x)
    W=pol([comb(d,k) for k in range(h+1)],z)
    mu=pol([k*comb(d,k) for k in range(h+1)],z)/W
    return W,mu
def stats(d,h,x):
    wl,ml=statval(d,h,x.lower);wh,mh=statval(d,h,x.upper)
    W=I(wl.lower,wh.upper);mu=I(ml.lower,mh.upper)
    return W,mu,d-mu
def gprime(d,h,z):
    W,mu,nu=stats(d,h,z)
    ws=[comb(d,k)*z.positive_integer_power(k) for k in range(h+1)]
    var=sum((i-j)**2*ws[i]*ws[j] for i in range(h+1) for j in range(i))/(W.square())
    return mu+var*((1-d*HALF)/mu-d*HALF/nu)
def measures(d,h,z):
    v=partner(d,h,z)
    W,m,n=stats(d,h,z);Q,k,l=stats(d,h,v)
    x=k/(m+k); y=1-x
    gd=(W/Q).ln()+(1-d*HALF)*(m/k).ln()+d*HALF*(n/l).ln()
    L=W.ln()+d*HALF*(n/d).ln()
    M=Q.ln()+d*HALF*(l/d).ln()
    ent=-x*x.ln()-y*y.ln()
    return (1-d*HALF)*ent+x*L+y*M,gd,x
def entupper(x):
    a=P(x.upper)
    assert x.upper<=D('.5')
    return (-a*a.ln()-(1-a)*(1-a).ln()).upper
def run(d,h):
    z0=invpoint(d,h,D(1))
    W,m,n=stats(d,h,z0)
    base=W.ln()+d*HALF*(n/d).ln()+(1-d*HALF)*LOG_OF_TWO
    center=P(z0.upper)*P('1.07')
    zl=partner(d,h,center).lower
    todo=[(zl,center.upper)]; data=[]
    while todo:
        l,r=todo.pop();y=gprime(d,h,I(l,r)).lower
        if y>0:
            data.append(('central_derivative',l,r,y))
        else:
            assert r-l>D('1e-9'),(d,h,l,r,y)
            mid=(l+r)/2;todo.extend(((l,mid),(mid,r)))
    lower=center.upper
    far=D(100)
    todo=[(lower,far)]
    while todo:
        l,r=todo.pop()
        try: val,g,x=measures(d,h,I(l,r))
        except ArithmeticError: val=g=None
        key=None
        if val is not None:
            if g.lower>0: key='increasing_x';y=g.lower
            elif g.upper<0:key='decreasing_x';y=g.upper
            elif val.upper<base.lower:key='below_balanced';y=(val-base).upper
        if key:
            data.append((key,l,r,y))
        else:
            assert r-l>D('1e-9'),(d,h,l,r,g,val)
            mid=(l+r)/2;todo.extend(((l,mid),(mid,r)))
    _,_,x=measures(d,h,P(far))
    tail=entupper(x)
    assert tail<base.lower
    trial,g,x=measures(d,h,P(z0.upper+D('.001')))
    veto=trial+P('.0001')-base
    assert trial.upper<base.lower and veto.lower>0
    # Check each of the two closed covers in its own parameter.
    for tag,a,b in [('central_derivative',zl,lower),('outer',lower,far)]:
        pieces=sorted((l,r) for k,l,r,y in data if (k=='central_derivative')==(tag=='central_derivative'))
        assert pieces[0][0]==a and pieces[-1][1]==b
        assert all(i[1]==j[0] for i,j in zip(pieces,pieces[1:]))
    print('[Interval certificate]', d,h,len(data),base.lower,base.upper,'tail',tail,
          'FAIL bound reduced by .0001; positive excess lower',veto.lower,flush=True)
    return (d,h,len(data),base.lower,base.upper,tail,x.lower,x.upper,veto.lower),[(d,h,*row) for row in data]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    rows=[];summary=[]
    for d,h in CASES:
        result,intervals=run(d,h)
        summary.append(result);rows.extend(intervals)
    for name,header,data in [
        ('annealed-max.csv',('d','max_opposite','boxes','rate_lo','rate_hi','far_upper','control_x_lo','control_x_hi','perturbed_excess_lo'),summary),
        ('magnetization-boxes.csv',('d','max_opposite','test','lo','hi','signed_bound'),rows)
    ]:
        with (DIR/name).open('w') as f:
            wr=csv.writer(f);wr.writerow(header);wr.writerows(data)
