"""Directed interval bounds for total pair excess, interior signed overlaps."""
import argparse
from decimal import Decimal as D
from functools import lru_cache
import math
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(Path(__file__).resolve().parent/"upstream"))
from interval_normal import Interval, PI, LOG_OF_TWO, _joint_cdf, _density, _normal_cdf
P=Interval.point

def cdf(x):
    return math.erfc(-x/math.sqrt(2))/2

def density(x):
    return math.exp(-x*x/2)/math.sqrt(2*math.pi)

def approx_block(t,c):
    # Composite Simpson values are used as guesses only.
    mass=cdf(t)**2
    panels=12
    for i in range(panels+1):
        h=c*i/panels
        weight=1 if i in (0,panels) else 2 if i%2==0 else 4
        mass+=weight*c/(3*panels)*math.exp(-t*t/(1+h))/(2*math.pi*math.sqrt(1-h*h))
    k=math.sqrt((1-c)/(1+c))
    g=2*density(t)*cdf(t*k)/mass
    gg=g*(-t+k*density(t*k)/cdf(t*k)-g)
    return g,gg

@lru_cache(maxsize=None)
def saddle(p):
    l,u=0.,4.
    for _ in range(60):
        t=(l+u)/2
        if t*cdf(t)<(p-1)*density(t):
            l=t
        else:
            u=t
    return (l+u)/2

def trials(p,q):
    r=p-1; a=q**(p-2); c=q**(p-1); f=(1+q)/2
    x=saddle(p); y=x
    k11=(r/2)*(1+a)*f
    k12=(r/2)*(1-a)*(1-f)
    k21=(r/2)*(1-a)*f
    k22=(r/2)*(1+a)*(1-f)
    for _ in range(10):
        j,h=approx_block(x,c); l,m=approx_block(y,-c)
        v1=x-(k11*j+k12*l); v2=y-(k21*j+k22*l)
        u11=1-k11*h;u22=1-k22*m;u12=-k12*m;u21=-k21*h
        det=u11*u22-u12*u21
        if abs(det)<1e-10:break
        dx=(u22*v1-u12*v2)/det
        dy=(u11*v2-u21*v1)/det
        sc=max(1.,abs(dx),abs(dy))
        x-=dx/sc;y-=dy/sc
        if max(abs(dx),abs(dy))<1e-10:break
    return D(f"{x:.15f}"),D(f"{y:.15f}")

def entropy(z):
    return -z*z.ln()-(1-z)*(1-z).ln()

@lru_cache(maxsize=128)
def base(p,trial):
    t=P(trial)
    return LOG_OF_TWO+_normal_cdf(t).ln()-t.square()/(2*(p-1))

def block(t,c):
    # Bound at rho midpoint with Plackett derivative over the whole interval.
    mid=(c.lower+c.upper)/2
    mass0=_joint_cdf((1+P(mid))/2,t,P(0))
    tt=P(t)
    der=(-tt.square()/(1+c)).exp()/(2*PI*(1-c.square()).sqrt())
    mass=mass0+(c-P(mid))*der
    g=2*_density(tt)*_normal_cdf(tt*((1-c)/(1+c)).sqrt())/mass
    return mass.ln()-tt*g,g

def averaged(x,y,q):
    return ((x+y)+q*(x-y))/2

def enclosure_at_trials(p,qa,qb,t0,t1,one_trial):
    q=Interval(qa,qb)
    a=q.positive_integer_power(p-2)
    c=q.positive_integer_power(p-1)
    x,j=block(t0,c);y,k=block(t1,-c)
    av=averaged(j,k,q);diff=averaged(j,-k,q)
    delta=P((1-min(abs(qa),abs(qb)))/2)
    return (LOG_OF_TWO+entropy(delta)+averaged(x,y,q)
            +(p-1)*(av.square()+a*diff.square())/4-2*base(p,one_trial)).upper

def enclosure(p,qa,qb):
    t0,t1=trials(p,float((qa+qb)/2))
    return enclosure_at_trials(p,qa,qb,t0,t1,D(str(saddle(p))))


def cover(task):
    p,sign=task
    edges=[D(".01"),D(".02"),D(".04"),D(".08"),D(".12"),D(".18"),D(".25"),
           D(".35"),D(".45"),D(".55"),D(".65"),D(".75"),D(".84")]
    if sign<0: edges=[-x for x in edges[::-1]]
    pending=list(zip(edges,edges[1:]))
    accepted=[]
    while pending:
        a,b=pending.pop()
        try:
            upper=enclosure(p,a,b)
        except ArithmeticError:
            upper=D('Infinity')
        if upper<0:
            accepted.append((a,b,upper))
        else:
            if b-a<D("1e-8"):
                raise RuntimeError((p,a,b,upper))
            c=(a+b)/2
            pending.extend([(a,c),(c,b)])
    accepted.sort()
    assert accepted[0][0]==edges[0] and accepted[-1][1]==edges[-1]
    assert all(x[1]==y[0] for x,y in zip(accepted,accepted[1:]))
    return (p,sign,accepted)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--workers",type=int,default=4)
    parser.add_argument("--out",type=Path,default=Path("middle-boxes.csv"))
    parser.add_argument("--min-p",type=int,default=3)
    parser.add_argument("--max-p",type=int,default=19)
    args=parser.parse_args()
    if not __debug__:raise SystemExit("Assertions must be enabled.")
    jobs=[(p,sign) for p in range(args.min_p,args.max_p+1) for sign in (-1,1)]
    with args.out.open('w') as f, ProcessPoolExecutor(args.workers) as pool:
        print("p,sign,q_left,q_right,upper",file=f)
        for p,sign,boxes in pool.map(cover,jobs):
            print(p,sign,len(boxes),max(v for _,_,v in boxes),sep=",",flush=True)
            for a,b,v in boxes:
                print(p,sign,a,b,v,sep=",",file=f)
