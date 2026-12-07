"""Independent common-shift interval check. Run from any directory, Python 3."""
from decimal import Decimal as D
from pathlib import Path
from functools import lru_cache
import sys
import csv
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here / 'upstream'))
from interval_normal import Interval, PI, _normal_cdf, _density, LOG_OF_TWO
P = Interval.point

@lru_cache(maxsize=None)
def one(p):
    left, right = D(0), D(4)
    for i in range(75):
        m = (left + right) / 2
        z = P(m)
        test = z * _normal_cdf(z) - (p-1)*_density(z)
        if test.upper < 0:
            left = m
        elif test.lower > 0:
            right = m
        else:
            raise ArithmeticError(test)
    z = Interval(left, right)
    F = (2*_normal_cdf(z)).ln()-z.square()/(2*(p-1))
    return z,F

def entropy(t):
    return -t*t.ln()-(1-t)*(1-t).ln()

def row(t,c,panels=12):
    # Conditioning on the correlation parameter. Integrate in s = c*v.
    mass0 = _normal_cdf(t).square()
    integral = P(0)
    for i in range(panels):
        v = Interval(D(i),D(i+1))/panels
        s = c*v
        integral += (-t.square()/(1+s)).exp()/((1-s.square()).sqrt()*2*PI)
    mass = mass0 + c*integral/panels
    g = 2*_density(t)*_normal_cdf(t*((1-c)/(1+c)).sqrt())/mass
    return (mass/mass0).ln(),g

def upper(p,left,right):
    z,_ = one(p)
    q = Interval(left,right)
    u = q.positive_integer_power(p-1)
    r = q.positive_integer_power(p-2)
    fp,gp = row(z,u)
    fm,gm = row(z,-u)
    av = (gp+gm+q*(gp-gm))/2
    diff = (gp-gm+q*(gp+gm))/2
    baseline = 2*z/(p-1)
    return (-q.square()/2+(fp+fm+q*(fp-fm))/2
            +(p-1)*((av-baseline).square()+r*diff.square())/4).upper

def verify(p, sign):
    cuts=list(map(D,['.01','.02','.04','.08','.16','.24','.36','.48','.60','.72','.84']))
    if sign<0:
        cuts=[-x for x in cuts[::-1]]
    pending=list(zip(cuts,cuts[1:]))
    rows=[]
    while pending:
        l,r=pending.pop()
        try:
            y=upper(p,l,r)
        except ArithmeticError:
            y=D('Infinity')
        if y<0:
            rows.append((p,sign,l,r,y))
        else:
            if r-l<D('1e-8'):
                raise ArithmeticError((p,l,r,y))
            m=(l+r)/2
            pending += [(l,m),(m,r)]
    return sorted(rows)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--outdir',type=Path,required=True)
    args=parser.parse_args()
    args.outdir.mkdir(parents=True,exist_ok=True)
    scalar=[]
    rows=[]
    for p in range(3,20):
        t,w=one(p)
        scalar.append((p,t.lower,t.upper,w.lower,w.upper))
        for sign in [-1,1]:
            rows += verify(p,sign)
    def write(name,header,data):
        with (args.outdir/name).open('w') as out:
            writer=csv.writer(out)
            writer.writerow(header); writer.writerows(data)
    write('common-boxes.csv',['p','sign','left','right','upper'],rows)
    write('single-state.csv',['p','z_lower','z_upper','w_lower','w_upper'],scalar)
    h8=entropy(P('.08'))
    h25=entropy(P('.25'))
    z=P('1.8')
    w20=(2*_normal_cdf(z)).ln()-z.square()/38
    assert one(3)[1].lower>h8.upper
    assert w20.lower>h25.upper
    print('H(.08) <=',h8.upper,' w3 >=',one(3)[1].lower)
    print('H(.25) <=',h25.upper,' w20 >=',w20.lower)
    print('Total boxes',len(rows),'largest upper',max(line[-1] for line in rows))
