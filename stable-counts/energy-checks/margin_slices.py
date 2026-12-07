"""Validated decimal energy brackets at representative positive margins."""
from decimal import Decimal as D, ROUND_FLOOR, ROUND_CEILING
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'upstream'))
from frontier import P,box
from global_band import base

def values(t,b):
    s,r,s2,g=base(t)
    e=(b+t+s)/2
    return e,g-e.square(),2*e-1-r,e-s

def root(b,k,a,z):
    a,z=D(a),D(z)
    def sign(t):
        f=values(P(t),b)[k]
        if f.lower>0: return 1
        if f.upper<0: return -1
        raise ArithmeticError(f)
    neg,pos=sign(a),sign(z)
    assert neg*pos<0
    for _ in range(44):
        c=(a+z)/2
        if sign(c)==neg: a=c
        else: z=c
    # e'(t)=V/2>0, so endpoint values enclose the full root window.
    e1,e2=values(P(a),b)[0].lower,values(P(z),b)[0].upper
    return [e1.quantize(D('.000000001'),rounding=ROUND_FLOOR),e2.quantize(D('.000000001'),rounding=ROUND_CEILING)]

if __name__=='__main__':
    print('b,lower_edge_lo,lower_edge_hi,spectral_lo,spectral_hi,upper_edge_lo,upper_edge_hi')
    for margin in ('0','.02','.10','.20','.28','.30','.35'):
        b=P(margin)
        # sigma evaluated at its unique maximum (lambda=0) is positive.
        a,z=D('0'),D('1')
        for _ in range(30):
            c=(a+z)/2
            if values(P(c),b)[3].upper<0: a=c
            else: z=c
        pivot=(a+z)/2
        lo=root(b,1,'-1',pivot)
        hi=root(b,1,pivot,'2')
        spectral=root(b,2,'0','1.1') if b.lower<D('.28609368627') else ['','']
        print(margin,*lo,*spectral,*hi,sep=',')
