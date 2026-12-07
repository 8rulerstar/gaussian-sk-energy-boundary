"""Full-cube pure p-spin ordered-pair rate at zero margin. Floating point."""
from math import asin, cos, erfc, exp, log, log1p, pi, sin, sqrt

def normal(t):
    return erfc(-t/sqrt(2.0)) * 0.5

def density(t):
    return exp(-t*t/2.0)/sqrt(2.0*pi)

def gauss_legendre(n):
    nodes=[]
    for j in range(1,n//2+1):
        x=cos(pi*(j-.25)/(n+.5))
        for i in range(10):
            a,b=1.,x
            for k in range(2,n+1):
                a,b=b,((2*k-1)*x*b-(k-1)*a)/k
            derivative=n*(a-x*b)/(1-x*x)
            dx=b/derivative
            x-=dx
            if abs(dx)<2e-16:
                break
        w=2/((1-x*x)*derivative**2)
        nodes.extend(((-x,w),(x,w)))
    return nodes

RULE=gauss_legendre(32)

def joint(z,rho):
    # Plackett angular representation with the 32-point Gauss-Legendre rule.
    angle=asin(rho)/2
    base=normal(z)**2
    if not angle: return base
    zz=z*z
    return base+angle/(2*pi)*sum(w*exp(-zz/(1+sin(angle*(1+x)))) for x,w in RULE)

def row(z,rho):
    mass=joint(z,rho)
    k=sqrt((1-rho)/(1+rho))
    f=2*density(z)*normal(k*z)
    j=f/mass
    jp=(-z*f+2*k*density(z)*density(k*z))/mass-j*j
    return log(mass),j,jp

def one(p):
    lo,hi=0.,p+0.
    for _ in range(70):
        z=(lo+hi)/2
        if z*normal(z)<(p-1)*density(z): lo=z
        else: hi=z
    return z,log(2*normal(z))-z*z/(2*(p-1))

def entropy(w):
    return -w*log(w)-(1-w)*log1p(-w)

def pair(p,q,start=None):
    z0,sigma=one(p)
    w=(1+q)/2
    rho=q**(p-1)
    d=(p-1)*(1+q**(p-2))/2
    f=(p-1)-d
    za,zb=start if start else (z0,z0)
    def evaluate(a,b):
        la,ja,jpa=row(a,rho)
        lb,jb,jpb=row(b,-rho)
        u,v=w*ja,(1-w)*jb
        r1,r2=a-d*u-f*v,b-f*u-d*v
        excess=log(2)+entropy(w)+w*la+(1-w)*lb-a*u-b*v+(d*(u*u+v*v)+2*f*u*v)/2-2*sigma
        return r1,r2,jpa,jpb,excess
    r1,r2,fa,fb,trial=evaluate(z0,z0)
    for step in range(45):
        r1,r2,fa,fb,excess=evaluate(za,zb)
        if max(abs(r1),abs(r2))<2e-12*(1+max(abs(za),abs(zb))):
            return excess,za,zb,trial,step,max(abs(r1),abs(r2))
        j11=1-d*w*fa
        j12=-f*(1-w)*fb
        j21=-f*w*fa
        j22=1-d*(1-w)*fb
        det=j11*j22-j12*j21
        delta1=(j22*r1-j12*r2)/det
        delta2=(-j21*r1+j11*r2)/det
        factor=1.
        for _ in range(30):
            z1=za-factor*delta1
            z2=zb-factor*delta2
            if z1>=0 and z2>=0:
                e1,e2,*_=evaluate(z1,z2)
                if e1*e1+e2*e2 < r1*r1+r2*r2:
                    break
            factor*=.5
        else:
            raise ArithmeticError((p,q,za,zb,r1,r2))
        za,zb=z1,z2
    raise ArithmeticError((p,q,za,zb))

if __name__=='__main__':
    for p in range(3,20):
        print(p,one(p),[(q, pair(p,q)[:1],pair(p,q)[3]) for q in [-.99,-.75,-.5,-.25,0,.25,.5,.75,.99]], flush=True)
