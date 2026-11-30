"""Symbolic triangle coefficient c3 of the reduced 3-replica exponent (SK, cutoff b, tilt lam).
Parametrization: s=R(t), r=s(t+s), so t=r/s-s; V=1-r; mu=2e=2(lam+s).
f(m)=log Phi(m-b) at the saddle: f'=s, f''=-r, f'''=r(t+s)-s(1-r).
Tetrachoric coefficients as functions of the mean: g1=s(t), g2=-t s(t)."""
import sympy as sp, itertools
s,r,lam,eps=sp.symbols('s r lam eps')
t=r/s-s
f1,f2,f3=s,-r,r*(t+s)-s*(1-r)
g1=[s,-r,f3]            # value and two m-derivatives (s'=-r, s''=-r'=f3)
g2=[-t*s,-(s-t*r)]      # value and m-derivative
P3=[(1,2),(1,3),(2,3)]
q={k:sp.Symbol('q%d%d'%k) for k in P3}; Y={k:sp.Symbol('Y%d%d'%k) for k in P3}
dw={a:sp.Symbol('dw%d'%a) for a in (1,2,3)}
def sym(d,a,b): return d[(min(a,b),max(a,b))]
def tr(x):
    x=sp.expand(x); return sum(x.coeff(eps,k)*eps**k for k in range(4))
q={k:eps*v for k,v in q.items()}; Y={k:eps*v for k,v in Y.items()}; dw={a:eps*v for a,v in dw.items()}
blocks=[]
for e12,e13 in itertools.product((1,-1),repeat=2):
    blocks.append({(1,2):e12,(1,3):e13,(2,3):e12*e13})
def E(e,a,b): return e[(min(a,b),max(a,b))]
body=0
for e in blocks:
    x=sum(e[k]*q[k] for k in P3); p=(1+x)/4
    dm={a:dw[a]+sum(E(e,a,b)*sym(Y,a,b) for b in (1,2,3) if b!=a) for a in (1,2,3)}
    logT0=sum(f1*dm[a]+f2*dm[a]**2/2+f3*dm[a]**3/6 for a in (1,2,3))
    G1={a:g1[0]+g1[1]*dm[a]+g1[2]*dm[a]**2/2 for a in (1,2,3)}
    G2={a:g2[0]+g2[1]*dm[a] for a in (1,2,3)}
    rho={k:e[k]*q[k] for k in P3}
    X=tr(sum(rho[(a,b)]*G1[a]*G1[b] for a,b in P3)+sum(rho[(a,b)]**2/2*G2[a]*G2[b] for a,b in P3))
    for a in (1,2,3):
        b,c=[k for k in (1,2,3) if k!=a]
        X+=sym(rho,a,b)*sym(rho,a,c)*G2[a]*G1[b]*G1[c]
    X=tr(X+rho[(1,2)]*rho[(1,3)]*rho[(2,3)]*g2[0]**3)
    X2=tr(X*X); X3=tr(X2*X)
    body+=tr(p*tr(logT0+X-X2/2+X3/3))
ent=0
for e in blocks:
    x=sum(e[k]*q[k] for k in P3)
    ent+=-(1+x)*(x-x**2/2+x**3/3)/4
cost=-sum((s+dw[a])**2/2-s**2/2 for a in (1,2,3))-sum((Y[k]-2*lam*q[k])**2 for k in P3)
tilt=2*lam**2*sum(q[k]**2 for k in P3)
O=body+ent+cost+tilt
O=tr(O); O=sum(O.coeff(eps,k) for k in (1,2,3))
q={k:sp.Symbol('q%d%d'%k) for k in P3}; Y={k:sp.Symbol('Y%d%d'%k) for k in P3}; dw={a:sp.Symbol('dw%d'%a) for a in (1,2,3)}
vars_=list(q.values())+list(Y.values())+list(dw.values())
# critical point in (Y,dw) to first order: solve linear system from quadratic part
O2=sum(term for term in sp.Add.make_args(O) if sp.Poly(term,*vars_).total_degree()<=2)
unk=list(Y.values())+list(dw.values())
sol=sp.solve([sp.diff(O2,u) for u in unk],unk,dict=True)[0]
Ostar=sp.expand(O.subs(sol))
Q=list(q.values())
poly=sp.Poly(Ostar,*Q)
c3=sp.simplify(poly.coeff_monomial(Q[0]*Q[1]*Q[2]))
c2=sp.simplify(poly.coeff_monomial(Q[0]**2))
print('first-order solution:',{k:sp.simplify(v) for k,v in sol.items()})
print('c2 (coef of q12^2) =',sp.factor(c2))
print('c3 (coef of q12 q13 q23) =',sp.factor(c3))
V=1-r; mu=2*(lam+s)
print('check c2 vs Lemma/2:',sp.simplify(c2-V*(mu+2-V)*(mu+V-2)/(2*(2-V))))
lamx=sp.solve(sp.Eq(mu+V,2),lam)[0]
print('c3 at crossing minus V^3:',sp.simplify(c3.subs(lam,lamx)-V**3))
