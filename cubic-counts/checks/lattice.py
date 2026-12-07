"""[Proof] Rational Stirling, lattice and cycle determinants at d=3."""
import sys
sys.dont_write_bytecode = True
from itertools import combinations, product
from math import factorial, prod
from sympy import Matrix, Rational as R, diag, eye, zeros, kronecker_product
from sympy.matrices.normalforms import hermite_normal_form

def star_types(d, replicas, sign, t):
    colors = list(product((-1, 1), repeat=replicas))
    c = len(colors)
    cap = (d-1)//2
    types = []
    for i, spin in enumerate(colors):
        for partial in product(range(d+1), repeat=c-1):
            counts = (*partial, d-sum(partial))
            if counts[-1] < 0:
                continue
            bad = [sum(count for count,color in zip(counts,colors)
                       if spin[j]*color[j] != sign) for j in range(replicas)]
            if max(bad) > cap:
                continue
            m = factorial(d)//prod(factorial(k) for k in counts)
            types.append((i,counts,m*t**sum(bad)))
    normalizer = sum(w for i,h,w in types)
    return c, [(i,h,w/normalizer) for i,h,w in types]

def local_square(sign, replicas):
    d = 3
    c, types = star_types(d,replicas,sign,R(1,2))
    nt = len(types)
    x = Matrix([w for i,h,w in types])
    B = Matrix(c*c,nt,lambda edge,r: (
        types[r][1][edge%c] if types[r][0] == edge//c else 0))
    h = B*x
    cross = list(combinations(range(c),2))
    A = Matrix([[1]*nt]+[list(B.row(i*c+j)-B.row(j*c+i)) for i,j in cross])
    D = Matrix.vstack(*[B.row(i*c+i) for i in range(c)])
    aug = A.row_join(zeros(A.rows,c)).col_join(D.row_join(2*eye(c)))
    g = abs(hermite_normal_form(aug).det())
    H = diag(*[1/v for v in x])-B.T*diag(*[1/(2*v) for v in h])*B
    bordered = H.row_join(A.T).col_join(A.row_join(zeros(A.rows)))
    tangent = Matrix.hstack(*A.nullspace())
    assert (tangent.T*H*tangent).is_positive_definite
    det = abs(bordered.det(method='domain-ge'))
    value = R(2)**(c-1)*prod(h[i*c+j] for i,j in cross)*g**2/(
        prod(x)*R(2)**(2*c)*det)
    return value, g, nt, nt-A.rows

def cycle_square(sign):
    Q=Matrix([[R(3,4),R(1,4)],[1,0]])
    T=Q*diag(1,-1)
    U=diag(R(-1,4),sign*T)
    return 1/(eye(9)-2*kronecker_product(U,U)).det()

BUDGET_SCALE = R(1)

def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions.')
    for sign in (1,-1):
        name={1:'F',-1:'AF'}[sign]
        C1,g1,t1,l1=local_square(sign,1)
        C2,g2,t2,l2=local_square(sign,2)
        target=cycle_square(sign)*BUDGET_SCALE
        ratio=C2/C1**2
        assert ratio==target, f"cycle-to-lattice budget mismatch: sign={name}, lattice={ratio}, requested={target}"
        print(f'[Proof] d=3 {name}: types={t1},{t2} tangent={l1},{l2} '
              f'augmented indices={g1},{g2} C1^2={C1} C2^2={C2} '
              f'local ratio squared={ratio} cycle budget squared={target} '
              f'match={ratio==target}')
if __name__=='__main__':
    main()
