"""Finite-n audit of the interaction-parity decomposition and Gaussian means.
Independent exact fractions. Optional diagnostic, not an asymptotic certificate.
"""
from fractions import Fraction
from itertools import combinations
from math import comb


def validate(n, k, p):
    counts = [k, n-k]
    by_type = [list(range(k)), list(range(k,n))]
    denom = comb(n-1,p-1)
    cov = [[[0]*n for _ in range(n)] for parity in (0,1)]
    for S in combinations(range(n),p):
        minus = sum(i >= k for i in S)
        for i in S:
            for j in S:
                cov[minus%2][i][j] += 1
    for odd,mat in enumerate(cov):
        means=[[Fraction(0)]*2 for _ in range(2)]
        for a,indices in enumerate(by_type):
            d,o = mat[indices[0]][indices[0]],mat[indices[0]][indices[1]]
            residual = Fraction(d-o, denom)
            assert residual>0
            for b,J in enumerate(by_type):
                p_sum = sum(mat[i][j] for i in indices for j in J)
                means[a][b] = Fraction(n*p_sum,counts[a]*counts[b]*denom)
                for i in indices:
                    for j in J:
                        # Covariance reconstructed from means plus iid residuals
                        # projected onto each within-class zero-sum subspace.
                        centered = residual*(int(i==j)-Fraction(1,counts[a])) if a==b else 0
                        assert means[a][b]/n+centered == Fraction(mat[i][j],denom)
                gram = sum(comb(n-k,l)*comb(k,p-l)*((p-l,l)[a])*((p-l,l)[b])
                           for l in range(odd,p+1,2) if l<=n-k and p-l<=k)
                assert means[a][b] == Fraction(n*gram,denom*counts[a]*counts[b])
        assert means[0][0]*means[1][1]-means[0][1]**2 > 0


if __name__ == '__main__':
    jobs=[(n,k,p) for n in (11,12,13) for k in (4,6,7) for p in (3,4,5)]
    for job in jobs:
        validate(*job)
    print(len(jobs),"exact checks of residual, mean Gram, and positive definiteness passed")
