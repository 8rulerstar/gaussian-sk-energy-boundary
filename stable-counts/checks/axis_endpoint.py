"""Uniform outward bound for the near-diagonal zero-margin fiber."""
from all_margins import D, Interval, P
from interval_normal import PI, _density, _normal_cdf

def certificate(t):
    h = P(".0001")
    s = _density(t) / _normal_cdf(t)
    lam = (t-s)/2
    Y = t - 2*lam*Interval(D(0), h.upper)
    R = _density(Y) / _normal_cdf(Y)
    k0 = (1-h).sqrt()
    a = (2/PI).sqrt()*R/k0
    c = k0*(-Y.square()/(2*(1-h))).exp()/(PI*_normal_cdf(Y))
    v = (2/PI).sqrt()*Y.magnitude()/k0
    C = 2*P(lam.magnitude())*h.sqrt()+R*(v+a+h.sqrt()*(1+v*h.sqrt()))/(1-a*h.sqrt())
    return h.sqrt()*(1-h.ln()+2*P(lam.magnitude())*s-_normal_cdf(t).ln()+C.square()/2)-(1-h)*c

if __name__ == '__main__':
    worst = max(certificate(Interval(D(i)/1000,D(i+1)/1000)).upper
                for i in range(-783,1089))
    if worst >= 0:
        raise ArithmeticError(worst)
    print("1872 closed t-intervals, [-.783,1.089]; 0 < delta <= .0001")
    print("upper bound for (P-Sigma)/sqrt(delta):", worst)
