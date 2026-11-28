"""Certify the spectral pair-count bound in the window (.686,.687) at margin .02."""

from math import exp, sqrt

from frontier import ONE, ZERO, Series
from interval_normal import D, INV_SQRT_2PI, LOG_OF_TWO, PI, Interval, _joint_cdf
from spectral_numbers import spherical_cost
from trial_points import _float_cdf, _float_phi, _float_quadrature


P = Interval.point
MARGIN = P(".02")
ENERGY = P(".686")
WIDTH = P(".001")
TANGENCY_POINT = P("1.17")


def trial_shift(w, lin, quad_i, quad_c, center):
    # Newton's method supplies a trial only. The interval slope controls its error.
    w, lin, quad_i, quad_c, center = map(float, (w, lin, quad_i, quad_c, center))
    di, dc = 1 + 2*w*quad_i, 1 + 2*(1-w)*quad_c
    vi, vc = w/di, (1-w)/dc
    sd = sqrt(vi + vc)
    skew, nodes = _float_quadrature(vi / (vi + vc))
    a = .7
    for _ in range(5):
        offset = a - center
        y = (center + (offset + w*lin)/di - .02) / sd
        f = _float_cdf(y) - sum(coef*exp(-arg*y*y) for arg, coef in nodes)
        fy = 2*_float_phi(y)*_float_cdf(skew*y)
        fyy = -y*fy + 2*_float_phi(y)*skew*_float_phi(skew*y)
        slope = -a + w*(lin - 2*quad_i*offset + fy/(f*sd))/di
        hessian = -1 + w*(-2*quad_i/di + (fyy/f - (fy/f)**2)/(sd*di)**2)
        a -= slope / hessian
    return P(f"{a:.11f}")


def row(w, lin, quad_i, quad_c, center, a):
    # Independent internal/cross fields have variances w, 1-w before the tilt.
    di = 1 + 2*w*quad_i
    dc = 1 + 2*(1-w)*quad_c
    vi, vc = w/di, (1-w)/dc
    total = vi + vc
    sd = total.sqrt()
    rho = (vi-vc)/total
    skew = (vc/vi).sqrt()
    offset = a-center
    y = ((w*lin+offset)/di + (center-MARGIN))/sd
    fy = (y*y/-2).exp() * (skew*y).cdf() * (2*INV_SQRT_2PI)
    fr = (-(y*y)/(1+rho)).exp() / (1-rho*rho).sqrt() / (2*PI)
    mass = _joint_cdf((1+rho.c[0])/2, D(0), -y.c[0])
    prob = (fy*y.differentiate() + fr*rho.differentiate()).integrate(mass)
    normalizer = (lin*offset + w*lin*lin/2 - quad_i*offset.square())/di
    normalizer += lin*center - (di*dc).ln()/2
    value = w*(normalizer + prob.ln()) - a.square()/2
    residual = w*(lin - quad_i*(2*offset) + fy/(prob*sd))/di - a
    return value, residual.c[0]


def box_upper(ql, qh, ml, mh, tail):
    qm = (ql+qh)/2
    m = (ml+mh)/2
    radius = P((mh-ml)/2)
    center = P(m)
    # The coefficients are trial tilts, frozen at the center of this rectangle.
    q_offset, m_offset = qm-D(".34"), m-D("1.51")
    tau = D(".4021") + D(".28")*q_offset - (D("3.35")+13*q_offset)*m_offset
    kappa = D("-.0217") - D(".92")*q_offset + (D("5.5")+23*q_offset)*m_offset
    if tail:
        tau -= D(".0066")
        kappa += D(".0017")
        assert (tail == "low" and kappa < 0) or (tail == "high" and kappa > 0)
        # The signed mean tilt bounds the entire outer region at its endpoint.
        cost, correction = ZERO, ZERO
    else:
        tangent = (TANGENCY_POINT - 1).square() / (2 * TANGENCY_POINT)
        cost = tangent/(2-P(ml))
        # The tangent penalties cover every majority mean between ml and mh.
        correction = tangent*TANGENCY_POINT - spherical_cost(TANGENCY_POINT) + cost*radius.square() + P(abs(kappa))*radius
    assert tau > 0
    pm = (1+P(qm))/2
    shifts = (
        trial_shift(pm.lower, (2*P(tau)+P(kappa)/pm).lower, (cost/pm).lower, 0, m),
        trial_shift((1-pm).lower, 2*tau, 0, (cost/pm).lower, m),
    )

    def at(q):
        p = (1+q)/2
        inv_p = q.with_constant(1)/p
        shared = inv_p*cost
        majority, var_res = row(p, inv_p*P(kappa)+2*P(tau), shared, q.with_constant(0),
                                center, shifts[0])
        minority, cross_res = row(1-p, q.with_constant(2*P(tau)), q.with_constant(0), shared,
                                  center, shifts[1])
        value = -p*p.ln() - (1-p)*(1-p).ln() + LOG_OF_TWO - 4*P(tau)*ENERGY
        value += correction - P(kappa)*center
        value += (q.with_constant(cost*WIDTH.square()/4)/p)/(1-p)
        return value+majority+minority, (var_res.square()+cross_res.square())/2

    center_value, _ = at(Series((P(qm),)))
    spread, residual = at(Series((Interval(ql, qh), ONE)))
    return (center_value.c[0] + P((qh-ql)/2)*spread.c[1].magnitude() + residual).upper


def verify_band(ql, qh, target):
    bottom, top = D("1.49"), D("1.54")
    for ml, mh, tail in [(bottom, bottom, "low"), (bottom, top, ""), (top, top, "high")]:
        pending = [(ql,qh,ml,mh)]
        count, worst = 0, D("-Infinity")
        while pending:
            left, right, lo, hi = pending.pop()
            try:
                upper = box_upper(left, right, lo, hi, tail)
            except ArithmeticError:
                upper = D("Infinity")
            if upper < target:
                count += 1
                worst = max(upper, worst)
                continue
            assert max(right-left, hi-lo) > D("1e-8"), (left, right, lo, hi, upper)
            if 2*(hi-lo) > right-left:
                mid = (hi+lo)/2
                pending.extend(((left,right,lo,mid), (left,right,mid,hi)))
            else:
                mid = (left+right)/2
                pending.extend(((left,mid,lo,hi), (mid,right,lo,hi)))
        print(f"spherical pairs: |q| in [{ql},{qh}], mean {tail or 'middle'}: {count} boxes, upper {worst}", flush=True)


def verify_spherical_pairs():
    slope = (TANGENCY_POINT - 1).square() / (2 * TANGENCY_POINT)
    assert (spherical_cost(P("1.95")) - spherical_cost(TANGENCY_POINT) - slope * (4 - TANGENCY_POINT)).lower > D(".04")
    verify_band(D(".337"), D(".34"), D(".215602"))
    verify_band(D(".34"), D(".3823"), D(".21560"))


if __name__ == "__main__":
    verify_spherical_pairs()
