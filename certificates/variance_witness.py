"""Certify the critical local-field variance cap and the edge tangency coefficient."""

from functools import lru_cache
from math import exp

from frontier import ONE, ZERO, Series
from interval_normal import D, INV_SQRT_2PI, LOG_OF_TWO, PI, Interval, _joint_cdf, _normal_cdf
from positive_example import binary_entropy
from spectral_numbers import boundary, quadratic_row, solve_s
from trial_points import _float_cdf, _float_phi, _float_quadrature


P = Interval.point
MARGIN = P(".02")
ENERGY = P(".686")
MU = 2 * ENERGY
VARIANCE_CAP = 2 - MU
GAMMA = Interval(D(".0918433871248838"), D(".0918433871248854"))
INNER = D(".04")
END = D(".96")


@lru_cache(maxsize=4096)
def trial_shift(rho, rate):
    # Floating-point trial only. The interval residual bounds the optimization error.
    rho, rate, gamma, mu, b = map(float, (rho, rate, GAMMA.lower, MU.lower, MARGIN.lower))
    plus, minus = 1 + gamma * (1 + rho), 1 + gamma * (1 - rho)
    common = 1 + gamma * (1 - rho * rho)
    sd = (common / (plus * minus)) ** .5
    skew, nodes = _float_quadrature((1 + rho / common) / 2)
    weight = (1 + rho) / 2
    lo, hi = 0., 1.5
    for _ in range(32):
        a = (lo + hi) / 2
        y = (mu + (a - mu + rate * (1 + rho)) / plus - b) / sd
        mass = _float_cdf(y) - sum(w * exp(-v * y * y) for v, w in nodes)
        slope = 2 * (rate - gamma * (a - mu)) / plus
        slope += 2 * _float_phi(y) * _float_cdf(skew * y) / (max(mass, 1e-30) * plus * sd)
        if a < weight * slope:
            lo = a
        else:
            hi = a
    return P(str((lo + hi) / 2))


def variable(interval, degree):
    return Series((interval, ONE) + (ZERO,) * (degree - 1))


def block(rho, a, rate):
    rate = rho.with_constant(rate)
    plus = (1 + rho) * GAMMA + 1
    minus = (1 - rho) * GAMMA + 1
    common = (1 - rho * rho) * GAMMA + 1
    sd = (common / (plus * minus)).sqrt()
    correlation = rho / common
    offset = a - MU
    y = ((offset + (1 + rho) * rate) / plus + (MU - MARGIN)) / sd
    skew = ((1 - correlation) / (1 + correlation)).sqrt()
    f_y = (y * y / -2).exp() * (skew * y).cdf() * (2 * INV_SQRT_2PI)
    f_rho = (-(y * y) / (1 + correlation)).exp() / (1 - correlation * correlation).sqrt() / (2 * PI)
    mass = _joint_cdf((1 + correlation.c[0]) / 2, D(0), -y.c[0])
    prob = (f_y * y.differentiate() + f_rho * correlation.differentiate()).integrate(mass)
    log_row = ((-offset * offset * GAMMA + offset * (2 * rate) + (1 + rho) * rate * rate) / plus
               + 2 * rate * MU - (plus * minus).ln() / 2 + prob.ln())
    weight = (1 + rho) / 2
    objective = -a * a / 2 + weight * log_row
    derivative = -a + weight * ((-offset * (2 * GAMMA) + 2 * rate) / plus + f_y / (prob * plus * sd))
    return objective, derivative


def envelope_coefficient(q, degree, rate, variance, variable_tilt):
    # For even degree, composing the minus block with -q preserves the sign.
    slope = ENERGY * variance / (2 - variance)
    coefficient = ZERO
    for signed in (q, -q):
        rho = variable(signed, degree)
        shift = rho * rho * P("-.30") + rho * slope + ENERGY
        tilt = rho.with_constant(rate)
        if variable_tilt:
            tilt = tilt / (1 + rho * rho)
        value, residual = block(rho, shift, tilt)
        weight = (1 + rho) / 2
        # Strong concavity turns the squared shift derivative into a value bound.
        envelope = value + residual * residual / 2 - weight * weight.ln() - tilt * (2 * ENERGY)
        coefficient += envelope.c[degree]
    return coefficient


def middle_gap(q, rate, variance, complexity):
    mid = (q.lower + q.upper) / 2
    tilt = rate / (1 + P(mid).square())
    w_mid = (1 + P(mid)) / 2
    center = LOG_OF_TWO + binary_entropy(w_mid) - 4 * tilt * ENERGY + GAMMA * variance - 2 * complexity
    slope = ((1 - q).ln() - (1 + q).ln()) / 2
    error = ZERO
    for sign in (1, -1):
        shift = trial_shift(sign * mid, tilt.lower)
        origin = variable(P(sign * mid), 1)
        fixed_shift = origin.with_constant(shift)
        height, _ = block(origin, fixed_shift, tilt)
        value, residual = block(variable(sign * q, 1), fixed_shift, tilt)
        center += height.c[0]
        slope += sign * value.c[1]
        error += residual.c[0].square() / 2
    radius = P((q.upper - q.lower) / 2)
    return (center + radius * slope.magnitude() + error).upper


def verify_range(lo, hi, bound, target):
    pending = [(lo, hi)]
    boxes, worst = 0, D("-Infinity")
    while pending:
        left, right = pending.pop()
        try:
            upper = bound(Interval(left, right))
        except ArithmeticError:
            upper = D("Infinity")
        if upper < target:
            boxes += 1
            worst = max(upper, worst)
            continue
        assert right - left > D("1e-10"), (left, right, upper, target)
        mid = (left + right) / 2
        pending.extend(((left, mid), (mid, right)))
    return boxes, worst


def verify_edge_coefficient():
    # On the spectral curve u=t+R(t), and the crossing is its zero of complexity.
    u = Interval(D("1.151363245834"), D("1.151363245836"))
    assert boundary(P(u.lower))[2].upper < 0 < boundary(P(u.upper))[2].lower
    s = solve_s(u)
    t, r = u - s, s * u
    variance, energy = 1 - r, (1 + r) / 2
    rate = energy - s
    mills_second = r * u + s * (r - 1)
    edge_slope = mills_second / variance + s / rate * (1 + mills_second / variance)

    # Moments of a standard normal conditioned to exceed -t (its mean is s).
    second = 1 - t * s
    third = (t.square() + 2) * s
    fourth = 3 - (t.square() * t + 3 * t) * s
    central_third = third - 3 * s * second + 2 * s.square() * s
    central_fourth = fourth - 4 * s * third + 6 * s.square() * second - 3 * s.square().square()
    residual_variance = central_fourth - variance.square() - central_third.square() / variance
    coefficient = edge_slope.square() / (4 * rate * residual_variance)
    assert D("6.8092576593") < coefficient.lower <= coefficient.upper < D("6.8092576605")
    print("critical edge: residual variance, absolute spectral slope, quadratic coefficient",
          residual_variance, edge_slope, coefficient, flush=True)


def verify_variance_witness():
    # V_gamma decreases strictly, so the endpoint signs enclose the unique critical tilt.
    assert quadratic_row(MARGIN, ENERGY, P(GAMMA.lower))[1].lower > VARIANCE_CAP.upper
    assert quadratic_row(MARGIN, ENERGY, P(GAMMA.upper))[1].upper < VARIANCE_CAP.lower
    rate, _, complexity = quadratic_row(MARGIN, ENERGY, GAMMA)
    assert D(".107802572191737") < complexity.lower <= complexity.upper < D(".107802572191741")
    assert binary_entropy((1 - P(END)) / 2).upper < complexity.lower
    print("critical field tilt: gamma, rate, variance cap, count exponent",
          GAMMA, rate, VARIANCE_CAP, complexity, flush=True)
    # The analytic quadratic coefficient vanishes when 2e+V=2; cross-check both Taylor jets.
    fixed = envelope_coefficient(ZERO, 2, rate, VARIANCE_CAP, False)
    varying = envelope_coefficient(ZERO, 2, rate, VARIANCE_CAP, True)
    for coefficient in (fixed, varying):
        assert D("-3e-12") < coefficient.lower <= 0 <= coefficient.upper < D("3e-12")
    print("critical center: fixed and varying tilt quadratic enclosures", fixed, varying)
    fourth = verify_range(D(0), INNER,
                          lambda q: envelope_coefficient(q, 4, rate, VARIANCE_CAP, True).upper, D("-.06"))
    print("quadratic central: intervals and fourth derivative / 24 upper bound", *fourth, flush=True)
    middle = verify_range(INNER, END,
                          lambda q: middle_gap(q, rate, VARIANCE_CAP, complexity), D("-1e-8"))
    print("quadratic middle: intervals and gap upper bound", *middle, flush=True)
    verify_edge_coefficient()


if __name__ == "__main__":
    verify_variance_witness()
