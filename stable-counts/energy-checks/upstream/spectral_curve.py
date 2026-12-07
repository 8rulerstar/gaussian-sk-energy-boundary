"""Pair bounds along the positive-energy spectral transition for 0 <= b <= b_cross."""

from functools import lru_cache

from frontier import (
    D, ENDPOINT_T_RIGHT, LOG_OF_TWO, MAX_BETA, P, Q_CENTRAL, Q_END,
    box, density, middle_bound, quartic_bound, trial_coefficients,
)
from interval_normal import _normal_cdf

T_LO, T_HI = D(".771416"), D("1.09")
DISK_BOUND = 1000


@lru_cache(maxsize=2048)
def spectral_data(t):
    s = density(t) / _normal_cdf(t)
    r = s * (t + s)
    s2 = r * (t + s) + s * (r - 1)
    s3 = 2 * r * (1 - r) - (t + 2 * s) * s2
    energy = (1 + r) / 2
    return s, r, s2, energy, -s2 / 2, -s3 / 2


@lru_cache(maxsize=2048)
def spectral_derivatives(t):
    s, r, s2, e, e1, e2 = spectral_data(t)
    # Margin, common tilt and W=e^2-s^2, each followed by two derivatives.
    return (
        2*e-t-s, 2*e1-1+r, 2*e2-s2,
        e-s, e1+r, e2-s2,
        e.square()-s.square(), 2*(e*e1+s*r),
        2*(e1.square()+e*e2-r.square()-s*s2),
    )


@lru_cache(maxsize=2048)
def twice_complexity(t):
    s, r, s2, e, e1, e2 = spectral_data(t)
    return (
        2*(LOG_OF_TWO + _normal_cdf(t).ln() + s.square()/2 - e.square()),
        2*(s*(1-r) - 2*e*e1),
        2*(-r*(1-r) + s*s2 - 2*(e1.square()+e*e2)),
    )


def check_complex_disk():
    radius = P(".30")
    move = P(".12")*radius + P(".14")*radius.square()
    shift = move + 2*P(".42")*radius/(1-radius)
    phi_shift = P(".4") * shift * (shift.square()/2).exp()
    correlation_shift = radius*P(".16") * (shift.square()/(1-radius)).exp()/(1-radius.square()).sqrt()
    phi_min = _normal_cdf(P(T_LO))
    mass_min = (phi_min-phi_shift).square()-correlation_shift
    assert phi_min.lower > phi_shift.upper and mass_min.lower > 0
    log_bound = (-2*phi_min.ln() - 2*(1-phi_shift/phi_min).ln()
                 - (1-correlation_shift/(phi_min-phi_shift).square()).ln())
    argument = ((1+radius)/(1-radius)).sqrt()*(P(T_HI)+shift)
    complex_cdf = P(".5") + P(".4")*argument*(argument.square()/2).exp()
    log_slope = 2*P(".4")*(shift.square()/2).exp()*complex_cdf/mass_min
    x_bound = P(".40")+move
    total = (2*LOG_OF_TWO-(1+radius)*(1-radius).ln() + 2/(1-radius.square())
             + x_bound.square() + (1+radius)*log_bound
             + (x_bound+(1+radius)*log_slope/2).square())
    assert total.upper < DISK_BOUND


def check_central():
    pending = [(T_LO, T_HI, 0)]
    count, worst = 0, D("-Infinity")
    while pending:
        lo, hi, depth = pending.pop()
        t = box(lo, hi)
        s, r, s2, e, _, _ = spectral_data(t)
        rate = e-s
        a, b = trial_coefficients(t, s, rate, r)
        if (s.upper < D(".40") and rate.lower > 0 and rate.upper < D(".42")
                and a.magnitude() < D(".12") and b.magnitude() < D(".14")
                and s2.lower > 0 and 0 < r.lower <= r.upper < 1
                and max(e.square().upper, s.square().upper) < 1):
            quartic, _ = quartic_bound(t, s, e, rate, r, a, b, DISK_BOUND)
            if quartic.upper < D("-.01"):
                count += 1
                worst = max(worst, quartic.upper)
                continue
        assert depth < 20, (lo, hi)
        mid = (lo+hi)/2
        pending.extend(((lo, mid, depth+1), (mid, hi, depth+1)))
    print(f"spectral curve: {count} central intervals, quartic upper {worst}")


def check_middle():
    cuts = list(map(D, (".15", ".20", ".30", ".50", ".75", ".90", ".975", ".985", ".998")))
    assert cuts[0] == Q_CENTRAL and cuts[-1] == Q_END
    count, worst = 0, D("-Infinity")
    for q0, q1 in zip(cuts, cuts[1:]):
        pending = [(T_LO, D("1.02"), q0, q1, 0), (D("1.02"), T_HI, q0, q1, 0)]
        while pending:
            left, right, lo, hi, depth = pending.pop()
            mode = "exact"
            if q0 >= D(".985"):
                mode = "drop" if left >= D("1.02") else "sum-tail"
            elif q0 >= D(".975"):
                mode = "sum-cdf"
            try:
                upper = middle_bound(box(left, right), box(lo, hi), mode,
                                     spectral_derivatives, twice_complexity)
            except ArithmeticError:
                upper = D("Infinity")
            if upper < D("-.00001"):
                count += 1
                worst = max(upper, worst)
                continue
            assert depth < 32, (left, right, lo, hi, upper)
            if right-left > 2*(hi-lo):
                mid = (left+right)/2
                pending.extend(((left, mid, lo, hi, depth+1), (mid, right, lo, hi, depth+1)))
            else:
                mid = (lo+hi)/2
                pending.extend(((left, right, lo, mid, depth+1), (left, right, mid, hi, depth+1)))
    print(f"spectral curve: {count} intermediate rectangles, excess over twice Sigma at most {worst}")


def verify_spectral_curve():
    assert spectral_derivatives(P(T_HI))[0].upper < 0
    # The existing endpoint inequality extends through t=.80. Beyond this,
    # a direct Hamming-ball count costs less than the one-point complexity.
    beta = P(MAX_BETA)
    entropy = -beta*beta.ln()-(1-beta)*(1-beta).ln()
    assert (twice_complexity(P(ENDPOINT_T_RIGHT))[0] / 2).lower > entropy.upper
    t_left, t_right = P("1.067061976770"), P("1.067061976773")
    assert spectral_derivatives(t_left)[0].lower > D(".02") > spectral_derivatives(t_right)[0].upper
    energy = spectral_data(box(t_left.lower, t_right.upper))[3]
    assert D(".67524638854") < energy.lower <= energy.upper < D(".67524638856")
    print("spectral transition energy at b=.02", energy)
    check_complex_disk()
    check_central()
    check_middle()

