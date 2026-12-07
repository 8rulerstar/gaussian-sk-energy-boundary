"""Lower band edge sigma=0 for -0.1 <= b <= b_cross.

This is the part of Assumption 3 of Dandi, Gamarnik and Zdeborova not covered by
global_band, in the consistent normalization (their E_max(h) is our lower edge).
On sigma=0 with t < t_*, lambda=E(t)-s(t) < 0. The curve t in [T_A, T_B] covers
b_edge(t) from below -0.1 up to above b_cross, since b_edge increases on t < t_*.
Checks: P(q, lambda/(1+q^2)) < 0 = 2 sigma for 0 < q <= 1-2*END_BETA, and the
endpoint bound P(q, lambda/2) <= -c sqrt(beta) for beta <= END_BETA.
"""

from decimal import Decimal as D
from functools import lru_cache
from math import exp

import frontier
from frontier import LOG_OF_TWO, P, PI, box, middle_bound, trial_coefficients
from interval_normal import Interval, _normal_cdf
from trial_points import _float_cdf, _float_phi, _float_quadrature, choose_sum_trial
import global_band as gb


@lru_cache(maxsize=8192)
def _wide_trial(w, b):
    """trial_points._choose_trial with the search range [0, 3] instead of [0, 1.2].
    Only a trial point; middle_bound recertifies whatever value is chosen."""
    w, b = float(w), float(b)
    k, quadrature = _float_quadrature(w)
    lo, hi = 0.0, 3.0
    for _ in range(30):
        z = (lo + hi) / 2
        tt = z - b
        mass = _float_cdf(tt) - sum(coefficient * exp(-a * tt * tt) for a, coefficient in quadrature)
        numerator = _float_phi(tt)
        if w < 1:
            numerator *= 2 * _float_cdf(k * tt)
        if mass <= 0 or w * numerator > z * mass:
            lo = z
        else:
            hi = z
    return D(f"{(lo + hi) / 2:.8f}")


def _point_trial(cutoff, q, proxy):
    weight = (1 + q) / 2
    midpoint = (cutoff.lower + cutoff.upper) / 2
    if proxy:
        return choose_sum_trial(weight, midpoint)
    return _wide_trial(weight, midpoint)


T_A, T_B = D("-.8845"), D("-.2109")
END_BETA = D(".0001")


def disk_total(t, radius, a_max, b_max, rate_max, s_max, w_max):
    """spectral_curve.check_complex_disk with box-specific constants."""
    radius = P(radius)
    move = P(a_max) * radius + P(b_max) * radius.square()
    shift = move + 2 * P(rate_max) * radius / (1 - radius)
    phi_shift = P(".4") * shift * (shift.square() / 2).exp()
    correlation_shift = radius * P(".16") * (shift.square() / (1 - radius)).exp() / (1 - radius.square()).sqrt()
    phi_min = _normal_cdf(P(t.lower))
    if not phi_min.lower > phi_shift.upper:
        return None
    mass_min = (phi_min - phi_shift).square() - correlation_shift
    if not mass_min.lower > 0:
        return None
    log_bound = (-2 * phi_min.ln() - 2 * (1 - phi_shift / phi_min).ln()
                 - (1 - correlation_shift / (phi_min - phi_shift).square()).ln())
    argument = ((1 + radius) / (1 - radius)).sqrt() * (P(t.magnitude()) + shift)
    complex_cdf = P(".5") + P(".4") * argument * (argument.square() / 2).exp()
    log_slope = 2 * P(".4") * (shift.square() / 2).exp() * complex_cdf / mass_min
    x_bound = P(s_max) + move
    total = (2 * LOG_OF_TWO - (1 + radius) * (1 - radius).ln() + 2 * P(w_max) / (1 - radius.square())
             + x_bound.square() + (1 + radius) * log_bound
             + (x_bound + (1 + radius) * log_slope / 2).square())
    return total.upper


RADII, QC, ORDER = (D(".05"), D(".035"), D(".028")), D(".02"), 80


def central_edge(t):
    """Bound (P-0)/q^2 on 0<q<=QC on the t-box at sigma=0, or None."""
    s, r, s2, g, energy, rate, margin = gb.band_point(t, P(0))
    a, b = trial_coefficients(t, s, rate, r)
    if s2.lower <= 0:
        return None
    w = (g - s.square()).magnitude()
    # Round the constants up slightly so the disk constants dominate the box.
    consts = [D(str(round(float(x) * 1.02 + 1e-3, 3))) for x in (a.magnitude(), b.magnitude(), rate.magnitude(), s.upper, w)]
    for radius in RADII:
        disk = disk_total(t, radius, *consts)
        if disk is not None:
            break
    else:
        return None
    assert a.magnitude() <= consts[0] and b.magnitude() <= consts[1] and rate.magnitude() <= consts[2]
    assert s.upper <= consts[3] and w <= consts[4]
    quartic, second = gb.quartic_bound_at(t, s, energy, rate, r, a, b, int(disk) + 1, QC, radius, ORDER)
    # 2E+V-2 < 0 on the curve is checked in curvature(); the q^2 coefficient has its sign.
    if second.upper >= 0:
        return None
    if quartic.upper < 0:
        return second.upper
    bound = (P(second.upper) + P(QC).square() * P(quartic.upper)).upper
    return bound if bound < 0 else None


def cover_1d(check, lo, hi, depth_max=30):
    pending = [(lo, hi, 0)]
    count, worst = 0, D("-Infinity")
    while pending:
        left, right, depth = pending.pop()
        try:
            value = check(box(left, right))
        except ArithmeticError:
            value = None
        if value is not None and value < 0:
            count += 1
            worst = max(worst, value)
            continue
        assert depth < depth_max, (left, right, value)
        mid = (left + right) / 2
        pending += [(left, mid, depth + 1), (mid, right, depth + 1)]
    return count, worst


def curvature(t):
    s, r, s2, g = gb.base(t)
    return (2 * g.sqrt() + (1 - r) - 2).upper


def middle_edge(q0, q1):
    # Worker processes only: widen the trial search. Any trial gives a valid bound.
    frontier.point_trial = _point_trial
    deriv, base_ = gb.band_derivatives(P(0)), gb.band_baseline(P(0))
    # b may be negative, so 'sum-tail' (positive minority cutoff) can fail; each mode is a valid
    # upper bound, so take the least one that evaluates.
    modes = ("sum-tail", "sum-cdf", "exact") if D(q0) >= D(".975") else ("exact",)
    pending = [(T_A, T_B, D(q0), D(q1), 0)]
    count, worst = 0, D("-Infinity")
    while pending:
        left, right, lo, hi, depth = pending.pop()
        value = D("Infinity")
        for mode in modes:
            try:
                value = min(value, middle_bound(box(left, right), box(lo, hi), mode, deriv, base_))
            except ArithmeticError:
                pass
            if value < 0:
                break
        if value < 0:
            count += 1
            worst = max(worst, value)
            continue
        assert depth < 40, (left, right, lo, hi, value)
        if right - left > (hi - lo) * 2:
            mid = (left + right) / 2
            pending += [(left, mid, lo, hi, depth + 1), (mid, right, lo, hi, depth + 1)]
        else:
            mid = (lo + hi) / 2
            pending += [(left, right, lo, mid, depth + 1), (left, right, mid, hi, depth + 1)]
    return count, worst


def endpoint_edge(pieces=400):
    """Endpoint inequality of global_band with lambda range of the curve."""
    beta = P(END_BETA)
    worst = D("-Infinity")
    step = (T_B - T_A) / pieces
    for i in range(pieces):
        t = box(T_A + i * step, T_A + (i + 1) * step)
        s, r, s2, g, energy, rate, margin = gb.band_point(t, P(0))
        lam = P(rate.magnitude())
        y = Interval(t.lower, (t + 2 * lam * beta).upper)
        y_abs = P(y.magnitude())
        c = (1 - beta).sqrt() * (-P(y.square().upper) / (2 * (1 - beta))).exp() / (PI * _normal_cdf(P(y.upper)))
        eps_over_root = 1 / (PI * (1 - beta).sqrt() * _normal_cdf(P(y.lower)))
        eps = eps_over_root * beta.sqrt()
        assert eps.upper < 1
        upper_slope = s * (P(".8") * y_abs / (1 - beta).sqrt() + eps_over_root) / (1 - eps)
        # The lower slope uses s - delta >= 0 and 1 - .8 kappa |y| >= 0, kappa = sqrt(beta/(1-beta)).
        assert (s - 2 * lam * beta).lower >= 0 and (1 - P(".8") * (beta / (1 - beta)).sqrt() * y_abs).lower >= 0
        lower_slope = s * (beta.sqrt() + P(".8") * y_abs / (1 - beta).sqrt()) + 2 * lam * beta.sqrt()
        slope = max(upper_slope.upper, lower_slope.upper)
        a_term = -_normal_cdf(t).ln() + 2 * lam * s
        excess = beta.sqrt() * (1 - beta.ln() + a_term + P(slope).square() / 2) - c * (1 - beta)
        assert excess.upper < 0, (t, excess)
        worst = max(worst, excess.upper)
    return worst


def verify_dgz_lower_edge(workers=None):
    import os
    from multiprocessing import get_context
    margin_a = gb.band_point(P(T_A), P(0))[6]
    margin_b = gb.band_point(P(T_B), P(0))[6]
    assert margin_a.upper < D("-.1") and margin_b.lower > gb.B_CROSS_LOW
    # On the curve e = E(t) and E^2 = G(t) increases (G' = s(1-r) > 0), while b <= h_star.
    energy_a = gb.band_point(P(T_A), P(0))[4]
    assert energy_a.lower > D(".18") > D(".35131830995") / 2
    print(f"lower edge: b_edge({T_A}) <= {margin_a.upper:.6f}, b_edge({T_B}) >= {margin_b.lower:.6f}, "
          f"e >= {energy_a.lower:.6f} > b/2", flush=True)
    n, w = cover_1d(curvature, T_A, T_B)
    print(f"lower edge curvature 2E+V-2: {n} intervals, at most {w}", flush=True)
    n, w = cover_1d(central_edge, T_A, T_B)
    print(f"lower edge central 0<q<={QC}: {n} intervals, bound on P/q^2 at most {w}", flush=True)
    cuts = (str(QC), ".05", ".08", ".15", ".25", ".35", ".50", ".65", ".80", ".90", ".95", ".975", ".985", ".998", ".9998")
    workers = workers or int(os.environ.get("CERT_WORKERS", os.cpu_count() or 1))
    pairs = list(zip(cuts, cuts[1:]))
    with get_context("spawn").Pool(min(workers, len(pairs))) as pool:
        for (q0, q1), (n, w) in zip(pairs, pool.starmap(middle_edge, pairs)):
            assert w < 0
            print(f"lower edge middle [{q0}, {q1}]: {n} rectangles, upper {w}", flush=True)
    print(f"lower edge endpoint beta<={END_BETA}: excess per sqrt(beta) at most {endpoint_edge()}", flush=True)

