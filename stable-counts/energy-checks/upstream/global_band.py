"""Pair bounds throughout the energy band for b_cross <= b <= h_star.

Coordinates. For t real put s=phi(t)/Phi(t), r=s(t+s) and
G(t)=log 2+log Phi(t)+s^2/2. A point of the band is (t, sigma) with
sigma=Sigma_b(e)>=0 and e=sqrt(G(t)-sigma). Then lambda=e-s, b=2e-t-s and
W=e^2-s^2=G(t)-sigma-s^2. Both band edges are sigma=0. The region K is
t_lowx <= t <= t_cross, sigma >= 0, b >= b_cross.

The checks bound P_{b,e}(q, lambda/(1+q^2)) - 2 sigma from above.
"""

from decimal import Decimal as D
from functools import lru_cache

from frontier import (
    LOG_OF_TWO, P, ZERO, box, density, middle_bound,
)
from interval_normal import Interval, _normal_cdf

B_CROSS_LOW = D(".28609368627")
T_LOW, T_HIGH = D("-.2112"), D(".771417")


@lru_cache(maxsize=4096)
def base(t):
    s = density(t) / _normal_cdf(t)
    r = s * (t + s)
    s2 = r * (t + s) + s * (r - 1)
    g = LOG_OF_TWO + _normal_cdf(t).ln() + s.square() / 2
    return s, r, s2, g


@lru_cache(maxsize=8192)
def band_point(t, sigma):
    s, r, s2, g = base(t)
    energy = (g - sigma).sqrt()
    return s, r, s2, g, energy, energy - s, 2 * energy - t - s


def band_derivatives(sigma):
    """Derivatives in t at fixed sigma, in the layout used by middle_bound."""

    @lru_cache(maxsize=4096)
    def derivatives(t):
        s, r, s2, g, energy, rate, margin = band_point(t, sigma)
        e1 = s * (1 - r) / (2 * energy)
        e2 = (-r * (1 - r) + s * s2) / (2 * energy) - e1.square() / energy
        w = g - sigma - s.square()
        return margin, 2*e1 + r - 1, 2*e2 - s2, rate, e1 + r, e2 - s2, w, s*(1 + r), -r*(1 + r) - s*s2

    return derivatives


def band_baseline(sigma):
    twice = 2 * sigma

    def baseline(t):
        return twice, ZERO, ZERO

    return baseline


def sigma_ceiling(t):
    """Upper bound of sigma with b >= b_cross on the t-box."""
    s, _, _, g = base(t)
    half = (P(B_CROSS_LOW) + t + s) / 2
    lowest = Interval(max(half.lower, D(0)), max(half.upper, D(0)))
    return (g - lowest.square()).upper


def outside(t, sigma):
    """True when every point of the box has b < b_cross."""
    try:
        margin = band_point(t, sigma)[6]
    except ArithmeticError:
        return False
    return margin.upper < B_CROSS_LOW


MIDDLE_CUTS = (".15", ".19", ".25", ".35", ".50", ".65", ".80", ".90", ".95", ".975", ".985", ".998", ".9998")
SIGMA_SCALE = D(20)


def middle_mode(q0):
    if q0 >= D(".985"):
        return "sum-tail"
    if q0 >= D(".975"):
        return "sum-cdf"
    return "exact"


def middle_band_value(t, sigma, q, mode):
    try:
        return middle_bound(t, q, mode, band_derivatives(sigma), band_baseline(sigma))
    except ArithmeticError:
        return D("Infinity")


def certify_middle_band(q0, q1, t_pieces=48, max_depth=48, piece_range=None):
    """Cover K x [q0, q1] by boxes with P - 2 sigma < 0. Returns (count, skipped, worst, worst_box).

    piece_range=(i0, i1) restricts the cover to the t-pieces i0 <= i < i1 for parallel runs.
    """
    q0, q1 = D(q0), D(q1)
    mode = middle_mode(q0)
    step = (T_HIGH - T_LOW) / t_pieces
    pending = []
    i0, i1 = piece_range or (0, t_pieces)
    for i in range(i0, i1):
        left = T_LOW + i * step
        right = T_HIGH if i == t_pieces - 1 else T_LOW + (i + 1) * step
        top = sigma_ceiling(box(left, right))
        if top > 0:
            pending.append((left, right, D(0), top, q0, q1, 0))
    count, skipped = 0, 0
    worst, worst_box = D("-Infinity"), None
    while pending:
        left, right, s_lo, s_hi, lo, hi, depth = pending.pop()
        t, sigma, q = box(left, right), box(s_lo, s_hi), box(lo, hi)
        if outside(t, sigma):
            skipped += 1
            continue
        value = middle_band_value(t, sigma, q, mode)
        if value < 0:
            count += 1
            if value > worst:
                worst, worst_box = value, (left, right, s_lo, s_hi, lo, hi)
            continue
        assert depth < max_depth, (left, right, s_lo, s_hi, lo, hi, value)
        widths = (right - left, (s_hi - s_lo) * SIGMA_SCALE, (hi - lo) * 2)
        k = widths.index(max(widths))
        if k == 0:
            mid = (left + right) / 2
            pending += [(left, mid, s_lo, s_hi, lo, hi, depth + 1), (mid, right, s_lo, s_hi, lo, hi, depth + 1)]
        elif k == 1:
            mid = (s_lo + s_hi) / 2
            pending += [(left, right, s_lo, mid, lo, hi, depth + 1), (left, right, mid, s_hi, lo, hi, depth + 1)]
        else:
            mid = (lo + hi) / 2
            pending += [(left, right, s_lo, s_hi, lo, mid, depth + 1), (left, right, s_lo, s_hi, mid, hi, depth + 1)]
    return count, skipped, worst, worst_box


# Central overlaps. The high regime uses the disk constants of
# frontier.certify_complex_bound (s <= .631, |a| <= .18, |b| <= .13,
# |lambda| <= .34, .278 <= t <= .772, disk radius .3, central radius .15).
# The low regime rechecks a disk of radius .2 for the whole t range and uses
# order 60, so it also covers 0 < q <= .15.
T_SPLIT = D(".278")
LOW_S, LOW_RATE, LOW_A, LOW_B = D(".94"), D(".45"), D(".58"), D(".58")
LOW_DISK_BOUND = 2000
LOW_RADIUS, LOW_CENTRAL, LOW_ORDER = D(".20"), D(".15"), 60
LOW_W = D("1.1")
LOW_SECOND = D("-.02")
# frontier.certify_complex_bound uses |W| <= log 2 + .631^2/2.
HIGH_W = D(".8922")


def check_low_disk():
    """Complex-disk bound for t in [T_LOW, T_HIGH], following spectral_curve.check_complex_disk."""
    radius = P(LOW_RADIUS)
    move = P(LOW_A) * radius + P(LOW_B) * radius.square()
    shift = move + 2 * P(LOW_RATE) * radius / (1 - radius)
    phi_shift = P(".4") * shift * (shift.square() / 2).exp()
    correlation_shift = radius * P(".16") * (shift.square() / (1 - radius)).exp() / (1 - radius.square()).sqrt()
    phi_min = _normal_cdf(P(T_LOW))
    mass_min = (phi_min - phi_shift).square() - correlation_shift
    assert phi_min.lower > phi_shift.upper and mass_min.lower > 0
    log_bound = (-2 * phi_min.ln() - 2 * (1 - phi_shift / phi_min).ln()
                 - (1 - correlation_shift / (phi_min - phi_shift).square()).ln())
    argument = ((1 + radius) / (1 - radius)).sqrt() * (P(T_HIGH) + shift)
    complex_cdf = P(".5") + P(".4") * argument * (argument.square() / 2).exp()
    log_slope = 2 * P(".4") * (shift.square() / 2).exp() * complex_cdf / mass_min
    x_bound = P(LOW_S) + move
    total = (2 * LOG_OF_TWO - (1 + radius) * (1 - radius).ln() + 2 * P(LOW_W) / (1 - radius.square())
             + x_bound.square() + (1 + radius) * log_bound
             + (x_bound + (1 + radius) * log_slope / 2).square())
    assert total.upper < LOW_DISK_BOUND, total
    return total.upper


def quartic_bound_at(t, s, energy, rate, r, a, b, disk_bound, q_central, radius, order):
    """frontier.quartic_bound with the central radius, disk radius and order as parameters."""
    from frontier import Series, ONE, PI, INV_SQRT_2PI
    from interval_normal import _normal_cdf as cdf
    q = Series((ZERO, ONE) + (ZERO,) * (order - 1))
    x = q*q*b + q*a + s
    y = (q-q*q)/(1+q*q)*(2*rate) + q*q*b + q*a + t
    skew = ((1-q)/(1+q)).sqrt()
    f_y = (y*y/-2).exp() * (y*skew).cdf() * (2*INV_SQRT_2PI)
    f_q = ((y*y*-1)/(1+q)).exp() / (1-q*q).sqrt() / (2*PI)
    f = (f_y*y.differentiate()+f_q).integrate(cdf(t).square())
    g = x*x/-2 + (1+q)*f.ln()/2
    derivative = -x + (1+q)*f_y/f/2
    residual_square = derivative*derivative
    w = energy.square() - s.square()
    v = 1-r
    second_coefficient = -v*((2-v).square()-4*energy.square())/(2*(2-v))
    check = 2*g.c[2] + residual_square.c[2] - P(".5") + 2*w - second_coefficient
    assert check.lower <= 0 <= check.upper
    ratio = P(q_central)/P(radius)
    tail = disk_bound * ratio.positive_integer_power(order+2) / (1-ratio.square()) / P(q_central).positive_integer_power(4)
    quartic = ZERO
    for n in range(4, order + 1, 2):
        coefficient = 2*g.c[n] + residual_square.c[n] - ONE/(n*(n-1)) - 2*((-1)**(n//2))*w
        multiplier = P(q_central**(n-4))
        quartic += (coefficient if n == 4 else P(coefficient.magnitude())) * multiplier
    quartic += P(tail.upper)
    return quartic, second_coefficient


def central_band_bound(t, sigma):
    """Return (regime, value) with value < 0 bounding the central excess, or None.

    With second <= 0 on K: if quartic < 0 then P - 2 sigma <= second q^2 + quartic q^4 < 0,
    and value = quartic; otherwise value = second + qc^2 quartic bounds (P - 2 sigma)/q^2.
    """
    from frontier import trial_coefficients, Q_CENTRAL, ORDER
    s, r, s2, g, energy, rate, margin = band_point(t, sigma)
    a, b = trial_coefficients(t, s, rate, r)
    if s2.lower <= 0 or t.lower < T_LOW or t.upper > T_HIGH:
        return None
    if (t.lower >= T_SPLIT and s.upper <= D(".631") and a.magnitude() <= D(".18")
            and b.magnitude() <= D(".13") and rate.magnitude() <= D(".34")
            and (g - sigma - s.square()).magnitude() <= HIGH_W):
        regime, disk, qc, radius, order = "high", 200, Q_CENTRAL, D(".30"), ORDER
    elif (s.upper <= LOW_S and a.magnitude() <= LOW_A and b.magnitude() <= LOW_B
            and rate.magnitude() <= LOW_RATE and (g - sigma - s.square()).magnitude() <= LOW_W):
        regime, disk, qc, radius, order = "low", LOW_DISK_BOUND, LOW_CENTRAL, LOW_RADIUS, LOW_ORDER
    else:
        return None
    if regime == "low":
        # Skip boxes near the crossing, where only the high regime can succeed.
        v = 1 - r
        second_only = -v * ((2 - v).square() - 4 * energy.square()) / (2 * (2 - v))
        if second_only.upper > LOW_SECOND:
            return None
    quartic, second = quartic_bound_at(t, s, energy, rate, r, a, b, disk, qc, radius, order)
    # On K the q^2 coefficient is nonpositive (2e+V-2 <= 2E(t)+V(t)-2 <= 0 for t <= t_cross).
    second_upper = min(D(0), second.upper)
    if quartic.upper < 0:
        return regime, quartic.upper
    bound = (P(second_upper) + P(qc).square() * P(quartic.upper)).upper
    return (regime, bound) if bound < 0 else None


def certify_central_band(t_pieces=64, max_depth=40):
    check_low_disk()
    step = (T_HIGH - T_LOW) / t_pieces
    pending = []
    for i in range(t_pieces):
        left = T_LOW + i * step
        right = T_HIGH if i == t_pieces - 1 else T_LOW + (i + 1) * step
        top = sigma_ceiling(box(left, right))
        if top > 0:
            pending.append((left, right, D(0), top, 0))
    count, worst, worst_box, low_boxes = 0, D("-Infinity"), None, []
    while pending:
        left, right, s_lo, s_hi, depth = pending.pop()
        t, sigma = box(left, right), box(s_lo, s_hi)
        if outside(t, sigma):
            continue
        try:
            result = central_band_bound(t, sigma)
        except ArithmeticError:
            result = None
        if result is not None:
            regime, value = result
            count += 1
            if regime == "low":
                low_boxes.append((left, right, s_lo, s_hi))
            if value > worst:
                worst, worst_box = value, (left, right, s_lo, s_hi)
            continue
        assert depth < max_depth, (left, right, s_lo, s_hi)
        if right - left > (s_hi - s_lo) * SIGMA_SCALE:
            mid = (left + right) / 2
            pending += [(left, mid, s_lo, s_hi, depth + 1), (mid, right, s_lo, s_hi, depth + 1)]
        else:
            mid = (s_lo + s_hi) / 2
            pending += [(left, right, s_lo, mid, depth + 1), (left, right, mid, s_hi, depth + 1)]
    return count, worst, worst_box, low_boxes


# Endpoint overlaps 1-2*END_BETA <= q < 1, with the tilt lambda/2.
END_BETA = D(".0001")
LAMBDA_MAX = D(".45")


def endpoint_constants(t):
    """Constants of the endpoint inequality on a t-box, for all |lambda| <= LAMBDA_MAX, beta <= END_BETA.

    With q=1-2beta and tau=lambda/2, the tilt term is at most -W, the small block is at most 0,
    and the large block at the trial z=s has cutoff argument y0=t+delta, 0<=delta<=2|lambda|beta
    (delta=0 after relaxing when lambda>=0). Plackett's bounds give
        P <= Sigma + H(beta) + beta*A + C^2 beta/2 - c (1-beta) sqrt(beta)
    with A = -log Phi(t) + 2|lambda| R(t), |g'(s)| <= C sqrt(beta), and
    c = sqrt(1-beta) min exp(-y^2/(2(1-beta)))/(pi Phi(y)) over the y0 range.
    """
    from frontier import PI
    beta = P(END_BETA)
    s = density(t) / _normal_cdf(t)
    lam = P(LAMBDA_MAX)
    y = Interval(t.lower, (t + 2 * lam * beta).upper)
    y_abs = P(y.magnitude())
    cdf_y_low = _normal_cdf(P(y.lower))
    y_sq = y.square()
    # Plackett: Phi(y)-p_beta >= sqrt(beta(1-beta)) exp(-y^2/(2(1-beta)))/pi.
    c = (1 - beta).sqrt() * (-P(y_sq.upper) / (2 * (1 - beta))).exp() / (PI * _normal_cdf(P(y.upper)))
    eps_over_root = 1 / (PI * (1 - beta).sqrt() * cdf_y_low)
    eps = eps_over_root * beta.sqrt()
    assert eps.upper < 1
    upper_slope = s * (P(".8") * y_abs / (1 - beta).sqrt() + eps_over_root) / (1 - eps)
    # The lower slope uses s - delta >= 0 and 1 - .8 kappa |y| >= 0, kappa = sqrt(beta/(1-beta)).
    assert (s - 2 * lam * beta).lower >= 0 and (1 - P(".8") * (beta / (1 - beta)).sqrt() * y_abs).lower >= 0
    lower_slope = s * (beta.sqrt() + P(".8") * y_abs / (1 - beta).sqrt()) + 2 * lam * beta.sqrt()
    slope = max(upper_slope.upper, lower_slope.upper)
    a = -_normal_cdf(t).ln() + 2 * lam * s
    return c.lower, slope, a.upper


def certify_endpoint_band(pieces=200):
    beta = P(END_BETA)
    worst = D("-Infinity")
    step = (T_HIGH - T_LOW) / pieces
    for i in range(pieces):
        t = box(T_LOW + i * step, T_HIGH if i == pieces - 1 else T_LOW + (i + 1) * step)
        c, slope, a = endpoint_constants(t)
        root = beta.sqrt()
        # sqrt(beta)(1 - log beta) increases on beta < 1/e, so beta = END_BETA is the worst case.
        excess = root * (1 - beta.ln() + P(a) + P(slope).square() / 2) - P(c) * (1 - beta)
        worst = max(worst, excess.upper)
        assert excess.upper < 0, (t, excess)
    return worst


CURVATURE_T_HIGH = D(".2783")


def certify_lower_curvature(pieces=400):
    """2E(t)+V(t)-2 < 0 on [T_LOW, CURVATURE_T_HIGH], with E(t)=sqrt(G(t)) and V=1-r.

    CURVATURE_T_HIGH exceeds t_* (enclosed in frontier.certify_parameter_range),
    and Section 6 gives monotonicity on [t_*, t_cross].

    Together with the monotonicity on [t_*, t_cross] in Section 6 this gives
    2e+V-2 <= 2E(t)+V(t)-2 <= 0 at every point of K.
    """
    worst = D("-Infinity")
    assert CURVATURE_T_HIGH > D(".278265986065")
    step = (CURVATURE_T_HIGH - T_LOW) / pieces
    for i in range(pieces):
        t = box(T_LOW + i * step, T_LOW + (i + 1) * step)
        s, r, s2, g = base(t)
        value = 2 * g.sqrt() + (1 - r) - 2
        assert value.upper < 0, t
        worst = max(worst, value.upper)
    return worst


def certify_band_range():
    """K lies in T_LOW <= t <= T_HIGH, and e > b/2 on K.

    On the edge sigma=0, d/dt(E-s) = s(1-r)/(2E) + r > 0 and
    d/dt b_edge = (1-r)(s-E)/E, so b_edge increases up to t_* and decreases after it.
    For fixed t, b decreases in sigma. Hence b >= b_cross forces b_edge(t) >= b_cross.
    """
    for t in (T_LOW, T_HIGH):
        assert band_point(P(t), P(0))[6].upper < B_CROSS_LOW, t
    # e >= (b_cross+t+s)/2 on K and t+s is increasing (derivative 1-r > 0).
    s, _, _, _ = base(P(T_LOW))
    e_floor = (P(B_CROSS_LOW) + P(T_LOW) + s) / 2
    assert e_floor.lower > D(".5")
    # lambda = e - s >= (b_cross + t - s)/2, increasing in t; lambda <= E(t) - s(t), increasing in t.
    lam_floor = (P(B_CROSS_LOW) + P(T_LOW) - s) / 2
    s_high, _, _, g_high = base(P(T_HIGH))
    lam_ceiling = g_high.sqrt() - s_high
    assert lam_floor.lower > -LAMBDA_MAX and lam_ceiling.upper < LAMBDA_MAX
    print(f"band range: t in [{T_LOW}, {T_HIGH}], e >= {e_floor.lower:.6f} > b/2, "
          f"{lam_floor.lower:.6f} <= lambda <= {lam_ceiling.upper:.6f}", flush=True)


def _middle_job(args):
    q0, q1, pieces, piece_range = args
    return (q0, q1, piece_range) + certify_middle_band(q0, q1, t_pieces=pieces, piece_range=piece_range)


def middle_jobs():
    """Jobs for parallel runs. The two bands next to the crossing are split over t,
    with pieces 376..383 of 384 (the same t-range as piece 47 of 48) next to t_cross."""
    jobs = []
    for q0, q1 in zip(MIDDLE_CUTS, MIDDLE_CUTS[1:]):
        if q0 in (".15", ".19"):
            jobs += [(q0, q1, 48, rng) for rng in ((0, 40), (40, 44), (44, 45), (45, 46), (46, 47))]
            jobs += [(q0, q1, 384, (i, i + 1)) for i in range(376, 384)]
        else:
            jobs.append((q0, q1, 48, None))
    return jobs


def verify_global_band(workers=None):
    import os
    from multiprocessing import get_context
    certify_band_range()
    print(f"lower curvature 2E+V-2 at most {certify_lower_curvature()} on [{T_LOW}, {CURVATURE_T_HIGH}]", flush=True)
    print(f"low-regime disk bound {check_low_disk()} < {LOW_DISK_BOUND}", flush=True)
    count, worst, worst_box, low = certify_central_band()
    print(f"band central: {count} boxes ({len(low)} with disk radius {LOW_RADIUS}), "
          f"least negative bound {worst} on t=[{worst_box[0]}, {worst_box[1]}], "
          f"sigma=[{worst_box[2]}, {worst_box[3]}]", flush=True)
    workers = workers or int(os.environ.get("CERT_WORKERS", os.cpu_count() or 1))
    results = {}
    with get_context("spawn").Pool(workers) as pool:
        for q0, q1, rng, n, skipped, value, box_ in pool.imap_unordered(_middle_job, middle_jobs()):
            key = (q0, q1)
            total, worst_value, worst_where = results.get(key, (0, D("-Infinity"), None))
            if value > worst_value:
                worst_value, worst_where = value, box_
            results[key] = (total + n, worst_value, worst_where)
    for q0, q1 in zip(MIDDLE_CUTS, MIDDLE_CUTS[1:]):
        n, value, where = results[(q0, q1)]
        assert value < 0
        print(f"band middle [{q0}, {q1}]: {n} boxes, least negative bound {value} on "
              f"t=[{where[0]}, {where[1]}], sigma=[{where[2]}, {where[3]}], q=[{where[4]}, {where[5]}]", flush=True)
    print(f"band endpoint: excess per sqrt(beta) at most {certify_endpoint_band()} for beta <= {END_BETA}", flush=True)

