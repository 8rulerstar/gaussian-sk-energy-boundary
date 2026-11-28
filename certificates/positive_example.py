"""Certify the two counting examples and the sparse-set barrier bounds."""

from interval_normal import D, LOG_OF_TWO, Interval, _block, _first_moment_at_trial, _normal_joint_derivatives
from trial_points import _choose_trial


# verify_central covers |q| <= Q_INNER, verify_middle covers [Q_INNER, Q_END],
# and the endpoint entropy uses rho = (1 - Q_END) / 2.
Q_INNER = D(".01")
Q_END = D(".998")


def binary_entropy(p):
    return -p * p.ln() - (1 - p) * (1 - p).ln()


def verify_single(margin, rate, shift):
    cutoff = margin - 2 * rate
    trial = _choose_trial(D(1), cutoff.lower)
    value, _, _ = _first_moment_at_trial(cutoff, str(trial))
    for value_s, sign in [(shift.lower, 1), (shift.upper, -1)]:
        _, derivative, _ = _first_moment_at_trial(cutoff, str(value_s))
        assert (sign * derivative).lower > 0
    energy = shift + rate
    complexity_lower = (value + rate.square() - 2 * rate * energy).lower
    print(f"single: e in {energy.lower},{energy.upper}; Sigma > {complexity_lower}", flush=True)
    return value, energy, complexity_lower


def block_curvature(field, rho, rate):
    weight = (1 + rho) / 2
    jt, jq, jtt, jtq, jqq = _normal_joint_derivatives(field, rho)
    jtt = Interval(jtt.lower, min(jtt.upper, D(0)))
    mixed = jt / 2 + weight * (jtq + 2 * rate * jtt)
    direct = jq + 2 * rate * jt + weight * (jqq + 4 * rate * jtq + 4 * rate.square() * jtt)
    return direct + mixed.square() / (1 - weight * jtt)


def verify_central(margin, rate, shift_range, target):
    rho = Interval(-Q_INNER, Q_INNER)
    weight = (1 + rho) / 2
    cutoff = margin - 2 * rate * (1 + rho)
    for shift, sign in [(shift_range[0], 1), (shift_range[1], -1)]:
        jt, *_ = _normal_joint_derivatives(Interval.point(shift) - cutoff, rho)
        derivative = -Interval.point(shift) + weight * jt
        assert (sign * derivative).lower > 0
    pending = [(*shift_range, -Q_INNER, Q_INNER, 0)]
    boxes = 0
    worst = D("-Infinity")
    worst_box = None
    while pending:
        lo, hi, ql, qh, depth = pending.pop()
        rho = Interval(ql, qh)
        weight = (1 + rho) / 2
        cutoff = margin - 2 * rate * (1 + rho)
        curvature = block_curvature(Interval(lo, hi) - cutoff, rho, rate)
        bound = (2 * curvature + 4 * rate.square() - 1).upper
        if bound < target:
            boxes += 1
            if bound > worst:
                worst = bound
                worst_box = lo, hi, ql, qh
            continue
        assert depth < 24, (lo, hi, ql, qh, bound)
        if hi - lo >= qh - ql:
            mid = (lo + hi) / 2
            pending.extend(((lo, mid, ql, qh, depth + 1), (mid, hi, ql, qh, depth + 1)))
        else:
            mid = (ql + qh) / 2
            pending.extend(((lo, hi, ql, mid, depth + 1), (lo, hi, mid, qh, depth + 1)))
    lo, hi, ql, qh = worst_box
    print(
        f"central: {boxes} boxes, curvature at most {worst} on z=[{lo}, {hi}], q=[{ql}, {qh}]",
        flush=True,
    )


def middle_box(lo, hi, value, margin, rate):
    q = Interval(lo, hi)
    q_center = (lo + hi) / 2
    center = Interval.point(q_center)
    w, w_center = (1 + q) / 2, (1 + q_center) / 2
    b = margin - 4 * rate * w
    b_flip = margin - 4 * rate * (1 - w)
    b_center = margin - 4 * rate * Interval.point(w_center)
    b_flip_center = margin - 4 * rate * (1 - Interval.point(w_center))
    trial = _choose_trial(w_center, b_center.lower)
    trial_flip = _choose_trial(1 - w_center, b_flip_center.lower)
    term, dw, dz, db = _block(w, w_center, trial, b, b_center)
    term_flip, dw_flip, dz_flip, db_flip = _block(1 - w, 1 - w_center, trial_flip, b_flip, b_flip_center)
    center_w = Interval.point(w_center)
    entropy = binary_entropy(center_w)
    common = LOG_OF_TWO + entropy + term + term_flip + 2 * rate.square() * center.square()
    center_difference = common - 2 * value
    slope = ((1 - w).ln() - w.ln() + dw - dw_flip - 4 * rate * (db - db_flip)) / 2
    slope += 4 * rate.square() * q
    radius = Interval.point(hi - lo) / 2
    return (center_difference + (dz.square() + dz_flip.square()) / 2
            + radius * Interval.point(slope.magnitude())).upper


def verify_middle(value, margin, rate):
    starts = list(map(D, [".01", ".02", ".05", ".1", ".2", ".4", ".6", ".8", ".9", ".95", ".98", ".99", ".995", ".998"]))
    assert starts[0] == Q_INNER and starts[-1] == Q_END
    pending = [(left, right, 0) for left, right in zip(starts, starts[1:])]
    boxes = 0
    worst = D("-Infinity")
    worst_interval = None
    while pending:
        lo, hi, depth = pending.pop()
        try:
            bound = middle_box(lo, hi, value, margin, rate)
        except ArithmeticError:
            bound = D("Infinity")
        if bound < 0:
            boxes += 1
            if bound > worst:
                worst = bound
                worst_interval = lo, hi
            continue
        assert depth < 30, (lo, hi, bound)
        mid = (lo + hi) / 2
        pending.extend(((lo, mid, depth + 1), (mid, hi, depth + 1)))
    lo, hi = worst_interval
    print(f"middle: {boxes} intervals, gap at most {worst} on q=[{lo}, {hi}]", flush=True)


def curvature_at_saddle(rho, margin, rate):
    weight = (1 + rho) / 2
    center = (weight.lower + weight.upper) / 2
    trial = Interval.point(_choose_trial(center, (margin - 4 * rate * center).lower))
    cutoff = margin - 4 * rate * weight
    jt, *_ = _normal_joint_derivatives(trial - cutoff, rho)
    residual = -trial + weight * jt
    # The block objective has second derivative at most -1.
    shift = trial + Interval(min(D(0), residual.lower), max(D(0), residual.upper))
    return block_curvature(shift - cutoff, rho, rate)


def verify_stronger_margin():
    from spectral_numbers import point_window

    margin, energy = Interval.point(".0885"), Interval.point(".686")
    complexity, _, rate = point_window(margin, energy)
    assert complexity.lower > D(".08997")
    print("Stronger margin at b=.0885, e=.686: Sigma >", complexity.lower)
    pending = [(D(0), Q_INNER)]
    boxes = 0
    worst = D("-Infinity")
    while pending:
        lo, hi = pending.pop()
        rho = Interval(lo, hi)
        upper = (curvature_at_saddle(rho, margin, rate)
                 + curvature_at_saddle(-rho, margin, rate) + 4 * rate.square() - 1).upper
        if upper < D("-.00005"):
            boxes += 1
            worst = max(worst, upper)
            continue
        assert hi - lo > D("1e-10"), (lo, hi, upper)
        mid = (lo + hi) / 2
        pending.extend(((lo, mid), (mid, hi)))
    print("paired central curvature:", boxes, "intervals, upper", worst)
    single_value = complexity + 2 * rate * energy - rate.square()
    verify_middle(single_value, margin, rate)


def verify_sparse_barriers():
    point = Interval.point
    margin, internal_bound = point(".29"), point(".08")
    support_fraction, radius = point(".00015"), point(".00005")
    inverse_temperature = point(30)
    sparse_slack = (internal_bound.square() / 4 - binary_entropy(support_fraction)
                    - support_fraction * LOG_OF_TWO)
    boundary_slack = 2 * inverse_temperature * (margin - internal_bound) * radius - binary_entropy(radius)
    assert sparse_slack.lower > D(".000025")
    assert boundary_slack.lower > D(".0000848")
    print("sparse-set tail and Gibbs boundary rate lower bounds", sparse_slack.lower, boundary_slack.lower)


def verify_positive_example():
    point = Interval.point
    rho = point(".001")
    assert rho.lower == rho.upper == (1 - Q_END) / 2
    endpoint_entropy = binary_entropy(rho)
    assert endpoint_entropy.upper < D(".008")

    margin, rate = point(".30"), point(".24")
    value, energy, complexity_lower = verify_single(margin, rate, Interval(D(".446403"), D(".446405")))
    assert complexity_lower > D(".01303520")
    epsilon = point(".00035")
    assert (energy - epsilon).lower > D(".686")
    assert (energy + epsilon).upper < D(".687")
    assert (point(complexity_lower) - 2 * rate * epsilon).lower > D(".0128")
    assert (endpoint_entropy + 2 * rate * epsilon).upper < complexity_lower
    verify_central(margin, rate, (D(".43"), D(".46")), D("-.0138"))
    verify_middle(value, margin, rate)

    print("Low-margin counting and overlap witness at b=.02, lambda=.40")
    margin, rate = point(".02"), point(".40")
    value, _, complexity_lower = verify_single(margin, rate, Interval(D(".26959"), D(".26960")))
    assert complexity_lower > D(".12218677") and endpoint_entropy.upper < complexity_lower
    verify_central(margin, rate, (D(".255"), D(".285")), D("-.002"))
    verify_middle(value, margin, rate)
    verify_sparse_barriers()
    verify_stronger_margin()
