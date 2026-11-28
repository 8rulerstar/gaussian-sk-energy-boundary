"""Keep an explicit energy band with positive complexity on the gap side."""

from interval_normal import D, LOG_OF_TWO, Interval, _block, _first_moment_at_trial, _normal_joint_derivatives
from trial_points import _choose_trial


A = D(".30")
RATE = D(".24")
CUT = A - 2 * RATE
# verify_central covers |q| <= Q_INNER, verify_middle covers [Q_INNER, Q_END],
# and the endpoint entropy uses rho = (1 - Q_END) / 2.
Q_INNER = D(".01")
Q_END = D(".998")


def verify_single():
    trial = _choose_trial(D(1), CUT)
    value, _, _ = _first_moment_at_trial(Interval.point(CUT), str(trial))
    s_low, s_high = D(".446403"), D(".446405")
    for value_s, sign in [(s_low, 1), (s_high, -1)]:
        _, derivative, _ = _first_moment_at_trial(Interval.point(CUT), str(value_s))
        assert (sign * derivative).lower > 0
    energy = Interval(s_low, s_high) + Interval.point(RATE)
    rate = Interval.point(RATE)
    complexity_lower = (value + rate.square() - 2 * rate * energy).lower
    assert complexity_lower > D(".01303520")
    epsilon = Interval.point(".00035")
    assert (energy-epsilon).lower > D(".686")
    assert (energy+epsilon).upper < D(".687")
    assert (Interval.point(complexity_lower)-2*rate*epsilon).lower > D(".0128")
    rho = Interval.point(".001")
    assert rho.lower == rho.upper == (1 - Q_END) / 2
    endpoint_entropy = (-rho * rho.ln() - (1 - rho) * (1 - rho).ln()).upper
    assert endpoint_entropy < D(".008")
    assert (Interval.point(endpoint_entropy)+2*rate*epsilon).upper < complexity_lower
    print(f"single: e in {energy.lower},{energy.upper}; Sigma > {complexity_lower}", flush=True)
    return value


def verify_central():
    rate = Interval.point(RATE)
    shift_range = D(".43"), D(".46")
    target = D("-.0138")
    rho = Interval(-Q_INNER, Q_INNER)
    weight = (1 + rho) / 2
    cutoff = Interval.point(A) - 2 * rate * (1 + rho)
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
        cutoff = Interval.point(A) - 2 * rate * (1 + rho)
        jt, jq, jtt, jtq, jqq = _normal_joint_derivatives(Interval(lo, hi) - cutoff, rho)
        jtt = Interval(jtt.lower, min(jtt.upper, D(0)))
        mixed = jt / 2 + weight * (jtq + 2 * rate * jtt)
        curvature = jq + 2 * rate * jt + weight * (jqq + 4 * rate * jtq + 4 * rate.square() * jtt)
        curvature += mixed.square() / (1 - weight * jtt)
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


def middle_box(lo, hi, value):
    q = Interval(lo, hi)
    q_center = (lo + hi) / 2
    center = Interval.point(q_center)
    rate = Interval.point(RATE)
    w, w_center = (1 + q) / 2, (1 + q_center) / 2
    b = Interval.point(A) - 4 * rate * w
    b_flip = Interval.point(A) - 4 * rate * (1 - w)
    b_center = Interval.point(A) - 4 * rate * Interval.point(w_center)
    b_flip_center = Interval.point(A) - 4 * rate * (1 - Interval.point(w_center))
    trial = _choose_trial(w_center, b_center.lower)
    trial_flip = _choose_trial(1 - w_center, b_flip_center.lower)
    term, dw, dz, db = _block(w, w_center, trial, b, b_center)
    term_flip, dw_flip, dz_flip, db_flip = _block(1 - w, 1 - w_center, trial_flip, b_flip, b_flip_center)
    center_w = Interval.point(w_center)
    entropy = -center_w * center_w.ln() - (1 - center_w) * (1 - center_w).ln()
    common = LOG_OF_TWO + entropy + term + term_flip + 2 * rate.square() * center.square()
    center_difference = common - 2 * value
    slope = ((1 - w).ln() - w.ln() + dw - dw_flip - 4 * rate * (db - db_flip)) / 2
    slope += 4 * rate.square() * q
    radius = Interval.point(hi - lo) / 2
    return (center_difference + (dz.square() + dz_flip.square()) / 2
            + radius * Interval.point(slope.magnitude())).upper


def verify_middle(value):
    starts = list(map(D, [".01", ".02", ".05", ".1", ".2", ".4", ".6", ".8", ".9", ".95", ".98", ".99", ".995", ".998"]))
    assert starts[0] == Q_INNER and starts[-1] == Q_END
    pending = [(left, right, 0) for left, right in zip(starts, starts[1:])]
    boxes = 0
    worst = D("-Infinity")
    worst_interval = None
    while pending:
        lo, hi, depth = pending.pop()
        try:
            bound = middle_box(lo, hi, value)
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


def verify_positive_example():
    value = verify_single()
    verify_central()
    verify_middle(value)
