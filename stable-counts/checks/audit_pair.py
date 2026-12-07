"""Verify the total ordered-pair envelope. See the accompanying proof for split energies."""
from all_margins import D, Interval, P, binary_entropy, central, middle, split
from interval_normal import _normal_cdf, _first_moment_at_trial


def verify_rectangles(q_edges, b_edges, bound, target):
    boxes = [(Interval(q0, q1), Interval(b0, b1))
             for q0, q1 in zip(q_edges, q_edges[1:])
             for b0, b1 in zip(b_edges, b_edges[1:])]
    worst, count = D("-Infinity"), 0
    while boxes:
        q, b = boxes.pop()
        try:
            upper = bound(q, b)
        except ArithmeticError:
            upper = D("Infinity")
        if upper <= target:
            worst, count = max(worst, upper), count + 1
            continue
        qwidth, bwidth = q.upper - q.lower, b.upper - b.lower
        assert max(qwidth, bwidth) > D("1e-8"), (q, b, upper)
        if qwidth >= bwidth:
            boxes.extend((part, b) for part in split(q))
        else:
            boxes.extend((q, part) for part in split(b))
    print(bound.__name__, "boxes", count, "upper", worst, flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled.")
    fs = lambda s: list(map(D, s.split()))
    low = [D(k) / 100 for k in range(0, 29, 2)] + [D(".29")]
    high = fs(".29 .30 .31 .32 .33 .34 .35 .352")
    grid = fs(".08 .15 .25 .4 .6 .8 .9 .96 .98 .992")
    for label, bgrid, qgrid in [("low", low, grid), ("high", high, grid)]:
        print(label, flush=True)
        verify_rectangles(fs("0 .08"), bgrid, central, D("-.05"))
        verify_rectangles(qgrid, bgrid, middle, D("-.00001"))
    sigma29, _, _ = _first_moment_at_trial(P(".29"), ".60")
    gap_low = binary_entropy(P(".004")) - sigma29
    assert gap_low.upper < D("-.011")
    print("low: endpoint gap upper", gap_low.upper, flush=True)
    # sigma(b)+b^2/4 is decreasing on [.29,h_*]: derivative=-z_b+b/2 < 0.
    # sigma(.35)>0 proves h_*>.35, so its minimum is at least .35^2/4.
    loss = -_normal_cdf(P("-.352")).ln()
    gap_high = binary_entropy(P(".004")) + P(".004") * loss - P(".35").square()/4
    assert gap_high.upper < D("-.0004")
    print("high: endpoint gap upper", gap_high.upper, flush=True)
    # Concavity brackets sigma(.352) from above to ensure the high grid reaches h_*.
    val, deriv, _ = _first_moment_at_trial(P(".352"), ".59")
    trial_upper = (val + deriv.square()/2).upper
    if trial_upper >= 0:
        from trial_points import _choose_trial
        val, deriv, _ = _first_moment_at_trial(P(".352"), _choose_trial(D(1), D(".352")))
        trial_upper = (val + deriv.square()/2).upper
    assert trial_upper < 0
    print("sigma(.352) upper", trial_upper, flush=True)
    from trial_points import _choose_trial
    val35, _, _ = _first_moment_at_trial(P(".35"), _choose_trial(D(1), D(".35")))
    assert val35.lower > 0
    _, derivative, _ = _first_moment_at_trial(P(0), ".5")
    assert derivative.lower > 0
    print("sigma(.35) lower", val35.lower, "saddle at b=0 exceeds .5", flush=True)


if __name__ == "__main__":
    main()
