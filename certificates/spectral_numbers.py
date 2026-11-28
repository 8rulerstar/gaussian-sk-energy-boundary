"""Enclose scalar spectral bounds, counting examples, and the DGZ comparison."""

from interval_normal import D, LOG_OF_TWO, Interval, _density, _first_moment_at_trial, _normal_cdf


def interval(lo, hi):
    return Interval(D(lo), D(hi))


def solve_s_at(u):
    lo, hi = D(0), D(1)
    for _ in range(74):
        midpoint = (lo + hi) / 2
        t = u - Interval.point(midpoint)
        sign = midpoint - _density(t) / _normal_cdf(t)
        if sign.lower > 0:
            hi = midpoint
        elif sign.upper < 0:
            lo = midpoint
        else:
            raise ArithmeticError(sign)
    return Interval(lo, hi)


def solve_s(u):
    assert u.lower >= 1
    return Interval(
        solve_s_at(Interval.point(u.upper)).lower,
        solve_s_at(Interval.point(u.lower)).upper,
    )


def entropy(u, s, e):
    return LOG_OF_TWO - e.square() + s.square() / 2 + _normal_cdf(u - s).ln()


def boundary(u):
    s = solve_s(u)
    mu = 1 + u * s
    return mu - u, mu / 2, entropy(u, s, mu / 2)


def point_window(b, e):
    u = 2 * e - b
    s = solve_s(u)
    return entropy(u, s, e), 2 * e - 1 - u * s, e - s


def spherical_cost(x):
    return ((2 - x).square() - 1) / 4 + x.ln() / 2


def quadratic_row(b, e, gamma):
    scale = (1 + gamma).sqrt()
    argument = (2 * e - b) * scale
    s = solve_s(argument)
    tilt = e - scale * s
    variance = (1 - s * argument) / (1 + gamma)
    exponent = entropy(argument, s, e) - (1 + gamma).ln() / 2 + gamma * variance / 2
    return tilt, variance, exponent


def verify_spherical_deficit(b, e, annealed):
    a = 2 - 2 * e
    trial = Interval.point("1.048")
    c = (trial - 1).square() / (2 * a * trial)
    tilt, variance, tilted_exponent = quadratic_row(b, e, 2 * c)

    tangent_at_four = spherical_cost(trial) + c * a * (4 - trial)
    tangent_slack = spherical_cost(Interval.point("1.5")) - tangent_at_four
    assert tilt.lower > (c * a).upper and tangent_slack.lower > D(".01196")
    upper = tilted_exponent + c * (a * trial - variance) - spherical_cost(trial)
    deficit = annealed - upper
    assert upper.upper < D(".10848854713") and deficit.lower > D(".00001855049")
    print("spherical count upper bound and deficit", upper, deficit)


def verify_dgz_comparison():
    point = Interval.point
    root_two = point(2).sqrt()

    # Strong convexity bounds the infimum in DGZ v2 (2.1) from below.
    h, e, trial = point(".29"), point(".742"), point("-.14")
    argument = 2 * e - h + trial
    mass = _normal_cdf(argument)
    derivative = 2 * trial + _density(argument) / mass
    lower_trial = -e.square() + trial.square() + (2 * mass).ln() - derivative.square() / 2
    _, curvature_factor, _ = point_window(root_two * h, e)
    assert lower_trial.lower > D(".00435") and curvature_factor.lower > D(".00567")
    print("DGZ v2 at h=.29, e=.742: one-point lower bound and curvature factor",
          lower_trial.lower, curvature_factor)

    h_lo, h_hi = point(".35"), point(".352")
    value_lo, _, _ = _first_moment_at_trial(h_lo, ".63")
    value_hi, slope_hi, _ = _first_moment_at_trial(h_hi, ".63")
    assert value_lo.lower > 0 and (value_hi + slope_hi.square() / 2).upper < 0

    # The peak e solves e = R(e-h) and increases with h.
    peak_lo, peak_hi = point(".625"), point(".635")
    _, left_slope, _ = _first_moment_at_trial(h_lo, ".625")
    _, right_slope, _ = _first_moment_at_trial(h_hi, ".635")
    assert left_slope.lower > 0 and right_slope.upper < 0
    trial = point("-.72")
    argument = 2 * peak_hi - root_two * h_lo + trial
    upper_trial = (-peak_lo.square() + trial.square() / 2
                   + (2 * _normal_cdf(argument)).ln() + h_hi.square() / 2)
    assert upper_trial.upper < D("-.0265")
    print("DGZ v2 near h-star: upper bound on Gaussian Sigma + b^2/4", upper_trial.upper)


def verify_spectral_numbers():
    point = Interval.point
    assert solve_s(point(1)).lower > D(".51")
    u_cross = interval("1.151363245834", "1.151363245836")
    assert boundary(point(u_cross.lower))[2].upper < 0
    assert boundary(point(u_cross.upper))[2].lower > 0
    b_cross, e_cross, _ = boundary(u_cross)
    assert D(".28609368627") < b_cross.lower <= b_cross.upper < D(".28609368629")
    assert D(".71872846605") < e_cross.lower <= e_cross.upper < D(".71872846607")
    print("margin and energy at crossing", b_cross, e_cross)

    s_cross = solve_s(u_cross)
    variance_cross = 1 - s_cross * u_cross
    tilt_cross = e_cross - s_cross
    second_derivative = s_cross * (u_cross.square() - variance_cross)
    slope = (s_cross * variance_cross / e_cross + second_derivative) * e_cross / (tilt_cross * variance_cross)
    cubic_coefficient = slope.positive_integer_power(3) / (12 * tilt_cross * variance_cross.positive_integer_power(3))
    assert D("15.01470857") < cubic_coefficient.lower <= cubic_coefficient.upper < D("15.01470859")
    print("cubic energy deficit coefficient at crossing", cubic_coefficient)

    u_zero = interval("1.34426595175", "1.34426595178")
    assert boundary(point(u_zero.lower))[0].lower > 0
    assert boundary(point(u_zero.upper))[0].upper < 0
    assert D(".67213297587") < u_zero.lower / 2 < u_zero.upper / 2 < D(".67213297590")
    print("energy at spectral boundary when b=0", u_zero / 2)

    energy = interval(".686", ".687")
    complexity, gap, tilt = point_window(point(".02"), energy)
    assert complexity.lower > 0 and gap.lower > D(".03069") and tilt.lower > 0
    complexity_at_left, _, _ = point_window(point(".02"), point(energy.lower))
    assert D(".10850") < complexity_at_left.lower <= complexity_at_left.upper < D(".10851")
    print("band annealed exponent and positive spectral slack", complexity_at_left, gap)

    mu = 2 * point(".686")
    u = mu - point(".02")
    variance = 1 - u * solve_s(u)
    theta = (mu + (mu.square() - 4 * (1 - variance)).sqrt()) / 2
    excess = (theta - 1).square() / theta
    deficit = excess.square() / 4
    typical_upper = complexity_at_left - deficit
    assert deficit.lower > D(".00000104708") and typical_upper.upper < D(".108506051")
    print("spectral concentration: count deficit at least", deficit.lower,
          "and typical count exponent at most", typical_upper.upper)
    verify_spherical_deficit(point(".02"), point(energy.lower), complexity_at_left)

    for b, left, right in [(".28", ".72203746", ".72203747"), (".30", ".71026742", ".71026744")]:
        assert point_window(point(b), point(left))[0].lower > 0
        assert point_window(point(b), point(right))[0].upper < 0
        _, spectral, tilt = point_window(point(b), interval(left, right))
        assert tilt.lower > 0
        print("annealed max energy and spectral slack", b, interval(left, right), spectral)

    verify_dgz_comparison()
