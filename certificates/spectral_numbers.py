"""Enclose the scalar spectral boundary and the positive-complexity example."""

from interval_normal import D, LOG_OF_TWO, Interval, _density, _normal_cdf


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

    for b, left, right in [(".28", ".72203746", ".72203747"), (".30", ".71026742", ".71026744")]:
        assert point_window(point(b), point(left))[0].lower > 0
        assert point_window(point(b), point(right))[0].upper < 0
        _, spectral, tilt = point_window(point(b), interval(left, right))
        assert tilt.lower > 0
        print("annealed max energy and spectral slack", b, interval(left, right), spectral)
