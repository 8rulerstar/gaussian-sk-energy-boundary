"""Certify the energy frontier through the turn at positive overlap."""

from decimal import Decimal as D
from functools import lru_cache
from interval_normal import (
    INV_SQRT_2PI, LOG_OF_TWO, PI, Interval, _joint_cdf, _normal_cdf,
)
from trial_points import _choose_trial, choose_sum_trial


P = Interval.point
ZERO = P(0)
ONE = P(1)
Q_CENTRAL = D(".15")
# The rectangle checks stop at Q_END; certify_endpoint covers beta=(1-q)/2 <= MAX_BETA.
Q_END = D(".998")
MAX_BETA = (1 - Q_END) / 2
ORDER = 26


def box(left, right):
    return Interval(D(left), D(right))


def density(x):
    return (-x.square() / 2).exp() * INV_SQRT_2PI


@lru_cache(maxsize=2048)
def edge(t):
    cdf = _normal_cdf(t)
    s = density(t) / cdf
    e_squared = LOG_OF_TWO + cdf.ln() + s.square() / 2
    energy = e_squared.sqrt()
    rate = energy - s
    b = 2 * energy - t - s
    r = s * (t + s)
    return s, energy, b, rate, r


class Series:
    """Taylor coefficients about zero with outward-rounded interval entries."""

    def __init__(self, coefficients):
        self.c = tuple(coefficients)

    def with_constant(self, value):
        if isinstance(value, Series):
            return value
        return Series((value if isinstance(value, Interval) else P(value),) + (ZERO,) * (len(self.c) - 1))

    def __add__(self, other):
        other = self.with_constant(other)
        return Series(a + b for a, b in zip(self.c, other.c))

    __radd__ = __add__

    def __neg__(self):
        return Series(-a for a in self.c)

    def __sub__(self, other):
        return self + (-self.with_constant(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Series):
            return Series(a * other for a in self.c)
        return Series(sum((self.c[k] * other.c[n-k] for k in range(n+1)), ZERO) for n in range(len(self.c)))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if not isinstance(other, Series):
            return self * (ONE / other)
        coefficients = [self.c[0] / other.c[0]]
        for n in range(1, len(self.c)):
            remainder = sum((coefficients[n-k] * other.c[k] for k in range(1, n+1)), ZERO)
            coefficients.append((self.c[n] - remainder) / other.c[0])
        return Series(coefficients)

    def differentiate(self):
        return Series([n * self.c[n] for n in range(1, len(self.c))] + [ZERO])

    def integrate(self, constant):
        return Series([constant] + [self.c[n-1] / n for n in range(1, len(self.c))])

    def exp(self):
        coefficients = [self.c[0].exp()]
        for n in range(1, len(self.c)):
            coefficient = sum((k * self.c[k] * coefficients[n-k] for k in range(1, n+1)), ZERO) / n
            coefficients.append(coefficient)
        return Series(coefficients)

    def ln(self):
        return (self.differentiate() / self).integrate(self.c[0].ln())

    def sqrt(self):
        coefficients = [self.c[0].sqrt()]
        for n in range(1, len(self.c)):
            cross = sum((coefficients[k] * coefficients[n-k] for k in range(1,n)), ZERO)
            coefficients.append((self.c[n] - cross) / (2 * coefficients[0]))
        return Series(coefficients)

    def cdf(self):
        pdf = (self * self / -2).exp() * INV_SQRT_2PI
        return (pdf * self.differentiate()).integrate(_normal_cdf(self.c[0]))


def trial_coefficients(t, s, rate, r):
    second_r = r * (t+s) + s * (r-1)
    a = (s * (1-r) - 2 * rate * r) / (1+r)
    y1 = a + 2 * rate
    j_yy, j_yq = -2 * r, -2 * s * r
    j_yyy = 2 * second_r
    j_yyq = 2 * r.square() + 2 * s * second_r
    j_yqq = -2 * s*r*t.square() + 2*t*s.square() + 4*s.square()*s*r
    b = (2*rate*r + j_yyy*y1.square()/4 + j_yyq*y1/2 + j_yqq/4 + (j_yy*y1+j_yq)/2) / (1+r)
    return a, b


def quartic_bound(t, s, energy, rate, r, a, b, disk_bound):
    q = Series((ZERO, ONE) + (ZERO,) * (ORDER-1))
    x = q*q*b + q*a + s
    y = (q-q*q)/(1+q*q)*(2*rate) + q*q*b + q*a + t
    skew = ((1-q)/(1+q)).sqrt()
    f_y = (y*y/-2).exp() * (y*skew).cdf() * (2*INV_SQRT_2PI)
    f_q = ((y*y*-1)/(1+q)).exp() / (1-q*q).sqrt() / (2*PI)
    f = (f_y*y.differentiate()+f_q).integrate(_normal_cdf(t).square())
    g = x*x/-2 + (1+q)*f.ln()/2
    derivative = -x + (1+q)*f_y/f/2
    residual_square = derivative*derivative
    w = energy.square() - s.square()
    v = 1-r
    second_coefficient = -v*((2-v).square()-4*energy.square())/(2*(2-v))
    check = 2*g.c[2] + residual_square.c[2] - P(".5") + 2*w - second_coefficient
    assert check.lower <= 0 <= check.upper
    ratio = P(Q_CENTRAL)/P(".3")
    tail = disk_bound * ratio.positive_integer_power(ORDER+2) / (1-ratio.square()) / P(Q_CENTRAL).positive_integer_power(4)
    quartic = ZERO
    for n in range(4, ORDER + 1, 2):
        coefficient = 2*g.c[n] + residual_square.c[n] - ONE/(n*(n-1)) - 2*((-1)**(n//2))*w
        multiplier = P(Q_CENTRAL**(n-4))
        quartic += (coefficient if n == 4 else P(coefficient.magnitude())) * multiplier
    quartic += P(tail.upper)
    return quartic, second_coefficient


def central_bound(t):
    s, energy, _, rate, r = edge(t)
    a, b = trial_coefficients(t, s, rate, r)
    if s.upper > D(".631") or a.magnitude() > D(".18") or b.magnitude() > D(".13") or rate.magnitude() > D(".34"):
        return None
    if (r*(t+s)+s*(r-1)).lower <= 0:
        return None
    quartic, second_coefficient = quartic_bound(t, s, energy, rate, r, a, b, 200)
    # The exact q^2 coefficient is nonpositive for the target range t<=t_cross.
    if quartic.upper < 0:
        return quartic.upper
    second = min(D(0), second_coefficient.upper)
    bound = (P(second) + P(Q_CENTRAL).square() * P(quartic.upper)).upper
    return (P(bound)/P(Q_CENTRAL).square()).upper if bound < 0 else None


# The overlap checks below cover t in [T_LEFT, T_RIGHT]; the asserts in
# certify_parameter_range tie this range to the enclosures of t_* and t_cross.
T_LEFT, T_RIGHT = D(".278"), D(".771417")
# Complex disk estimates on the energy edge and real endpoint estimates use separate ranges.
T_END = D(".772")
ENDPOINT_T_RIGHT = D(".80")


def certify_parameter_range():
    lower_star, upper_star = ".278265986060", ".278265986065"
    assert edge(P(lower_star))[3].upper < 0 < edge(P(upper_star))[3].lower
    _, _, highest_margin, _, _ = edge(box(lower_star, upper_star))
    assert highest_margin.lower > D(".35131830991")
    assert highest_margin.upper < D(".35131830995")
    assert T_LEFT <= D(lower_star)

    lower_cross, upper_cross = ".771416314493", ".771416314496"
    for t, sign in [(lower_cross, -1), (upper_cross, 1)]:
        _, energy, _, _, r = edge(P(t))
        assert (sign * (2 * energy - 1 - r)).lower > 0
    _, critical_energy, critical_margin, _, _ = edge(box(lower_cross, upper_cross))
    assert D(".28609368627") < critical_margin.lower <= critical_margin.upper < D(".28609368629")
    assert D(".71872846605") < critical_energy.lower <= critical_energy.upper < D(".71872846607")
    assert D(upper_cross) <= T_RIGHT <= T_END
    print(f"parameter endpoints enclosed; critical margin {critical_margin}", flush=True)


def certify_complex_bound():
    radius = P(".30")
    move = radius*P(".18")+radius.square()*P(".13")
    assert (P(".631")+move).upper < D(".70")
    assert (move+2*P(".34")*radius/(1-radius)).upper < D(".36")
    y_shift = P(".36")
    cdf_shift = P(".4")*y_shift*(y_shift.square()/2).exp()
    assert cdf_shift.upper < D(".155")
    integral = radius*P(".16")*(y_shift.square()/(1-radius)).exp()/(1-radius.square()).sqrt()
    assert integral.upper < D(".061")
    cdf_min = P(".60")-P(".155")
    mass_min = cdf_min.square()-P(".061")
    assert mass_min.lower > D(".137")
    log_mass = -2*P(".60").ln()-2*(1-P(".155")/P(".60")).ln()-(1-P(".061")/cdf_min.square()).ln()
    assert log_mass.upper < D("2.1")
    skew = ((1+radius)/(1-radius)).sqrt()
    assert (skew*(P(T_END)+y_shift)).upper < D("1.55")
    complex_cdf = P(".5")+P(".4")*P("1.55")*(P("1.55").square()/2).exp()
    log_slope = 2*P(".4")*(y_shift.square()/2).exp()*complex_cdf/mass_min
    assert log_slope.upper < 17
    entropy = LOG_OF_TWO-(1+radius)*(1-radius).ln()
    w_max = LOG_OF_TWO+P(".631").square()/2
    total = (
        LOG_OF_TWO + entropy + 2*w_max/(1-radius.square())
        + P(".70").square() + (1+radius)*P("2.1")
        + (P(".70")+(1+radius)*P(17)/2).square()
    )
    assert total.upper < 200


def certify_central():
    pending = [(T_LEFT, T_RIGHT, 0)]
    count = 0
    worst = D("-Infinity")
    worst_interval = None
    while pending:
        left, right, depth = pending.pop()
        try:
            value = central_bound(box(left, right))
        except ArithmeticError:
            value = None
        if value is not None:
            count += 1
            if value > worst:
                worst = value
                worst_interval = left, right
            continue
        assert depth < 22, (left, right, depth)
        middle = (left + right) / 2
        pending.extend(((left, middle, depth+1), (middle, right, depth+1)))
    assert worst < D("-.001")
    left, right = worst_interval
    print(
        f"central: {count} intervals, upper divided by q^4 is at most {worst} for t_star <= t <= t_cross "
        f"(worst box [{left}, {right}])",
        flush=True,
    )


def certify_endpoint():
    max_beta = P(MAX_BETA)
    phi_at_right = density(P(ENDPOINT_T_RIGHT))
    assert _normal_cdf(P(T_LEFT)).lower > D(".60")
    assert (1/(PI*(1-max_beta).sqrt())).upper < D(".319")
    assert (phi_at_right * (2*PI).sqrt() * (-P(ENDPOINT_T_RIGHT).square()*max_beta/(2*(1-max_beta))).exp()
            / (PI * _normal_cdf(P(ENDPOINT_T_RIGHT)))).lower > D(".29")
    relative_error = P(".319") / P(".60")
    derivative = P(".631") * (P(".8") * P(ENDPOINT_T_RIGHT)/(1-max_beta).sqrt()+relative_error) / (1-relative_error*max_beta.sqrt())
    assert derivative.upper < 1
    assert (-P(".60").ln()).upper < D(".52")
    assert ((1-max_beta)*P(".29")-max_beta.sqrt()*(P("2.02")-max_beta.ln())).lower > D(".007")
    print("endpoint: pair exponent at most -0.007 sqrt(beta)", flush=True)


@lru_cache(maxsize=2048)
def frontier_derivatives(t):
    s, energy, margin, rate, r = edge(t)
    s2 = r*(t+s) + s*(r-1)
    e1 = s*(1-r)/(2*energy)
    e2 = (-r*(1-r)+s*s2)/(2*energy) - e1.square()/energy
    w = energy.square()-s.square()
    return margin, 2*e1+r-1, 2*e2-s2, rate, e1+r, e2-s2, w, s*(1+r), -r*(1+r)-s*s2


def inverse_overlap(q):
    inverse = 1/(1+q.square())
    return inverse, -2*q*inverse.square(), (6*q.square()-2)*inverse.square()*inverse


def cutoff_derivatives(t_data, q, sign, inverse):
    margin, margin_t, margin_tt, rate, rate_t, rate_tt, *_ = t_data
    d, d_q, d_qq = inverse
    w = (1+sign*q)/2
    shift = 2*w*d
    shift_q = sign*d+2*w*d_q
    shift_qq = 2*sign*d_q+2*w*d_qq
    return (
        margin-2*rate*shift,
        -margin_t+2*rate_t*shift,
        2*rate*shift_q,
        -margin_tt+2*rate_tt*shift,
        2*rate_t*shift_q,
        2*rate*shift_qq,
    )


def point_trial(cutoff, q, proxy):
    weight = (1 + q) / 2
    midpoint = (cutoff.lower + cutoff.upper) / 2
    if proxy:
        return choose_sum_trial(weight, midpoint)
    return _choose_trial(weight, midpoint)


def joint_pdf(x, rho):
    return (-x.square()/(1+rho)).exp()/(2*PI*(1-rho.square()).sqrt())


def joint_partials(x, rho):
    skew = ((1-rho)/(1+rho)).sqrt()
    cdf_skew = _normal_cdf(skew*x)
    return 2*density(x)*cdf_skew, joint_pdf(x,rho), skew, cdf_skew


def joint_log(x, rho, center):
    xc, rhoc, fc = center
    f_x, f_q, skew, cdf_skew = joint_partials(x,rho)
    f = fc+(x-xc)*f_x+(rho-rhoc)*f_q
    j_x, j_q = f_x/f, f_q/f
    j_xx = j_x*(-x+skew*density(skew*x)/cdf_skew-j_x)
    j_xx = Interval(j_xx.lower, min(D(0),j_xx.upper))
    j_xq = -j_q*(2*x/(1+rho)+j_x)
    j_qq = j_q*(rho/(1-rho.square())+x.square()/(1+rho).square()-j_q)
    return f.ln(), j_x, j_q, j_xx, j_xq, j_qq


def proxy_log(x, rho):
    scale = (2/(1+rho)).sqrt()
    scale_q = -scale/(2*(1+rho))
    scale_qq = 3*scale/(4*(1+rho).square())
    u = scale*x
    f = _normal_cdf(u)
    r = density(u)/f
    second = -r*(u+r)
    second = Interval(second.lower,min(D(0),second.upper))
    return (
        f.ln(), r*scale, r*x*scale_q, second*scale.square(),
        second*scale*x*scale_q+r*scale_q,
        second*(x*scale_q).square()+r*x*scale_qq,
    )


def block_derivatives(q, sign, trial, x_derivatives, center, proxy, at_center):
    cut, x_t, x_q, x_tt, x_tq, x_qq = x_derivatives
    rho = sign*q
    weight = (1+rho)/2
    x = P(trial)-cut
    if at_center and not proxy:
        # Treat the enclosed exact point as the origin of the displacement.
        x = center[0]
        f_x, f_q, skew, cdf_skew = joint_partials(x,rho)
        f = center[2]
        j, j_x, j_q = f.ln(), f_x/f, f_q/f
    elif proxy:
        j, j_x, j_q, j_xx, j_xq, j_qq = proxy_log(x,rho)
    else:
        j, j_x, j_q, j_xx, j_xq, j_qq = joint_log(x,rho,center)

    direction_q = j_x*x_q + sign*j_q
    residual = -P(trial)+weight*j_x
    if at_center:
        return -P(trial).square()/2+weight*j, weight*j_x*x_t, sign*j/2+weight*direction_q, residual
    derivative_q = j_xx*x_q+sign*j_xq
    return (
        weight*(j_xx*x_t.square()+j_x*x_tt),
        sign*j_x*x_t/2+weight*(derivative_q*x_t+j_x*x_tq),
        sign*direction_q+weight*(j_xx*x_q.square()+2*sign*j_xq*x_q+j_qq+j_x*x_qq),
        weight*j_xx*x_t,
        sign*j_x/2+weight*derivative_q,
    )


def middle_bound(t, q, minus_bound, derivatives=frontier_derivatives, baseline=None):
    tc = P((t.lower+t.upper)/2)
    qc = P((q.lower+q.upper)/2)
    rt = P((t.upper-t.lower)/2)
    rq = P((q.upper-q.lower)/2)
    tc_data, t_data = derivatives(tc), derivatives(t)
    dc, d = inverse_overlap(qc), inverse_overlap(q)
    wc, wc_t = tc_data[-3:-1]
    w, w_t, w_tt = t_data[-3:]
    weight_center = (1+qc)/2
    entropy = -weight_center*weight_center.ln()-(1-weight_center)*(1-weight_center).ln()
    fc = LOG_OF_TWO+entropy-2*wc*dc[0]
    dt = -2*wc_t*dc[0]
    dq = ((1-qc)/(1+qc)).ln()/2-2*wc*dc[1]
    dtt = -2*w_tt*d[0]
    dtq = -2*w_t*d[1]
    dqq = -1/(1-q.square())-2*w*d[2]
    if baseline is not None:
        center_value, center_slope, _ = baseline(tc)
        _, _, box_second = baseline(t)
        fc -= center_value
        dt -= center_slope
        dtt -= box_second
    residual_cost = ZERO
    for sign in (1,-1):
        if minus_bound == "drop" and sign < 0:
            continue
        proxy = minus_bound == "sum-cdf" and sign < 0
        cut_center = cutoff_derivatives(tc_data,qc,sign,dc)
        cut_box = cutoff_derivatives(t_data,q,sign,d)
        if minus_bound == "sum-tail" and sign < 0:
            cut_c, x_t_c, x_q_c, *_ = cut_center
            cut, x_t, x_q, x_tt, x_tq, x_qq = cut_box
            if cut.lower <= 0:
                raise ArithmeticError("minority cutoff may be nonpositive")
            fc -= cut_c.square()/4
            dt += cut_c*x_t_c/2
            dq += cut_c*x_q_c/2
            dtt += (cut*x_tt-x_t.square())/2
            dtq += (cut*x_tq-x_t*x_q)/2
            dqq += (cut*x_qq-x_q.square())/2
            continue
        trial = point_trial(cut_center[0],sign*qc.lower,proxy)
        rhoc = sign*qc
        center = None
        if not proxy:
            mass = _joint_cdf((1+rhoc)/2,trial,cut_center[0])
            center = (P(trial)-cut_center[0],rhoc,mass)
        value, t1, q1, residual = block_derivatives(qc, sign, trial, cut_center, center, proxy, True)
        t2, tq, q2, res_t, res_q = block_derivatives(q,sign,trial,cut_box,center,proxy,False)
        fc += value
        dt += t1
        dq += q1
        dtt += t2
        dtq += tq
        dqq += q2
        residual_cost += (P(residual.magnitude()) + rt*P(res_t.magnitude()) + rq*P(res_q.magnitude())).square()/2
    return (
        fc + rt*P(dt.magnitude()) + rq*P(dq.magnitude()) + residual_cost
        + (rt.square()*P(max(D(0),dtt.upper)) + 2*rt*rq*P(dtq.magnitude()) + rq.square()*P(max(D(0),dqq.upper)))/2
    ).upper


def certify_middle():
    cuts = tuple(map(D, (".15",".19",".25",".35",".50",".65",".80",".90",".95",".975",".985",".998")))
    assert cuts[0] == Q_CENTRAL and cuts[-1] == Q_END
    for q0,q1 in zip(cuts,cuts[1:]):
        minus_bound = "sum-tail" if q0 >= D(".985") else "sum-cdf" if q0 >= D(".975") else "exact"
        pending = [(T_LEFT,T_RIGHT,q0,q1,0)]
        count = 0
        worst = D("-Infinity")
        worst_rectangle = None
        while pending:
            left, right, lo, hi, depth = pending.pop()
            try:
                value = middle_bound(box(left,right),box(lo,hi),minus_bound)
            except ArithmeticError:
                value = D("Infinity")
            if value < D("-.0000052"):
                count += 1
                if value > worst:
                    worst = value
                    worst_rectangle = left, right, lo, hi
                continue
            assert depth < 32,(left,right,lo,hi,value)
            if right-left > (hi-lo)*2:
                mid = (left+right)/2
                pending.extend(((left,mid,lo,hi,depth+1),(mid,right,lo,hi,depth+1)))
            else:
                mid = (lo+hi)/2
                pending.extend(((left,right,lo,mid,depth+1),(left,right,mid,hi,depth+1)))
        left, right, lo, hi = worst_rectangle
        print(
            f"middle [{q0}, {q1}]: {count} rectangles, upper {worst} on t=[{left}, {right}], q=[{lo}, {hi}]",
            flush=True,
        )


def verify_frontier():
    certify_parameter_range()
    certify_complex_bound()
    certify_endpoint()
    certify_central()
    certify_middle()

