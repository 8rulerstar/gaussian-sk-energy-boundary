"""Outward-rounded arithmetic and Gaussian CDF bounds.

Decimal interval operations use directed contexts. CDF errors include an
analytic remainder, independent of the floating-point trial coordinates.
"""

from dataclasses import dataclass
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_EVEN, getcontext
from fractions import Fraction
from functools import lru_cache


getcontext().prec = 70
LOW = Context(prec=42, rounding=ROUND_FLOOR)
HIGH = Context(prec=42, rounding=ROUND_CEILING)
NEAREST = Context(prec=42, rounding=ROUND_HALF_EVEN)
D = Decimal


@dataclass(frozen=True)
class Interval:
    lower: Decimal
    upper: Decimal

    @classmethod
    def point(cls, value):
        x = D(value)
        return cls(x, x)

    @classmethod
    def rational(cls, value):
        value = Fraction(value)
        n, d = D(value.numerator), D(value.denominator)
        return cls(LOW.divide(n, d), HIGH.divide(n, d))

    def __add__(self, other):
        other = _interval(other)
        return Interval(LOW.add(self.lower, other.lower), HIGH.add(self.upper, other.upper))

    __radd__ = __add__

    def __neg__(self):
        return Interval(self.upper.copy_negate(), self.lower.copy_negate())

    def __sub__(self, other):
        return self + (-_interval(other))

    def __rsub__(self, other):
        return _interval(other) + (-self)

    def __mul__(self, other):
        other = _interval(other)
        if self.lower >= 0 and other.lower >= 0:
            return Interval(LOW.multiply(self.lower, other.lower), HIGH.multiply(self.upper, other.upper))
        endpoints = (
            (self.lower, other.lower), (self.lower, other.upper),
            (self.upper, other.lower), (self.upper, other.upper),
        )
        return Interval(
            min(LOW.multiply(a, b) for a, b in endpoints),
            max(HIGH.multiply(a, b) for a, b in endpoints),
        )

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = _interval(other)
        if other.lower <= 0 <= other.upper:
            raise ArithmeticError("interval divisor straddles zero")
        return self * Interval(LOW.divide(D(1), other.upper), HIGH.divide(D(1), other.lower))

    def __rtruediv__(self, other):
        return _interval(other) / self

    def magnitude(self):
        return max(abs(self.lower), abs(self.upper))

    def square(self):
        largest = self.magnitude()
        smallest = D(0) if self.lower <= 0 <= self.upper else min(abs(self.lower), abs(self.upper))
        return Interval(LOW.multiply(smallest, smallest), HIGH.multiply(largest, largest))

    def positive_integer_power(self, exponent):
        value = Interval.point(1)
        for _ in range(exponent):
            value *= self
        return value

    def exp(self):
        return self._monotone(NEAREST.exp)

    def ln(self):
        if self.lower <= 0:
            raise ArithmeticError("interval crosses the logarithm boundary")
        return self._monotone(NEAREST.ln)

    def sqrt(self):
        if self.lower < 0:
            raise ArithmeticError("interval crosses the square root boundary")
        enclosure = self._monotone(NEAREST.sqrt)
        return Interval(max(enclosure.lower, D(0)), enclosure.upper)

    def _monotone(self, function):
        return Interval(NEAREST.next_minus(function(self.lower)), NEAREST.next_plus(function(self.upper)))


def _interval(value):
    return value if isinstance(value, Interval) else Interval.point(value)


def _atan_bounds(inverse, terms):
    x = Fraction(1, inverse)
    partial = sum((-1) ** j * x ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    next_partial = partial + (-1) ** terms * x ** (2 * terms + 1) / (2 * terms + 1)
    return min(partial, next_partial), max(partial, next_partial)


def _pi_bounds():
    low5, high5 = _atan_bounds(5, 40)
    low239, high239 = _atan_bounds(239, 40)
    lo, hi = 16 * low5 - 4 * high239, 16 * high5 - 4 * low239
    return Interval(Interval.rational(lo).lower, Interval.rational(hi).upper)


def _quadrature():
    """Thirteen closed Newton–Cotes nodes on [0, 1], exact through degree 13."""
    nodes = [Fraction(j, 12) for j in range(13)]
    weights = []
    for i, node in enumerate(nodes):
        coeff = [Fraction(1)]
        for j, x in enumerate(nodes):
            if i == j:
                continue
            result = [Fraction(0)] * (len(coeff) + 1)
            for power, value in enumerate(coeff):
                result[power] -= x * value / (node - x)
                result[power + 1] += value / (node - x)
            coeff = result
        weights.append(sum(value / (power + 1) for power, value in enumerate(coeff)))
    assert all(sum(w * x**j for w, x in zip(weights, nodes)) == Fraction(1, j + 1) for j in range(14))
    assert weights == weights[::-1]
    return tuple(Interval.rational(w) for w in weights), Interval.rational(1 + sum(map(abs, weights)))


PI = _pi_bounds()
INV_SQRT_2PI = 1 / (2 * PI).sqrt()
HALF = Interval.point("0.5")
LOG_OF_TWO = Interval.point(2).ln()
WEIGHTS, QUADRATURE_NORM = _quadrature()


@lru_cache(maxsize=4096)
def _normal_cdf_point(x):
    u = Interval.point(abs(x))
    argument = u.square() / 2
    term = u
    result = term
    k = 0
    while True:
        next_term = term * argument * (2 * k + 1) / ((k + 1) * (2 * k + 3))
        if next_term.upper <= D("1e-37"):
            # Taylor's real remainder for exp(-s^2/2), integrated on [0,u].
            result += Interval(next_term.upper.copy_negate(), next_term.upper)
            break
        k += 1
        result += next_term if k % 2 == 0 else -next_term
        term = next_term
        if k > 500:
            raise ArithmeticError("normal CDF expansion outside working range")
    signed = result if x >= 0 else -result
    enclosure = HALF + INV_SQRT_2PI * signed
    return Interval(max(enclosure.lower, D(0)), min(enclosure.upper, D(1)))


def _normal_cdf(x):
    return Interval(_normal_cdf_point(x.lower).lower, _normal_cdf_point(x.upper).upper)


@lru_cache(maxsize=4096)
def _joint_cdf(w, z, b):
    t = Interval.point(z) - b
    kappa = ((1 - w) / w).sqrt()
    panels = max(1, int(HIGH.multiply(D(4), kappa.upper).to_integral_value(rounding=ROUND_CEILING)))
    step = kappa / panels
    u_step = step / 12
    a = t.square() / 2
    result = Interval.point(0)
    for i in range(12 * panels + 1):
        denominator = 1 + (i * u_step).square()
        weight = WEIGHTS[i % 12]
        if i not in (0, 12 * panels) and i % 12 == 0:
            weight = 2 * weight
        result += weight * ((-a * denominator).exp() / denominator)
    # On the complex disk of radius 4/5 around every real midpoint,
    # |1+s^2| >= 1-(4/5)^2 and Re(1+s^2)>0. Cauchy's formula thus
    # bounds the midpoint Taylor remainder after degree 13 uniformly.
    ratio = step / Interval.point("1.6")
    assert ratio.upper <= D("0.157")
    remainder = Interval.rational(Fraction(25, 9)) * ratio.positive_integer_power(14) / (1 - ratio)
    error = (kappa * QUADRATURE_NORM * remainder).upper
    integral = step * result + Interval(error.copy_negate(), error)
    return _normal_cdf(t) - integral / PI


def _block(w_interval, w_center, z, b_interval, b_center):
    t = Interval.point(z) - b_interval
    w_at_center = Interval.point(w_center)
    f_center = _joint_cdf(w_at_center, z, b_center)
    correlation = 2 * w_interval - 1
    density_q = (-t.square() / (1 + correlation)).exp() / (2 * PI * (1 - correlation.square()).sqrt())
    kappa = ((1 - w_interval) / w_interval).sqrt()
    density_t = 2 * INV_SQRT_2PI * (-t.square() / 2).exp() * _normal_cdf(kappa * t)
    f_interval = f_center + 2 * (w_interval - w_at_center) * density_q + (b_center - b_interval) * density_t
    log_fc = f_center.ln()
    log_fi = f_interval.ln()
    trial = Interval.point(z)
    value_at_center = -trial.square() / 2 + w_at_center * log_fc
    derivative_w = log_fi + 2 * w_interval * density_q / f_interval
    weighted_t = w_interval * density_t / f_interval
    derivative_z = -trial + weighted_t
    derivative_b = -weighted_t
    return value_at_center, derivative_w, derivative_z, derivative_b


def _first_moment_at_trial(b, trial):
    z = Interval.point(trial)
    t = z - b
    mass = _normal_cdf(t)
    value = LOG_OF_TWO - z.square() / 2 + mass.ln()
    density_ratio = INV_SQRT_2PI * (-t.square() / 2).exp() / mass
    return value, -z + density_ratio, -density_ratio


def _density(t):
    return INV_SQRT_2PI * (-t.square() / 2).exp()


def _normal_joint_derivatives(t, q):
    k = ((1 - q) / (1 + q)).sqrt()
    q_path = Interval(min(D(0), q.lower), max(D(0), q.upper))

    def density_q(r):
        return (-t.square() / (1 + r)).exp() / (2 * PI * (1 - r.square()).sqrt())

    denominator = _normal_cdf(t).square() + q * density_q(q_path)
    cdf_kt = _normal_cdf(k * t)
    j_t = 2 * _density(t) * cdf_kt / denominator
    j_q = density_q(q) / denominator
    j_tt = j_t * (-t + k * _density(k * t) / cdf_kt - j_t)
    j_tq = -j_q * (2 * t / (1 + q) + j_t)
    j_qq = j_q * (q / (1 - q.square()) + t.square() / (1 + q).square() - j_q)
    return j_t, j_q, j_tt, j_tq, j_qq

