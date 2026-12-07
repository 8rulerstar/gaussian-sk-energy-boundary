"""Cheap trial coordinates. The interval certificates recheck each trial."""

from functools import lru_cache
from math import ceil, erf, erfc, exp, pi, sqrt

from interval_normal import D, WEIGHTS


def _float_phi(t):
    return exp(-t * t / 2) / sqrt(2 * pi)


def _float_cdf(t):
    return (1 + erf(t / sqrt(2))) / 2


@lru_cache(maxsize=8192)
def _float_quadrature(w):
    if w == 1:
        return 0.0, ()
    k = sqrt((1 - w) / w)
    panels = max(1, ceil(4 * k))
    step = k / panels
    weights = tuple(float(value.lower) for value in WEIGHTS)
    nodes = []
    for i in range(12 * panels + 1):
        weight = weights[i % 12]
        if i not in (0, 12 * panels) and i % 12 == 0:
            weight *= 2
        a = 1 + (i * step / 12) ** 2
        nodes.append((a / 2, weight * step / (pi * a)))
    return k, tuple(nodes)


@lru_cache(maxsize=8192)
def _choose_trial(w, b):
    # An approximate guess only. All accepted boxes recertify this trial.
    w, b = float(w), float(b)
    k, quadrature = _float_quadrature(w)
    lo, hi = 0.0, 1.2
    for _ in range(20):
        z = (lo + hi) / 2
        t = z - b
        mass = _float_cdf(t) - sum(coefficient * exp(-a * t * t) for a, coefficient in quadrature)
        numerator = _float_phi(t)
        if w < 1:
            numerator *= 2 * _float_cdf(k * t)
        if mass <= 0 or w * numerator > z * mass:
            lo = z
        else:
            hi = z
    return D(f"{(lo + hi) / 2:.8f}")


def choose_sum_trial(weight, cutoff):
    """Propose the maximizer of the bound using the sum of two normals."""
    scale = 1 / sqrt(float(weight))
    lo, hi = 0., 3.
    for _ in range(25):
        z = (lo + hi) / 2
        t = scale * (z - float(cutoff))
        mass = erfc(-t / sqrt(2)) / 2
        if mass <= 0 or float(weight) * scale * _float_phi(t) > z * mass:
            lo = z
        else:
            hi = z
    return D(f"{(lo + hi) / 2:.10f}")

