"""Directed-interval zero-tilt SK stable-count pair certificate on 0 <= b <= .29."""
from pathlib import Path
import sys
from functools import lru_cache

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here / "upstream"))
from interval_normal import D, Interval, LOG_OF_TWO, _block, _first_moment_at_trial, _normal_joint_derivatives
from positive_example import binary_entropy, block_curvature
from trial_points import _choose_trial

P = Interval.point
ZERO = P(0)
INNER = D(".08")
END = D(".992")


def midpoint(interval):
    return (interval.lower + interval.upper) / 2


def split(interval):
    m = midpoint(interval)
    return Interval(interval.lower, m), Interval(m, interval.upper)


def curvature(q, b):
    w = (1 + q) / 2
    z = P(_choose_trial(midpoint(w), midpoint(b)))
    jt, *_ = _normal_joint_derivatives(z-b, q)
    residual = -z + w * jt
    # If f'' <= -1 then the unique optimizer lies between z and z+f'(z).
    z_range = z + Interval(min(D(0), residual.lower), max(D(0), residual.upper))
    return block_curvature(z_range - b, q, ZERO)


def central(q, b):
    return (curvature(q, b) + curvature(-q, b) - 1).upper


@lru_cache(maxsize=512)
def one_trial(b):
    b0 = midpoint(b)
    z = _choose_trial(D(1), b0)
    val, _, _ = _first_moment_at_trial(P(b0), z)
    _, _, partial_b = _first_moment_at_trial(b, z)
    return val, partial_b


def middle(q, b):
    q0, b0 = midpoint(q), midpoint(b)
    w = (1 + q) / 2
    w0 = (1 + q0) / 2
    value1, one_b = one_trial(b)
    terms = []
    for wj, wc in [(w, w0), (1-w, 1-w0)]:
        trial = _choose_trial(wc, b0)
        terms.append(_block(wj, wc, trial, b, P(b0)))
    (plus, dw_plus, res_plus, db_plus), (minus, dw_minus, res_minus, db_minus) = terms
    center = LOG_OF_TWO + binary_entropy(P(w0)) + plus + minus - 2 * value1
    dq = ((1-w).ln() - w.ln() + dw_plus - dw_minus) / 2
    db = db_plus + db_minus - 2 * one_b
    # Use fixed one-point trial as lower bound and optimize each two-point block
    # with the strong concavity penalty (residual)^2/2.
    upper = center + (res_plus.square() + res_minus.square()) / 2
    upper += P(q.upper-q0) * dq.magnitude() + P(b.upper-b0) * db.magnitude()
    return upper.upper


def proof_boxes(q_edges, func, target):
    b_edges = [D(i) / 100 for i in range(0, 29, 2)] + [D(".29")]
    work = [(Interval(a, z), Interval(l, r))
            for a, z in zip(q_edges, q_edges[1:]) for l, r in zip(b_edges, b_edges[1:])]
    count, max_bound = 0, D("-Infinity")
    while work:
        q, b = work.pop()
        try:
            ub = func(q, b)
        except ArithmeticError:
            ub = D("Infinity")
        if ub < target:
            max_bound = max(max_bound, ub)
            count += 1
            continue
        assert max(q.upper-q.lower, b.upper-b.lower) > D("1e-8"), (q, b, ub)
        if q.upper-q.lower >= b.upper-b.lower:
            work.extend((part, b) for part in split(q))
        else:
            work.extend((q, part) for part in split(b))
    return count, max_bound


def main():
    if not __debug__:
        raise SystemExit("Run without -O.")
    trial = _choose_trial(D(1), D(".29"))
    single, _, _ = _first_moment_at_trial(P(".29"), trial)
    edge_entropy = binary_entropy((1-P(END))/2)
    assert edge_entropy.upper < single.lower
    print("Endpoint H(.004) upper, single exponent lower at b=.29:", edge_entropy.upper, single.lower, flush=True)
    print("Central cover and upper bound for Phi'':", proof_boxes([D(0), INNER], central, D("-.05")), flush=True)
    q_edges = list(map(D, [".08", ".15", ".25", ".4", ".6", ".8", ".9", ".96", ".98", ".992"]))
    print("Middle cover and uniform upper bound for Phi-2Sigma:", proof_boxes(q_edges, middle, D("-.00001")), flush=True)


if __name__ == "__main__":
    main()
