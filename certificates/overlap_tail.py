"""Bound stable-pair counts over the high-overlap tail at b=.02 and e>=.686."""

from interval_normal import D, Interval
from positive_example import binary_entropy, middle_box


def verify_band(left, right, tilt, target):
    margin = Interval.point(".02")
    lower_energy = Interval.point(".686")
    # middle_box subtracts twice its reference value and includes 2*tilt^2*q^2.
    # This reference restores the full tilt term 2*tilt^2*(1+q^2)-4*tilt*e.
    reference = 2 * tilt * lower_energy - tilt.square()
    pending = [(left, right, 0)]
    boxes = 0
    worst = D("-Infinity")
    worst_box = None
    while pending:
        lo, hi, depth = pending.pop()
        try:
            upper = middle_box(lo, hi, reference, margin, tilt)
        except ArithmeticError:
            upper = D("Infinity")
        if upper < target:
            boxes += 1
            if upper > worst:
                worst = upper
                worst_box = lo, hi
            continue
        assert depth < 30, (lo, hi, upper)
        midpoint = (lo + hi) / 2
        pending.extend(((midpoint, hi, depth + 1), (lo, midpoint, depth + 1)))
    lo, hi = worst_box
    print(f"q in [{left}, {right}]: {boxes} intervals, pair exponent <= {worst} on [{lo}, {hi}]")


def verify_overlap_tail():
    # Each tilt is held fixed throughout its band.
    bands = [
        (".3821", ".3823", ".371716", ".21560483"),
        (".3823", ".383", ".37166", ".2155994"),
        (".383", ".40", ".3715", ".215582"),
        (".40", ".414", ".367", ".21508"),
        (".414", ".42", ".3625", ".214585"),
        (".42", ".45", ".361", ".21436"),
        (".45", ".50", ".352", ".21307"),
        (".50", ".60", ".337", ".21021"),
        (".60", ".75", ".305", ".20137"),
        (".75", ".80", ".26", ".17810"),
        (".80", ".85", ".24", ".16705"),
        (".85", ".90", ".23", ".15401"),
        (".90", ".95", ".216", ".13875"),
        (".95", ".99", ".208", ".12104"),
    ]
    previous = D(".3821")
    for left, right, tilt, target in bands:
        assert D(left) == previous < D(right) and D(tilt) > 0
        verify_band(D(left), D(right), Interval.point(tilt), D(target))
        previous = D(right)

    distance = Interval.point(".36")
    code_entropy = binary_entropy(Interval.point(".5") - (distance * (1 - distance)).sqrt())
    assert code_entropy.upper < D(".09804")
    print("independent-set exponent for the overlap-.28 neighbor graph <=", code_entropy.upper)

    # Each state has at most twice a Hamming ball's worth of endpoint partners.
    endpoint_fraction = (1 - Interval.point(previous)) / 2
    endpoint_entropy = binary_entropy(endpoint_fraction)
    assert endpoint_fraction.lower == endpoint_fraction.upper == D(".005")
    assert endpoint_entropy.upper < D(".03148")
    print("q >= .99: Hamming ball exponent <=", endpoint_entropy.upper)
