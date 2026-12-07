"""Replay a cover using only the recorded rational trials and interval arithmetic."""
from pathlib import Path
import csv
from collections import defaultdict
from decimal import Decimal as D
from certify_middle import enclosure_at_trials

def main():
    if not __debug__:
        raise SystemExit("Run this verifier with Python assertions enabled.")
    path = Path(__file__).with_name("frozen-trials.csv")
    spans = defaultdict(list)
    worst = D("-Infinity")
    with path.open() as stream:
        for row in csv.DictReader(stream):
            p = int(row["p"])
            a, b, plus, minus, single = (D(row[k]) for k in
                ("q_left", "q_right", "plus_trial", "minus_trial", "one_trial"))
            sign = 1 if a > 0 else -1
            assert D(0) < sign*a and D(0) < sign*b and a < b
            upper = enclosure_at_trials(p,a,b,plus,minus,single)
            assert upper <= D(row["upper"]) < 0, (p,a,b,upper)
            spans[p,sign].append((a,b))
            worst = max(worst, upper)
    assert set(spans) == {(p,sign) for p in range(3,20) for sign in (-1,1)}
    for (p,sign), segments in spans.items():
        segments.sort()
        a,b=(D(".01"),D(".84")) if sign>0 else (D("-.84"),D("-.01"))
        assert segments[0][0]==a and segments[-1][1]==b
        assert all(x[1]==y[0] for x,y in zip(segments,segments[1:]))
    print("signed domains =",len(spans))
    print("accepted closed intervals =",sum(map(len,spans.values())))
    print("largest directed upper bound =",worst)

if __name__=="__main__":
    main()
