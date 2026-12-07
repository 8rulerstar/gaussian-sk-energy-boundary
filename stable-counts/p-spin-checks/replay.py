"""Recreate both proofs of the finite list of interval inequalities."""
import csv
from decimal import Decimal
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent


def run(path, *args):
    subprocess.run([sys.executable, str(root / path), *args], check=True)


def check_cover(path):
    covers = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            key = int(row["p"]), int(row["sign"])
            left, right, upper = (Decimal(row[k]) for k in ("left", "right", "upper"))
            assert left < right and upper < 0, row
            covers.setdefault(key, []).append((left, right))
    assert set(covers) == {(p, s) for p in range(3, 20) for s in [-1, 1]}
    assert sum(map(len, covers.values())) == 342
    for (_, sign), segments in covers.items():
        segments.sort()
        ends = ("-.84", "-.01") if sign < 0 else (".01", ".84")
        assert (segments[0][0], segments[-1][1]) == tuple(map(Decimal, ends))
        assert all(a[1] == b[0] for a, b in zip(segments, segments[1:]))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so all assertions are enabled")
    with TemporaryDirectory() as tmp:
        run("cert/common_trial.py", "--outdir", tmp)
        check_cover(Path(tmp) / "common-boxes.csv")
        for name in ("common-boxes.csv", "single-state.csv"):
            actual = (Path(tmp) / name).read_text().splitlines()
            expected = (root / "reference" / name).read_text().splitlines()
            assert actual == expected, name
    run("cert/verify_frozen.py")
    run("gram_check.py")
    print("All checks passed.")


if __name__ == "__main__":
    main()
