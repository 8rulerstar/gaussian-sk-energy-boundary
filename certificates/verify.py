"""Run the complete numerical proof certificate with Python's standard library."""

import sys
from time import perf_counter


def main():
    if not __debug__:
        raise SystemExit("Run this certificate without -O and with PYTHONOPTIMIZE unset.")

    from frontier import verify_frontier
    from positive_example import verify_positive_example
    from spectral_numbers import verify_spectral_numbers

    stages = (
        ("Upper frontier and overlap bounds", verify_frontier),
        ("Spectral crossing and annealed comparison", verify_spectral_numbers),
        ("Positive-complexity witness", verify_positive_example),
    )
    for title, check in stages:
        start = perf_counter()
        print(f"\n{title}", flush=True)
        check()
        print(f"PASS ({perf_counter() - start:.1f} s)", flush=True)
    print("\nALL CERTIFICATES PASSED")


if __name__ == "__main__":
    main()
