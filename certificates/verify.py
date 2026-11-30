"""Run the complete numerical proof certificate with Python's standard library."""

import sys
from time import perf_counter


def main():
    if not __debug__:
        raise SystemExit("Run this certificate without -O and with PYTHONOPTIMIZE unset.")

    from frontier import verify_frontier
    from positive_example import verify_positive_example
    from spectral_numbers import verify_spectral_numbers
    from spectral_curve import verify_spectral_curve
    from overlap_tail import verify_overlap_tail
    from variance_witness import verify_variance_witness
    from spherical_pairs import verify_spherical_pairs
    from global_band import verify_global_band
    from dgz_lower_edge import verify_dgz_lower_edge

    stages = (
        ("Upper frontier and overlap bounds", verify_frontier),
        ("Spectral crossing and annealed comparison", verify_spectral_numbers),
        ("Positive-complexity witness", verify_positive_example),
        ("Low-margin spectral curve", verify_spectral_curve),
        ("Quadratic field tilt in the strict-gap window", verify_variance_witness),
        ("Pair tails in the strict-gap window", verify_overlap_tail),
        ("Spectral bounds for pairs in the strict-gap window", verify_spherical_pairs),
        ("Zero overlap throughout the band", verify_global_band),
        ("Lower band edge for -0.1 <= b <= b_cross", verify_dgz_lower_edge),
    )
    for title, check in stages:
        start = perf_counter()
        print(f"\n{title}", flush=True)
        check()
        print(f"PASS ({perf_counter() - start:.1f} s)", flush=True)
    print("\nALL CERTIFICATES PASSED")


if __name__ == "__main__":
    main()
