Floating-point evaluation of the annealed ordered-pair exponent, b=0
==================================================================
Pure Gaussian p-spin, distinct index tuples, full cube, local-field variance 1.
The saved numbers are natural-log exponents per spin.

python3 sweep.py 2000
python3 validate.py

Both commands need only Python's standard library. The first creates pair-grid.csv
and pair-summary.csv. The second reads that grid and creates signed-sweep-summary.csv.
The 3,998 nonzero signed overlap points per p run from |q|=.0005 to .9995.
All displayed maxima with "grid" or "restricted" refer solely to sampled
points. If strict pointwise separation is established independently, the
supremum on 0<|q|<1 is zero, approached as q tends to zero.

pair_rate.py solves the two-dimensional common-field shift equations by
damped Newton iteration using continuation in signed overlap. Quadrature
uses 32 Gauss-Legendre nodes in the Gaussian correlation angle. validate.py
checks 14 signed points for each p by integrating the normal density in the
common cutoff from zero instead. The largest absolute pair-excess difference
between these floating-point evaluations was 1.013e-9. None of these files
certifies a continuum bound. The manuscript and its interval scripts supply
the analytic and outward-rounded proofs.

signed-sweep-summary.csv reports, for each integer p=3,...,19, the annealed
exponent, the two separate maxima on .01<=|q|<=.99, and point values at
q=+-.5 and q=+-.9995. Tiny positive/negative differences between symmetric
grid candidates are immaterial for selecting a maximizer to tabulate.
