Energy-resolved Gaussian SK count
=================================

The interval checks use Python 3 and its standard library. Start in this
directory. The -I flag is optional. Run each command with assertions enabled.

    python3 -I axis_ends.py
    python3 -I margin_slices.py
    python3 -I axis_central.py
    python3 -I axis_middle.py --workers 7
    python3 -I upper_boundary.py --workers 7
    python3 -I all_endpoint.py

axis_ends.py brackets the b=0 lower edge, spectral transition, crossing,
and band tip. It checks the monotonicity needed to select the upper endpoint
of each fixed-t interval. margin_slices.py gives nine-decimal validated
endpoint brackets at seven fixed margins. axis_central.py and axis_middle.py enclose the
small and intermediate overlaps on b=0. upper_boundary.py checks the two
other boundary curves to |q|=.9998. all_endpoint.py checks the remaining
overlaps simultaneously over the full parameter domain. Python subprocesses
only parallelize independent rectangles. The middle outputs may appear in a
different order on reruns.

axis-middle.csv has columns t_min,t_max,q_min,q_max,number_of_boxes,upper.
upper-boundary.csv rows beginning 'middle' prepend the boundary name to
those columns. Rows beginning 'central' contain the boundary name, t_min,
t_max, q_max, number_of_boxes and the upper bound on the excess divided by
q^4. Every printed number following a box count is an upper enclosure, and
every passing box has a negative enclosure. The separate PDF manuscript
derives the inequalities. axis-certificates.tex supplies a detachable
description of the verified analytic bounds.

The primitive interval routines and the source license are under upstream/.
They come from github.com/8rulerstar/gaussian-sk-energy-boundary at commit
5287eb678613f5226db8f742e1a61c8999e90964. Only the supplied Python files are
needed by the certificate entry points.

phase_figure.py is independent of the interval certificates. It requires
NumPy, SciPy and Matplotlib and generates the phase diagram in PDF and PNG
and the floating-point boundary coordinates in phase-coordinates.csv.
