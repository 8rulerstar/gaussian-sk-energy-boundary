Signed-overlap interval certificate, Gaussian pure p-spin, p=3,...,19.

    python3 verify_frozen.py

This replays all 426 boxes from frozen-trials.csv, using the stored decimal
trials. It checks the cover, its signs and the directed upper bounds.
No nonstandard library is required. Run with Python assertions enabled.
The transcript is frozen-replay.log. In particular the verifier makes
no use of floating-point optimization.

To independently choose the trials and reconstruct the adaptive partition:

    python3 certify_middle.py --workers 4 --out new-middle-boxes.csv

middle-summary.csv has no header. Its columns are interaction order,
overlap sign, accepted interval count and largest upper bound.
middle-boxes.csv includes the limits and upper bound of every closed box.
The versioned Gaussian integrator is under upstream/ and retains its MIT
license. Its source is 8rulerstar/gaussian-sk-energy-boundary at
5287eb678613f5226db8f742e1a61c8999e90964.
