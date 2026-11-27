# The first-moment energy boundary for stable bisections in the Gaussian SK model

[Read the manuscript (PDF)](gaussian-sk-energy-boundary.pdf)

This computer-assisted research draft studies balanced spin configurations in the Gaussian Sherrington–Kirkpatrick model. Stability is tested against every single-spin flip in the full hypercube, with the same lower bound on each local field.

For each fixed margin below the existence threshold, the first-moment upper energy is the limiting maximum precisely at or above the crossing margin, approximately 0.28609368628. Below the crossing, the draft proves a strict gap and a simultaneous lower bound of 0.71872846605 minus any fixed positive tolerance with high probability. The exact upper energy below the crossing remains open.

The manuscript describes where OpenAI Codex was used in the proofs, drafting, and certificates.

## Run the certificate

From the extracted archive directory, use ordinary Python with assertions enabled.

~~~text
python -B -E -S certificates/verify.py
~~~

The command uses the Python standard library and reads no external data. It was tested with Python 3.12. The options ignore Python environment settings and skip the loading of site packages. The last line should be `ALL CERTIFICATES PASSED`. The file `verification.txt` records a reference run. Timing depends on the machine.

| Check | File | Reference result |
| --- | --- | --- |
| Scalar crossing, endpoint, and upper-saddle pair bounds | `certificates/frontier.py` | 43 central intervals and 685 intermediate rectangles |
| Positive-complexity window and scalar spectral quantities | `certificates/spectral_numbers.py` | Positive annealed exponent and spectral slack in the specified window |
| Stronger-margin counting witness | `certificates/positive_example.py` | 3 central boxes and 68 intermediate intervals |

The arithmetic and integration remainders are implemented in `certificates/interval_normal.py`. `certificates/trial_points.py` proposes trial shifts, which are checked by the interval bounds. The manuscript gives the analytic reduction from these inequalities to its asymptotic statements.

## Build the manuscript

From the same directory, use a LaTeX installation with the standard AMS, geometry, graphicx, and hyperref packages.

~~~text
latexmk -pdf manuscript.tex
~~~

Tectonic also builds the manuscript with `tectonic manuscript.tex`. The PDF figure is included as a source asset.
