# The first-moment energy boundary for stable bisections in the Gaussian SK model

Jang Byungkun (장병근)

[Read the manuscript (PDF)](gaussian-sk-energy-boundary.pdf)

This computer-assisted research draft studies balanced spin configurations in the Gaussian Sherrington–Kirkpatrick model. Stability is tested against every single-spin flip in the full hypercube, with the same lower bound on each local field.

The scalar $2e+V_b(e)-2$ determines when the tilted matrix has an upper spectral outlier and gives the sign of the pair exponent's curvature at zero overlap. For each fixed $0\le b<h_*$, the first-moment upper energy is the limiting maximum precisely when $b\ge b_\times$, where $b_\times\simeq0.28609368628$.

For each fixed $0\le b<b_\times$, energy windows sufficiently close below the crossing energy $E_\times\simeq0.71872846606$ contain exponentially many stable configurations with high probability. The typical logarithmic count in each such window lies strictly below the first-moment exponent. The paper also gives a concrete lower-energy example at $b=0.02$ and extends the results for $0\le b<h_*$ to the full spin cube for even $n$. The exact upper energy below the crossing remains open on the balanced slice. On the full cube at $b=0$, a global maximizer is stable, so the limiting upper energy is the Parisi ground-state value.

The manuscript describes the use of OpenAI Codex and Claude Code in developing and revising this work.

## Run the certificate

From the repository root or extracted source directory, use ordinary Python with assertions enabled.

~~~text
python -B -E -S certificates/verify.py
~~~

On systems where `python` is not on the path, such as a default macOS install, use `python3` in its place.

The command uses the Python standard library and reads no external data. It was tested with Python 3.12. The options ignore Python environment settings and skip the loading of site packages. The last line should be `ALL CERTIFICATES PASSED`. The file `verification.txt` records a reference run, including the interval or rectangle attaining the least negative bound in each overlap check. Timing depends on the machine.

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

The build writes `manuscript.pdf`; the committed copy of the same document is `gaussian-sk-energy-boundary.pdf`.

Tectonic also builds the manuscript with `tectonic manuscript.tex`. The PDF figure is included as a source asset.

## License and citation

The manuscript, PDF, and figure are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Python certificate code is distributed under the [MIT License](certificates/LICENSE). Citation metadata for the manuscript and code is in [CITATION.cff](CITATION.cff).
