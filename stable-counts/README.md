# One-spin-flip stable states in Gaussian Ising spin glasses

**Status for v0.3.0:** Proof drafts awaiting external review. No claim of priority is made.

| Read | Scope |
| --- | --- |
| [SK manuscript](sk-stable-counts.pdf) · [TeX](sk-stable-counts.tex) | Total and energy-resolved counts on the full Gaussian SK cube. |
| [Phase diagram](sk-stable-phase-diagram.pdf) · [TeX](sk-stable-phase-diagram.tex) | The hatched region has zero typical regularized count exponent. For energy depth strictly above the Parisi ground-state depth, sufficiently narrow windows are empty with high probability. |
| [Extensions](sk-stable-extensions.pdf) · [TeX](sk-stable-extensions.tex) | Bernoulli couplings and higher-order Gaussian interactions. |
| [Pure Ising p-spin manuscript](pure-p-spin-total-p3.pdf) · [TeX](pure-p-spin-total-p3.tex) · [Table](pure-p-spin-total-p3-table.csv) | Separate computer-assisted proof draft for the zero-margin total count at every fixed integer p ≥ 3. |

## Reproduction

The [SK instructions](REPRODUCE-SK.txt) cover the main manuscript, extensions and phase diagram. Run its commands from this directory. The [pure p-spin instructions](p-spin-checks/REPRODUCE.txt) cover the signed-overlap certificates and floating-point data. The complete p-spin certificate replay can be run from here with `python3 p-spin-checks/replay.py`. Use Python with assertions enabled.

To regenerate the diagram, run `python3 energy-checks/phase_figure.py` with NumPy, SciPy and Matplotlib, then typeset `sk-stable-phase-diagram.tex` from this directory before typesetting the SK manuscript. The checked-in vector figure can also be used to typeset the main text directly.

[Review-round source diff](review-round-1.diff) · [Release checks](VERIFICATION.txt) · [File list and SHA-256 hashes](SHA256SUMS)
