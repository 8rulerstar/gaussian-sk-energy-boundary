# Cubic majority-stable spin counts, revision 2

[Proof] The article counts all majority-stable spin orientations on a uniform labelled simple cubic graph for both signs. Its limiting exponential rate is $\tfrac12\log(8/5)$. This package includes all mathematical inputs used for the cubic count.

## Reproduction

[Interval certificate] Use Python 3.10 or later. Install the Python dependency in an environment of your choice, then run the two checks. A full replay reproduces the two global covers, the exact local determinant, and the mathematical assertions rejected by six isolated changes.

    python3 -m pip install sympy
    python3 -B replay.py
    shasum -a 256 -c SHA256SUMS

[Proof] The launcher reads the source tree and copies the verifiers to a writable temporary directory. Both a read-only package root and read-only files under `checks/` are supported. Set `TMPDIR` to an existing writable directory outside the read-only tree, or use the system temporary directory. The separate read-only replay can be run as follows.

    python3 -B readonly_check.py

[Proof] The manuscript uses standard TeX fonts throughout and does not require an operating-system font. To typeset a copy, run `tectonic cubic.tex` in a writable directory. English evidence labels identify proofs, interval certificates and numerical evaluations.

## Inputs and expected failures

| File | Role |
|---|---|
| `cubic.tex`, `cubic.pdf` | Current manuscript and typeset copy |
| `checks/one_spin.py`, `checks/interval_normal.py`, `checks/LICENSE` | One-spin profile on the full magnetization interval and licensed interval primitives |
| `checks/contracts.py` | Common radius $1/1024$ and expected local leaf counts of 8 for F and 3 for AF |
| `checks/four_core.py`, `checks/local_box.py` | Reduced global cover and enclosing Jacobian on its central box |
| `checks/sixteen.py` | Independent direct cover of sixteen message coordinates |
| `checks/lattice.py` | Rational Hessian, lattice index, and cycle budget |
| `mutation_check.py`, `replay.py`, `readonly_check.py` | Isolated modified runs, baseline replay, and immutable-input test |
| `replay.log`, `readonly.log` | Output from the two execution environments |
| `revision.diff`, `REPORT.md`, `SHA256SUMS` | Text changes relative to the earlier cubic package, revision notes and checksums |

[Interval certificate] The global check asserts the number of leaves passed to the local check and tests containment in its certified box. The radius used by each verifier is also required to equal the shared value. `mutation_check.py` starts each altered run from pristine sources. It accepts a failure only when the process exits with the assertion specified for that mathematical change. Syntax, import, staging, runtime, or unrelated assertion failures make the replay fail.

[Proof] The reference programs use documented SymPy rational arithmetic. The stored PDF uses plain TeX text fonts. No source archive, file, or interpreter path outside this directory is needed for either proof replay beyond the stated Python dependencies.
