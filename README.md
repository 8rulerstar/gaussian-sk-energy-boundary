# The first-moment energy boundary for stable bisections in the Gaussian SK model

Jang Byungkun (장병근)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24935758.svg)](https://doi.org/10.5281/zenodo.24935758)

[Read the manuscript (PDF)](gaussian-sk-energy-boundary.pdf) · [Run the certificate](#run-the-certificate) · [View the reference output](verification.txt)

How large can the energy of a stable bisection be in the Gaussian Sherrington–Kirkpatrick (SK) spin glass? This research draft studies configurations with equally many positive and negative spins. A configuration is $b$-stable if every local field is at least $b$. This tests every single-spin flip in the full hypercube, including flips that break the balance. The repository contains the manuscript and the Python interval arithmetic certificates used in its computer-assisted proof.

**v0.3.0 addition:** [stable-counts/](stable-counts/README.md) contains separate proof drafts on the typical number of one-spin-flip stable states (Gaussian SK full cube, Bernoulli couplings, pure Ising p-spin). They await external review, and no claim of priority is made.

**v0.4.0 addition:** [cubic-counts/](cubic-counts/README.md) contains a separate proof draft on the typical number of majority-stable spin configurations on uniform random cubic graphs (ferromagnetic and antiferromagnetic), with limiting rate (1/2)log(8/5) and interval certificates. It awaits external review, and no claim of priority is made.

## Main result

The expected number of stable bisections gives an asymptotic upper bound on their maximum energy per spin. Let $h_*\simeq0.35131831$ be the threshold for existence of a stable bisection. For each fixed $0\le b<h_*$, the maximum converges in probability to the first-moment upper bound precisely when $b\ge b_\times$, where $b_\times\simeq0.28609368628$. Below $b_\times$, the maximum stays a positive distance below that bound with high probability. For small fixed $d=b_\times-b>0$, its deficit from the bound lies between $15.01470\,d^3$ and $6.809258\,d^2$ with high probability. The exact power remains open. In a floating-point model the second moment restricted to the no-outlier event is marginal at zero overlap with a small positive excess, so that route alone does not give $d^3$, but its behaviour is consistent with the lower-bound constant being exact (Remark 7.11; an earlier version of that remark reported a spurious positive curvature).

The same scalar, $2e+V_b(e)-2$, controls two phenomena at a positive energy saddle. Its sign determines whether a spectral outlier appears in the tilted matrix and gives the sign of the zero-overlap curvature of the exact exponential rate of the expected pair count. Here $V_b(e)$ is the tilted local-field variance. The pair rate applies when both states have energy in a window about $e$, with the window shrinking after the large-system limit.

- **Expected pairs on the annealed edge.** Just below $b_\times$, two overlaps maximize the pair rate. Their magnitudes grow as a positive constant times $\sqrt{b_\times-b}$. At each such fixed margin, a typical matrix has no stable states near that edge.
- **Highest-energy states on a typical matrix.** Let the margin tend to $b_\times$ from either side as the number of spins grows. Among the top $\exp(o(n))$ states, counting a state and its global reversal once, even the most similar pair agrees on only $1/2+o(1)$ of the spins after choosing its sign. Their energies converge uniformly to the crossing energy. At a fixed small distance $d$ below the crossing, the maximum absolute overlap among these classes is at most $K\sqrt d$ with high probability.
- **Counts and overlaps below the crossing.** For every $0\le b<b_\times$, the spectral curve $2L+V_b(L)=2$ gives a local transition in the lower endpoint $L$ of an energy window. At and just below the curve, the typical count has its expected exponent, and two uniform states have overlap tending to zero. Just above it, where $D=2L+V_b(L)-2>0$, the typical count has a strict deficit. A resolvent estimate and a quadratic local-field tilt place the deficit between $c D^3$ and $C D^2$, up to arbitrarily small fixed errors, when $\Sigma_b(L)-C D^2>0$. In that regime pairs with absolute overlap at least $K\sqrt D$ form an exponentially small fraction.
- **Zero overlap throughout the band.** For every $b_\times\le b<h_*$ and every energy $e$ with $\Sigma_b(e)\ge0$, the exact pair rate satisfies $\mathcal R_b(q,e)<\mathcal R_b(0,e)$ for all $0<|q|<1$. Hence the typical count equals its first-moment exponent, and two uniform states have overlap tending to zero, in every interior energy window of the band, not only near its upper end. In the consistent normalization this identifies the correlation threshold $h_{\rm cor}$ of Dandi, Gamarnik, and Zdeborová with $b_\times$, and proves their Assumption 1 for Gaussian couplings with interval arithmetic in that normalization (Minzer, Sah and Sawhney had already verified it with interval arithmetic, see the next item).
- **The assumptions of Dandi, Gamarnik, and Zdeborová.** In the consistent normalization their Assumptions 1, 2 and 3 hold. Assumption 3 needs the lower edge of the band for $-0.1\le b\le b_\times$, which is certified separately. Their sparse- and dense-graph Theorems 1 to 6 then hold without these assumptions, with correlation threshold $b_\times$, provided their second-moment rate is the consistent one: the scaling $2h/\sqrt{1\pm\omega}$ of their printed Eq. (2.6) also appears in the function $\mathcal K_2$ of their Eq. (B.38) (their Eq. (B.36) still has the consistent $\sqrt2\,h$), while their one-point formulas and numerical values agree with the consistent normalization. Their sparse-graph derivation has not been rechecked here. Their Appendix D already checks the three assumptions numerically (mpmath certificates), and reports that Minzer, Sah and Sawhney verified Assumption 1 with interval arithmetic; the contribution here is an interval-arithmetic proof of Assumptions 2 and 3 in the consistent normalization and the extension of Assumption 1 to the whole band.
- **Why the criterion is spectral.** After reweighting by one configuration, the matrix is a GOE bordered in one direction, and $2e+V_b(e)>2$ is exactly its BBP threshold: with the effective spike $\theta$, $\theta+(1-V)/\theta=2e$ (real when $e^2\ge1-V$), the zero-overlap curvature equals $V(\theta^2-1)(\theta^2-(1-V)^2)/((2-V)\theta^2)$. Without the stability constraint ($V=1$) this is $\theta^2-1$, the small-overlap exponent of the spiked Wigner second moment. A formal planted computation splits the curvature into entropy, bordering gain and field-constraint terms; it is an explanation, not a proof.
- **Any local field constraint.** For a constraint $h_i\in\mathcal S$ on the fields of the SK matrix whose tilted one-point problem has a unique nondegenerate optimal shift (variance $V<2$), the zero-overlap curvature of the reduced pair exponent is $V(m^2-(2-V)^2)/(2-V)$, with $m,V$ the mean and variance of the tilted field law, and its sign is the outlier test $|m|+V>2$ of the reweighted matrix. Without a constraint this is the SK critical temperature $2\lambda=1$. The reduced exponent is proved to be the true one for every interval $\mathcal S$; for nonconvex constraints this is open. For unconstrained configurations the coincidence of the second-moment and spectral thresholds is the known spiked Wigner contiguity result; at $b=0$ the zero of the curvature is the energy $\approx0.672$ that Bray and Moore reported as the onset of correlation and that Dandi, Gamarnik and Zdeborová recover as $E_{\rm cor}(0)$, and Du, Gong, Huang and Li (arXiv:2610.31736) observe a BBP-type transition at criticality for symmetric perceptron models. The new part is the closed form for the symmetric Gaussian matrix under a field constraint and its proof for every margin and every interval constraint.
- **Mixed $p$-spin couplings.** For a mixed Ising $p$-spin Hamiltonian the energy-resolved first moment is proved, and the zero-overlap curvature of a reduced pair exponent depends only on the $2$-spin weight $\xi''(0)/2$; for pure $p\ge3$ it is $-1$ at every energy. For every $\xi$ other than pure 2-spin, $\xi''(0)=0$ included, the reduced exponent is the true pair exponent near zero overlap (an imaginary-shift representation of the indefinite common modes for $\xi''(0)>0$, and a Woodbury and Brascamp–Lieb argument that also covers $\xi''(0)=0$), provided the infimum over the tilt is attained; hence pure $p\ge3$ models have no local transition. The crossing values for mixtures are floating-point only.
- **Below the crossing, universality and algorithms (heuristic or numerical).** A replica Landau argument predicts that the deficit below $b_\times$ is of order $d^3$. The triangle coefficient of the three-replica reduced exponent is proved to equal $V^3$ exactly at the crossing (closed form, checked symbolically by `supplementary/triangle_c3.py` with SymPy and by two independent numerical evaluations), which makes the replica constant equal to the proven lower-bound constant $\kappa^3/(12\lambda_\times V_\times^3)=15.0147\ldots$. This is stated as a conjecture: the replica-symmetric continuation is not proved. The conjecture is reduced to a single hypothesis, existence with positive probability at energies where the optimized (self-consistent) spherical exponent exceeds $\epsilon d^3$ (the superconcentration lemma amplifies it); free-energy lower bounds at unfrozen tilts would need accuracy $o(d^6)$. A floating-point one-step RSB evaluation gives predicted maxima between the proven bounds for $b\ge0.1$ and is unreliable for $b\le0.05$. The annealed exponents are expected to be universal for non-Gaussian couplings (not proved), and a configuration-model first moment for sparse graphs approaches the Gaussian one. By Huang and Sellke's hardness theorem and a local-search experiment, algorithms reach margin near $0$, so $b_\times$ and $h_*$ are structural, not algorithmic, thresholds.
- **Glauber dynamics.** At inverse temperature $\beta\ge30$, single-site heat-bath dynamics on the full cube has at least $\lfloor\exp(.0128n)\rfloor$ eigenvalues of $I-P_\beta$ below $\exp(-.00008n)$ with high probability. The disjoint neighborhoods used in the proof have centers with energies in $(.686,.687)$.
- **Comparison with prior work.** The manuscript derives the change of variables to Dandi, Gamarnik, and Zdeborová's v2 pair formula. With their printed coefficients, the supremum in Eq. (2.13) equals $h^\star$. Section 4.1 reports a numerical estimate near $0.2860$ and uses a different one-point formula. Their numerical values $h^\star\approx0.3513$, $E_{\min}(0)\approx-0.7907$, $E_{\rm cor}(0)\approx-0.6721$ and $h_{\rm cor}\approx0.2860$ agree with $h_*$, the annealed edge, the spectral curve at $b=0$ and $b_\times$ in the normalization of their Eqs. (2.4) and (4.1). The printed Eq. (2.6) agrees with that normalization after replacing $2h$ by $\sqrt2\,h$ and $3\log2$ by the $2\log2$ of their Eq. (C.29); as printed, the crossing would lie near $0.2583$. In the consistent normalization the supremum in Eq. (2.13) equals $b_\times$ (see the previous item). [DGZ v2, Sections 2 and 4](https://arxiv.org/html/2305.03591v2#S2)

For each fixed $0\le b<b_\times$, windows sufficiently close below the crossing energy $E_\times\simeq0.71872846606$ contain exponentially many stable configurations with high probability, with typical exponent strictly below the expected exponent. At $b=.02$, the certified local transition energy lies between $.67524638854$ and $.67524638856$. Two explicit windows at this margin illustrate the energy dependence.

| Energy window | Count and overlap on a typical matrix |
| --- | --- |
| $(L,.670)$, with $L=F_{.02}'(.40)/2$ in $(.66959,.66960)$ | The count exponent equals $\Sigma_{.02}(L)>.12218677$. Two uniform states agree on a fraction tending to $1/2$. |
| $(.686,.687)$ | With high probability, the normalized log count lies between $.10780257$ and $.108488548$. The expected count has exponent $.1085070976\ldots$. Pairs agreeing on at least $66.85\%$ of spins after choosing the better of the two global signs form an exponentially small fraction. |

In the second window, impose the additional condition $n^{-1}\sum_i(h_i-1.372)^2\le .628$. The resulting population has exact limiting count exponent $.10780257219\ldots$, and two uniformly sampled states agree on a fraction tending to $1/2$. In the full population, almost every state has at least $\exp(.0095n)$ distinct spin-reversal classes agreeing with it on at least $64\%$ of the spins after choosing the sign. The exact typical count exponent and the limiting overlap of two uniform states in this window remain open.

The maximum-energy and single-configuration counting results for $0\le b<h_*$ extend to the full cube for even $n$. The exact upper energy below the crossing remains open on the balanced slice. On the full cube at $b=0$, a global maximizer is stable, so the limiting upper energy is the Parisi ground-state value.

The manuscript describes the use of OpenAI Codex and Claude Code in developing and revising this work.

## Run the certificate

From the repository root or extracted source directory, use ordinary Python with assertions enabled.

~~~text
python -B -E -S certificates/verify.py
~~~

On systems where `python` is not on the path, such as a default macOS install, use `python3` in its place.

The command uses the Python standard library and reads no external data. The band stage runs its intermediate boxes in parallel with the standard `multiprocessing` module; set `CERT_WORKERS` to choose the number of processes (default: all cores). On a 12-core machine the two band stages took about 31 minutes. It was tested with Python 3.12. The options ignore Python environment settings and skip the loading of site packages. The last line should be `ALL CERTIFICATES PASSED`. The file `verification.txt` records a reference run, including the interval or rectangle attaining the least negative bound in each overlap check. Timing depends on the machine.

| Check | File | Reference result |
| --- | --- | --- |
| Scalar crossing, endpoint, and upper-saddle pair bounds | `certificates/frontier.py` | 43 central intervals and 685 intermediate rectangles |
| Positive-complexity window, scalar spectral quantities, and DGZ comparison | `certificates/spectral_numbers.py` | Positive annealed exponent and spectral slack in the specified window, plus both DGZ bounds |
| Explicit counting windows and Glauber barriers | `certificates/positive_example.py` | 3 central boxes and 68 intermediate intervals at the stronger margin, 261 and 76 at $b=.02$, plus the stronger-margin check at $b=.0885$ and the entropy bounds |
| Spectral transition for all nonnegative margins below the crossing | `certificates/spectral_curve.py` | 93 central intervals and 399 intermediate rectangles |
| Quadratic field tilt in the strict-gap window | `certificates/variance_witness.py` | Critical field-spread exponent $.10780257219\ldots$ with 15 central and 131 intermediate intervals, plus the quadratic edge coefficient |
| Unweighted pair tails | `certificates/overlap_tail.py` | 73 intervals covering $.3821\le \lvert q\rvert\le.99$, then a Hamming-ball bound |
| Spectrally restricted pair counts | `certificates/spherical_pairs.py` | 210 cells for $.337\le\lvert q\rvert\le.3823$, including both tails of the majority-block mean |
| Pair rates throughout the band for $b_\times\le b<h_*$ | `certificates/global_band.py` | Coordinate range, central series on $(t,\sigma)$ boxes, intermediate $(t,\sigma,q)$ boxes up to $q=.9998$, endpoint bound for $\beta\le10^{-4}$ |
| Lower band edge for $-0.1\le b\le b_\times$ | `certificates/dgz_lower_edge.py` | Curve endpoints, central series with per-interval disk constants, intermediate boxes up to $q=.9998$, endpoint bound |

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
