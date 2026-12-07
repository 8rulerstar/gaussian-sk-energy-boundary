"""Floating-point evaluation of the spectrally restricted pair exponent of
Remark rem:deficit-power (Gaussian SK, balanced b-stable states).

Not a certificate: plain double precision with Gauss-Legendre quadrature and
Nelder-Mead/BFGS optimization.

Notation follows the manuscript.
  b = b_x - d, L = E_ann(b) - k d^3, mu = 2L, a = 2 - M, J_*(x) = ((2-x)^2-1)/4 + log(x)/2.
  K(c,a) = sup_{x>=1} [c a x - J_*(x)] is the Legendre form of the tangent bound
  of Lemma lem:spherical-cost.

One point (Proposition prop:cubic-deficit, at the self-consistent x_0):
  U = min_{xi,c>=0} log2 + K(c,2-mu) - xi mu
      + max_z{-z^2/2 + log E[1(h>=b) e^{xi h - c(h-mu)^2}]},  h ~ N(z,1).

Pair at overlap q, p = (1+q)/2, in the block decomposition of eq:spherical-pairs.
I is the internal row sum and C the cross row sum, so h(x) = I+C and h(y) = I-C.
The block means are M1 (agreeing block, direction x+y) and M2 (disagreeing
block, direction x-y), with p M1 + (1-p) M2 = mu and M1 = mu + t q.
  P = max_t min_{xi_k, c_k>=0} log2 + H(p) + sum_k K(c_k, 2-M_k) - xi1 M1 - xi2 M2 + G+ + G-,
  G+ = max_z{-z^2/2 + p log E[1(I>=b+|C|) e^{(xi1/p)I - (c1/p)(I-M1)^2 - (c2/(1-p))C^2}]},
with I ~ N(z,p) and C ~ N(0,1-p). G- is G+ with p <-> 1-p and 1 <-> 2.
The two spectral costs are added, as in the Remark. By Lemma lem:two-direction
this is an upper bound for the restricted pair count.

Modes (each prints one line per point):
  python3 deficit_pair.py roots                  spherical root k(d) for d=.02,.01,.005,.0025
  python3 deficit_pair.py scan   D Q1,Q2,...     restricted excess P(q)-2U
  python3 deficit_pair.py frozen D Q             spectral multipliers held at c1=c2=c (the one-point value)
  python3 deficit_pair.py gated  D Q             each configuration's field variance gated to the one-point optimum
  python3 deficit_pair.py landau                 quartic-coefficient ingredients at the crossing (d=0)
D must be one of .02, .01, .005, .0025. The energy is L = E_ann - k d^3 with
k = 10.3, 12.6, 13.7, 14.4, slightly below the spherical root (U > 0).
Run time is about 1-3 minutes per point; landau takes 10-15 minutes.

Reference values (the outputs these modes print):
  roots : k = 9.954, 12.142, 13.479, 14.220
  scan .01  .09 : 1.486e-6     scan .005 .04 : 6.77e-8     scan .0025 .02 : 3.71e-9
  scan .01  .02 : excess/q^4 = .0355   scan .0025 .01 : .0285
  frozen .01 .02: 5.39e-6 (about 1.35 d q^2)
  gated .01 .1  : 1.314e-6 (ungated 1.345e-6)
  landau: c_fix = -.1873, ell = -.3533, kappa = .5953,
          c_fix + ell^2/(4 kappa) = -.1348,  c_fix + V^4/4 + (ell-V^2)^2/(4 kappa) = .0261
"""
import sys
import numpy as np
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.special import log_ndtr, ndtr

B_X, E_X = 0.28609368628, 0.71872846606
V_X = 2 - 2 * E_X
LOG2 = np.log(2.0)
K_ENERGY = {0.02: 10.3, 0.01: 12.6, 0.005: 13.7, 0.0025: 14.4}
GL_X, GL_W = np.polynomial.legendre.leggauss(400)
NM = dict(xatol=1e-11, fatol=1e-17, maxiter=10000)


def J_star(x):
    return ((2 - x) ** 2 - 1) / 4 + np.log(x) / 2


def K(c, a):
    if c <= 0:
        return 0.0
    ca = c * a
    x = 1 + ca + np.sqrt(ca * ca + 2 * ca)
    return ca * x - J_star(x)


def entropy(p):
    return -p * np.log(p) - (1 - p) * np.log(1 - p)


def log_block(z, w, v, alpha, beta, M, gamma, b):
    """log E[1(I>=b+|C|) e^{alpha I - beta (I-M)^2 - gamma C^2}], I~N(z,w), C~N(0,v) (v=0: no C)."""
    prec = 1 / w + 2 * beta
    if prec <= 0 or (v > 0 and 1 + 2 * gamma * v <= 0):
        return np.inf
    mean = (z / w + alpha + 2 * beta * M) / prec
    sd = 1 / np.sqrt(prec)
    lo, hi = b, max(b, mean) + 16 * sd + 1.0
    edges = sorted({e for e in (lo, min(hi, max(lo + 1e-9, mean - 8 * sd)),
                                min(hi, max(lo + 1e-9, mean + 8 * sd)), hi) if lo <= e <= hi})
    parts = []
    for a0, a1 in zip(edges[:-1], edges[1:]):
        if a1 <= a0:
            continue
        I = 0.5 * (a1 - a0) * GL_X + 0.5 * (a1 + a0)
        f = (-(I - z) ** 2 / (2 * w) - 0.5 * np.log(2 * np.pi * w) + alpha * I - beta * (I - M) ** 2
             + np.log(0.5 * (a1 - a0) * GL_W))
        if v > 0:
            k = np.sqrt((1 + 2 * gamma * v) / v)
            u = (I - b) * k
            f = f - 0.5 * np.log(1 + 2 * gamma * v) + np.where(
                u > 1e-3, np.log1p(-2 * np.exp(log_ndtr(-u))), np.log(np.maximum(2 * ndtr(u) - 1, 1e-300)))
        parts.append(f)
    f = np.concatenate(parts)
    m = f.max()
    return m + np.log(np.exp(f - m).sum())


def G(w, v, alpha, beta, M, gamma, b, nu=0.0, mu=0.0):
    """max_z {-z^2/2 + w log E[...]}; nu adds the row weight -nu[(I-mu)^2 + C^2]."""
    if nu != 0.0:
        B = beta + nu
        if B == 0:
            return np.inf
        Mc, const = (beta * M + nu * mu) / B, -(beta * nu / B) * (M - mu) ** 2
        beta, M, gamma = B, Mc, gamma + nu
    else:
        const = 0.0
    r = minimize_scalar(lambda z: -(-z * z / 2 + w * (log_block(z, w, v, alpha, beta, M, gamma, b) + const)),
                        bracket=(-1.0, 1.0), tol=1e-12)
    return -r.fun


def sigma(M, b):
    """Unrestricted gated first-moment exponent at field mean M."""
    return minimize_scalar(lambda xi: LOG2 - xi * M + G(1.0, 0.0, xi, 0.0, M, 0.0, b),
                           bracket=(0.2, 0.8), tol=1e-12).fun


def U_one_point(mu, b):
    f = lambda z: LOG2 + K(np.exp(z[1]), 2 - mu) - z[0] * mu + G(1.0, 0.0, z[0], np.exp(z[1]), mu, 0.0, b)
    r = minimize(f, np.array([0.5, np.log(1e-4)]), method="Nelder-Mead", options=NM)
    return r.fun, r.x


def setting(d):
    b = B_X - d
    e_ann = brentq(lambda E: sigma(2 * E, b), 0.70, 0.76, xtol=1e-15)
    L = e_ann - K_ENERGY[d] * d ** 3
    u, x = U_one_point(2 * L, b)
    return b, 2 * L, u, x


def pair_value(z, q, M1, M2, b, mode, c_fixed=None, nu_rs=None):
    p = (1 + q) / 2
    if mode == "frozen":
        xi1, xi2 = z
        c1 = c2 = c_fixed
        nu = 0.0
    else:
        xi1, xi2, l1, l2 = z[:4]
        if l1 > 2 or l2 > 2:
            return 1e3
        c1, c2 = np.exp(l1), np.exp(l2)
        nu = z[4] if mode == "gated" else 0.0
        if nu < -0.2:
            return 1e3
    mu = p * M1 + (1 - p) * M2
    gp = G(p, 1 - p, xi1 / p, c1 / p, M1, c2 / (1 - p), b, nu, mu)
    gm = G(1 - p, p, xi2 / (1 - p), c2 / (1 - p), M2, c1 / p, b, nu, mu)
    val = LOG2 + entropy(p) + K(c1, 2 - M1) + K(c2, 2 - M2) - xi1 * M1 - xi2 * M2 + gp + gm
    if mode == "gated":
        val += nu * nu_rs
    return val


def restricted_pair(q, b, mu, x1, mode="scan"):
    """max over the block-mean split t of the inner minimum; returns (value, t, params)."""
    p = (1 + q) / 2
    c = np.exp(x1[1])
    if mode == "frozen":
        st = np.array([x1[0], x1[0]])
    else:
        st = np.array([x1[0], x1[0], x1[1], x1[1]] + ([0.0] if mode == "gated" else []))
    a = 2 - mu
    ca = c * a
    rs = a * (1 + ca + np.sqrt(ca * ca + 2 * ca))      # one-point optimal field variance R*
    state = {"z": st}

    def inner(t):
        M1 = mu + t * q
        M2 = (mu - p * M1) / (1 - p)
        f = lambda z: pair_value(z, q, M1, M2, b, mode, c, rs)
        r = minimize(f, state["z"], method="Nelder-Mead", options=NM)
        if not r.success:
            print(f"warning: inner minimization at t={t:.5f}: {r.message}", file=sys.stderr)
        if mode == "gated":
            r2 = minimize(f, r.x, method="BFGS", options=dict(gtol=1e-11, eps=1e-7))
            if r2.fun < r.fun:
                r = r2
        state["z"] = r.x
        return r.fun

    t0 = 0.55 - 0.55 * q
    try:
        r = minimize_scalar(lambda t: -inner(t), bracket=(t0 - 0.02, t0, t0 + 0.02), tol=1e-8)
    except ValueError:
        # the maximizer lies outside the default bracket (e.g. frozen mode, t near .57 at q=.02)
        r = minimize_scalar(lambda t: -inner(t), bounds=(t0 - 0.1, t0 + 0.1), method="bounded",
                            options=dict(xatol=1e-8))
        if min(r.x - t0 + 0.1, t0 + 0.1 - r.x) < 1e-4:
            print(f"warning: t={r.x:.5f} at the edge of the search interval", file=sys.stderr)
    return -r.fun, r.x, state["z"]


def lagrange_pair(q, eta, b, mu):
    """max_u Sigma_pair(q; 1+eta+u, 1+eta-u) without spectral cost: common multiplier c_k a_k = lam."""
    p = (1 + q) / 2
    state = {"z": np.array([0.345, 0.333, 0.0])}

    def inner(t):
        M1 = mu + t * q
        M2 = (mu - p * M1) / (1 - p)
        a1, a2 = 2 - M1, 2 - M2

        def f(z):
            xi1, xi2, lam = z
            c1, c2 = lam / a1, lam / a2
            gp = G(p, 1 - p, xi1 / p, c1 / p, M1, c2 / (1 - p), b)
            gm = G(1 - p, p, xi2 / (1 - p), c2 / (1 - p), M2, c1 / p, b)
            return LOG2 + entropy(p) + lam * 2 * (1 + eta) - xi1 * M1 - xi2 * M2 + gp + gm
        r = minimize(f, state["z"], method="Nelder-Mead", options=NM)
        state["z"] = r.x
        return r.fun
    r = minimize_scalar(lambda t: -inner(t), bracket=(0.45, 0.55, 0.65), tol=1e-7)
    return -r.fun


def sigma_var(x, b, mu):
    """Gated first-moment exponent at field variance ratio x = R/(2-mu)."""
    a = 2 - mu
    f = lambda z: LOG2 + z[1] * a * x - z[0] * mu + G(1.0, 0.0, z[0], z[1], mu, 0.0, b)
    return minimize(f, np.array([0.34, 0.0]), method="Nelder-Mead", options=NM).fun


def _landau_job(args):
    q, eta = args
    return (q, eta, lagrange_pair(q, eta, B_X, 2 * E_X))


def main():
    mode = sys.argv[1]
    if mode == "roots":
        for d in (0.02, 0.01, 0.005, 0.0025):
            b = B_X - d
            e_ann = brentq(lambda E: sigma(2 * E, b), 0.70, 0.76, xtol=1e-15)
            k = brentq(lambda k: U_one_point(2 * (e_ann - k * d ** 3), b)[0], 5, 25, xtol=1e-6)
            print(f"d={d} E_ann={e_ann:.12f} root k={k:.4f}", flush=True)
    elif mode in ("scan", "frozen", "gated"):
        d = float(sys.argv[2])
        b, mu, u, x1 = setting(d)
        for q in (float(s) for s in sys.argv[3].split(",")):
            v, t, z = restricted_pair(q, b, mu, x1, mode)
            print(f"{mode} d={d} q={q} excess={v - 2 * u:.4e} excess/q^4={(v - 2 * u) / q ** 4:.4f} t={t:.5f}",
                  flush=True)
    elif mode == "landau":
        from multiprocessing import Pool
        mu = 2 * E_X
        sv = {eta: sigma_var(1 + eta, B_X, mu) for eta in (-0.02, 0.0, 0.02)}
        kappa = -(sv[-0.02] + sv[0.02] - 2 * sv[0.0]) / 0.02 ** 2   # Phi(0,eta) = 2 Sigma_var = -kappa eta^2
        jobs = [(q, e) for q in (0.02, 0.04) for e in (-0.02, 0.0, 0.02)]
        with Pool(len(jobs)) as pool:
            res = {(q, e): v for q, e, v in pool.map(_landau_job, jobs)}
        c_fix = np.mean([(res[(q, 0.0)] - 2 * sv[0.0]) / q ** 4 for q in (0.02, 0.04)])
        ells = []
        for q in (0.02, 0.04):
            a_m = (res[(q, -0.02)] - 2 * sv[-0.02]) / q ** 2 - c_fix * q ** 2
            a_p = (res[(q, 0.02)] - 2 * sv[0.02]) / q ** 2 - c_fix * q ** 2
            ells.append((a_p - a_m) / 0.04)
        ell = float(np.mean(ells))
        V2 = V_X ** 2
        print(f"c_fix={c_fix:.4f} ell={ell:.4f} (q=.02,.04: {ells[0]:.4f},{ells[1]:.4f}) kappa={kappa:.4f}")
        print(f"unrestricted c4 = c_fix + ell^2/(4 kappa) = {c_fix + ell ** 2 / (4 * kappa):.4f}")
        print(f"restricted   c4 = c_fix + V^4/4 + (ell-V^2)^2/(4 kappa) = "
              f"{c_fix + V2 ** 2 / 4 + (ell - V2) ** 2 / (4 * kappa):.4f}")
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
