"""Pressure, equilibrium states and phase transitions: the examples of Sections 4, 7, 8, 9 and 10 of [1].

[1] A. Thiam, The Convex-Analytic Structure of Topological Pressure, Variational Principles, Equilibrium States, and
    Phase Transitions in the Thermodynamic Formalism of Dynamical Systems, 2026. Part II of a series.

Run:  python pressure.py
"""

import numpy as np
from scipy.optimize import brentq
from scipy.special import erfc, gammaln, logsumexp, zeta
from mpmath import polylog

PHI = (1 + 5**0.5) / 2


# ------------------------------------------------------------- golden mean shift, potentials t 1_[0] (Section 8)
def eigenvalue(t):
    t = np.asarray(t, float)
    return (np.exp(t) + np.sqrt(np.exp(2 * t) + 4 * np.exp(t))) / 2


def pressure(t):
    return np.log(eigenvalue(t))


def mean(t):
    """a(t) = mu_t([0]), the first derivative of the pressure."""
    x = eigenvalue(t)
    return (x + 1) / (x + 2)


def variance(t):
    """Asymptotic variance of 1_[0], the second derivative of the pressure."""
    a = mean(t)
    return a * (1 - a) * (2 * a - 1)


def parameter(a):
    """The inverse function of `mean`."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.log((2 * a - 1) ** 2 / (a * (1 - a)))


def xlogx(u):
    u = np.asarray(u, float)
    return np.where(u > 0, u * np.log(np.where(u > 0, u, 1)), 0)


def entropy(a):
    """H(a): the largest entropy of an invariant measure with mu([0]) = a."""
    a = np.asarray(a, float)
    return xlogx(a) - xlogx(1 - a) - xlogx(2 * a - 1)


def relative_entropy(s, t):
    """Free energy defect of mu_t for the potential s 1_[0]: relative entropy per unit time of mu_t with respect to mu_s."""
    return pressure(s) - pressure(t) + (t - s) * mean(t)


# ------------------------------------------------------------- remainder of the linear approximation (Section 9.1)
def line(name, s):
    """P(phi + s psi) - P(phi), the mean of psi, and its asymptotic variance, in the three examples of Part I."""
    s = np.asarray(s, float)
    if name == "golden mean":
        return pressure(s) - pressure(0), float(mean(0)), float(variance(0))
    if name == "Bernoulli":
        return np.log(0.7 * np.exp(s) + 0.3), 0.7, 0.21
    e = np.e
    return np.log((e * np.cosh(s) + np.sqrt(e**2 * np.sinh(s) ** 2 + e**-2)) / (e + 1 / e)), 0.0, e**2


def remainder(name, s):
    p, m, _ = line(name, s)
    return p - s * m


# ------------------------------------------------------------- estimation of t from one orbit (Sections 10.1 and 10.2)
def choose(n, k):
    n, k = np.broadcast_arrays(np.asarray(n, float), np.asarray(k, float))
    out = np.full(n.shape, -np.inf)
    i = (k >= 0) & (k <= n) & (n >= 0)
    out[i] = gammaln(n[i] + 1) - gammaln(k[i] + 1) - gammaln(n[i] - k[i] + 1)
    return out


def word_classes(n):
    """Words of length n: number z of the symbols 0, first and last symbol, logarithm of the number of such words."""
    z = np.arange(n + 1)
    o = n - z
    return z, {(0, 0): choose(z - 1, o), (1, 0): choose(z - 1, o - 1), (0, 1): choose(z - 1, o - 1), (1, 1): choose(z - 1, o - 2)}


def log_measure(t, n, z, first, last):
    """log mu_t([w]) for a word w with z symbols 0."""
    x, a = eigenvalue(t), mean(t)
    stay, leave = t - np.log(x), t - 2 * np.log(x)            # transitions 0 -> 0 and 0 -> 1
    ones = n - z - first                                      # symbols 1 that come after a symbol 0
    steps = z - (1 - last)                                    # transitions that start at a symbol 0
    return np.log(a if first == 0 else 1 - a) + ones * leave + (steps - ones) * stay


def log_law(t, n):
    z, classes = word_classes(n)
    return z, logsumexp([c + log_measure(t, n, z, *k) for k, c in classes.items()], axis=0)


def error_probability(tau, n):
    """Exact probability, for t = 0, that the estimator of t is off by at least tau."""
    z, p = log_law(0.0, n)
    a = z / n
    with np.errstate(divide="ignore", invalid="ignore"):
        estimate = np.where(a <= 0.5, -np.inf, np.where(a >= 1, np.inf, parameter(a)))
    return np.exp(logsumexp(p[np.abs(estimate) >= tau]))


def error_bound(tau, n):
    """Sum of the two bounds of (68)."""
    r = lambda t: np.exp(t) / eigenvalue(t)
    return sum(max(r(0) / r(s), r(s) / r(0)) * np.exp(-n * relative_entropy(0.0, s)) for s in (tau, -tau))


def error_normal(tau, n):
    return erfc(tau * (n * variance(0.0) / 2) ** 0.5)


def test_exponent(n, s=0.0, t=1.0):
    """-(1/n) log of the smallest sum of the two error probabilities of a test between mu_s and mu_t."""
    z, classes = word_classes(n)
    low = [c + np.minimum(log_measure(s, n, z, *k), log_measure(t, n, z, *k)) for k, c in classes.items()]
    return -logsumexp(low) / n


def meeting_point(s=0.0, t=1.0):
    return brentq(lambda b: mean(b) - (pressure(t) - pressure(s)) / (t - s), s, t)


def posterior(n, t):
    """Posterior density on a grid t, uniform prior, for a word which begins and ends with 0 and has the frequency phi/sqrt(5) of 0."""
    z = round(n * PHI / 5**0.5)
    q = np.log(mean(t)) + t * (z - 1) - (n - 1) * pressure(t)
    d = np.exp(q - q.max())
    return d / np.trapezoid(d, t)


# ------------------------------------------------------------- phase transitions (Sections 4 and 7)
def two_copies(t):
    """Two disjoint copies of the full 2-shift, psi = x_0 on the first and 1 + x_0 on the second (Figure 4)."""
    return np.log1p(np.exp(t)) + np.maximum(t, 0)


def two_copies_entropy(a):
    h = lambda u: -xlogx(u) - xlogx(1 - u)
    return np.where(a < 0.5, h(np.minimum(a, 0.5)), np.where(a > 1.5, h(np.clip(a - 1, 0, 1)), np.log(2)))


def zero_temperature(b):
    """Full 3-shift, phi = 1 on the symbols 0 and 1, phi = 0 on 2: P(b phi) - b, the entropy, and the equilibrium state."""
    b = np.asarray(b, float)
    p = np.log(2 + np.exp(-b))
    return p, p + b / (2 * np.exp(b) + 1), np.exp(b) / (2 * np.exp(b) + 1)


def renewal(q, power):
    """t with pressure q for the renewal shift with f_n = n^-power / zeta(power) (Example 7.8)."""
    return -np.log(float(polylog(power, np.exp(-q)).real) / zeta(power))


def manneville(alpha, x, n):
    """Orbit of T(x) = x + x^(1 + alpha) mod 1 (Example 4.9)."""
    out = np.empty(n)
    for k in range(n):
        out[k] = x
        x = (x + x ** (1 + alpha)) % 1.0
    return out


# ------------------------------------------------------------- risk-sensitive average costs (Example 10.6)
def cost(g, c=0.0, p=0.1):
    """Risk-sensitive average cost of a regime with the cost c and the probability p of a failure; g = 0 is the mean."""
    g = np.asarray(g, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        A = np.exp(g * c) * (1 - p)
        v = np.log((A + np.sqrt(A**2 + 4 * p * np.exp(g * (c + 4)))) / 2) / g
    return np.where(g == 0, (c + 4 * p) / (1 + p), v)


def equal_costs(c=0.35, p=0.02):
    return brentq(lambda g: float(cost(g, c, p) - cost(g)), 0.01, 1)


def worst_law(g, c=0.0, p=0.1):
    """The Markov chain which attains the maximum in (74): probability of a failure, mean cost, relative entropy."""
    x = np.exp(g * float(cost(g, c, p)))
    q = np.exp(g * (c + 4)) * p / x**2
    return q, (c + 4 * q) / (1 + q), ((1 - q) * np.log((1 - q) / (1 - p)) + q * np.log(q / p)) / (1 + q)


if __name__ == "__main__":
    print("golden mean shift, potentials t 1_[0] (Table 1)\n    t   pressure     a(t)   variance    entropy")
    for t in (-2, -1, 0, 1, 2):
        print(f"  {t:3d}   {pressure(t):8.4f}   {mean(t):.4f}   {variance(t):.4f}     {entropy(mean(t)):.4f}")
    print("\ncoefficient of s^2 in the remainder (Table 2):", {k: round(line(k, 0.0)[2] / 2, 4) for k in ("golden mean", "Bernoulli", "Ising")})
    print("\nestimation of t = 0 (Table 3)\n   tau      n   exact      bound (68)   normal")
    for tau, n in ((0.5, 100), (0.5, 1000), (0.5, 10000), (0.25, 1000), (0.25, 10000)):
        print(f"  {tau:4.2f}  {n:5d}   {error_probability(tau, n):.3g}   {error_bound(tau, n):.3g}   {error_normal(tau, n):.3g}")
    b = meeting_point()
    print(f"\ntests between t = 0 and t = 1: b* = {b:.4f}, exponent {relative_entropy(0.0, b):.5f} = {relative_entropy(1.0, b):.5f}, n = 1000: {test_exponent(1000):.5f}, n = 10000: {test_exponent(10000):.5f}")
    print(f"renewal shift: slope at the corner {zeta(3) / zeta(2):.4f}")
    g = equal_costs()
    print(f"maintenance: mean costs {cost(0.0):.3f}, {cost(0.0, 0.35, 0.02):.3f}; equal costs at {g:.3f}; at 0.2: {cost(0.2):.3f}, {cost(0.2, 0.35, 0.02):.3f}; worst law {[round(v, 4) for v in worst_law(0.2)]}")
