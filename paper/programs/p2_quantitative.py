#!/usr/bin/env python3
"""Numerical checks for Part II, Sections 7, 9 and 10.

1. Table 2 (remainder of the linear approximation) and the constants of
   Theorems 3.17, 9.1 and 9.4 in the three examples of Part I, theta = 1/2.
2. The identity R_phi(psi) = relative entropy per unit time (Theorem 9.1(a),(b))
   for random potentials of two coordinates on random subshifts.
3. The lower bound of Theorem 9.4 for the golden mean shift with exact data.
4. The renewal shift of Example 7.8.
5. Table 3 (estimation of the parameter) by exact computation.
6. Example 10.6 (maintenance of a machine).

Requires numpy and mpmath.  Every check prints the computed values and ends
with an assertion."""
import math
import numpy as np
import mpmath as mp

mp.mp.dps = 40
gold = (1 + mp.sqrt(5)) / 2


# ---------------------------------------------------------------- constants of Part I, Remark 2.3
def constants(N, MA, v0, b=0, V=0, theta=mp.mpf(1) / 2):
    a = 2 * (1 + b) / (1 - theta)
    B = b / (1 - theta)
    D = mp.mpf(N) ** (MA - 1) * mp.e ** (MA * v0 + theta * a)
    Delta = 2 * mp.log(D) + 2 * mp.log((3 + theta) / (1 - theta))
    kappa = mp.tanh(Delta / 4)
    C0 = 10 * D * Delta * mp.e ** Delta
    E = 2 + B * mp.e ** B
    Cstar = 8 * D ** 2 * E * C0
    Ccor = 2 * C0 * D ** 2 * E
    K = Ccor * MA / (1 - kappa)
    gstar = mp.sqrt(max(theta, kappa ** (mp.mpf(1) / MA)))
    eps = mp.log(1 + (1 - gstar) / (6 * Cstar * D ** 2 * (3 + B * mp.e ** B)))
    Km = 1 + 2 * (1 + 1 / theta) * D ** 4 * E ** 2 * Cstar * gstar / (1 - gstar)
    C1 = 1 / (D * N ** MA) * mp.e ** (-2 * V - 2 * MA * v0)
    return dict(D=D, K=K, eps=eps, Km=Km, C1=C1)


examples = {
    "golden mean": (constants(2, 2, 0), 4, gold / mp.sqrt(5), 1 / (5 * mp.sqrt(5))),
    "Bernoulli": (constants(2, 1, mp.log(mp.mpf(7) / 3)), 4, mp.mpf(1), mp.mpf(21) / 100),
    "Ising type": (constants(2, 1, 2), 9, 2 / (1 - mp.tanh(1)), (1 + mp.tanh(1)) / (1 - mp.tanh(1))),
}
print("1. Table 2")
for name, (c, norm2, osc, xi2) in examples.items():
    row = [2 * mp.log(mp.mpf(4) / 3) / c["eps"] ** 2, mp.mpf(1) / 2 + c["K"]]
    print("  %-12s constants %s %s; times norm^2 %s %s; osc^2/8 %s; exact %s" % (
        name, mp.nstr(row[0], 3), mp.nstr(row[1], 3), mp.nstr(row[0] * norm2, 3),
        mp.nstr(row[1] * norm2, 3), mp.nstr(osc ** 2 / 8, 4), mp.nstr(xi2 / 2, 4)))
    assert xi2 / 2 <= osc ** 2 / 8 <= row[1] * norm2 <= row[0] * norm2


# ---------------------------------------------------------------- Markov tools
def perron(T):
    w, v = np.linalg.eig(T)
    i = int(np.argmax(w.real))
    r = np.abs(v[:, i].real)
    w2, u = np.linalg.eig(T.T)
    j = int(np.argmax(w2.real))
    l = np.abs(u[:, j].real)
    return w[i].real, r, l / (l @ r)


def gibbs(T):
    lam, r, l = perron(T)
    Pi = T * r[None, :] / (lam * r[:, None])
    return math.log(lam), Pi, l * r


print("2. The remainder as a relative entropy")
rng = np.random.default_rng(7)
for trial in range(200):
    n = int(rng.integers(2, 6))
    while True:
        A = (rng.random((n, n)) < 0.7).astype(float)
        if np.all(np.linalg.matrix_power(A, n * n) > 0):
            break
    phi, psi = rng.normal(size=(n, n)), rng.normal(size=(n, n))
    P0, Pi0, pi0 = gibbs(A * np.exp(phi))
    P1, Pi1, pi1 = gibbs(A * np.exp(phi + psi))
    mean = float(np.sum(pi0[:, None] * Pi0 * psi))
    R = P1 - P0 - mean
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = np.where(A > 0, pi0[:, None] * Pi0 * np.log(np.where(A > 0, Pi0 / np.where(A > 0, Pi1, 1), 1)), 0).sum()
    assert abs(R - rel) < 1e-9 and R > -1e-12
print("  200 random cases: difference below 1e-9")

print("3. Theorem 9.4 for the golden mean shift, phi = 0, psi = 1_[0]")
c = examples["golden mean"][0]
d = mp.log(gold) / mp.log(2)
cphi = c["C1"] / 4 * (mp.mpf(1) / 2 / (2 * c["Km"])) ** d
s, lip = 1 / mp.sqrt(5), gold / mp.sqrt(5)
low = s ** 2 / 4 / mp.sqrt(5) * (s / 2 / (2 * lip)) ** d
print("  d(0) = %s, c_0 = %s, bound with exact data %s, exact %s" % (
    mp.nstr(d, 4), mp.nstr(cphi, 3), mp.nstr(low, 3), mp.nstr(1 / (5 * mp.sqrt(5)), 4)))
assert low < 1 / (5 * mp.sqrt(5))

print("4. Renewal shift, f_n proportional to n^(-1-1/alpha)")
for alpha in (mp.mpf(1) / 2, mp.mpf(2)):
    beta = 1 + 1 / alpha
    zeta = mp.zeta(beta)
    F = lambda p: mp.polylog(beta, mp.e ** (-p)) / zeta     # sum f_n e^{-pn}
    slopes = []
    for t in (mp.mpf("0.1"), mp.mpf("0.01"), mp.mpf("0.001")):
        lo, hi = mp.mpf(10) ** -14, t          # log F(p) + t changes sign in between
        for _ in range(90):
            mid = mp.sqrt(lo * hi)
            if mp.log(F(mid)) + t > 0:
                lo = mid
            else:
                hi = mid
        slopes.append(hi / t)
    lim = zeta / mp.zeta(beta - 1) if beta > 2 else 0
    print("  alpha = %s: difference quotients %s, derivative from the right %s" % (
        mp.nstr(alpha, 3), [mp.nstr(x, 5) for x in slopes], mp.nstr(lim, 5)))
    assert slopes[0] > slopes[1] > slopes[2] > lim - mp.mpf(10) ** -15

print("5. Table 3")


def lam(t):
    e = math.exp(t)
    return (e + math.sqrt(e * e + 4 * e)) / 2


a_ = lambda t: (lam(t) + 1) / (lam(t) + 2)
P_ = lambda t: math.log(lam(t))
r_ = lambda t: math.exp(t) / lam(t)
relent = lambda t, u: P_(t) - P_(u) + (u - t) * a_(u)


def count_law(t, n):
    a = a_(t)
    p01 = (1 - a) / a
    z, o = np.zeros(n + 1), np.zeros(n + 1)
    z[1], o[0] = a, 1 - a
    for _ in range(1, n):
        nz = np.zeros(n + 1)
        nz[1:] = (z * (1 - p01))[:-1] + o[:-1]
        z, o = nz, z * p01
    return z + o


for tau, n in ((0.5, 100), (0.5, 1000), (0.5, 10000), (0.25, 1000), (0.25, 10000)):
    law, k = count_law(0.0, n), np.arange(n + 1) / n
    exact = law[k >= a_(tau)].sum() + law[k <= a_(-tau)].sum()
    bound = sum(max(r_(0) / r_(u), r_(u) / r_(0)) * math.exp(-n * relent(0.0, u)) for u in (tau, -tau))
    p2 = a_(0) * (1 - a_(0)) * (2 * a_(0) - 1)
    normal = math.erfc(tau * math.sqrt(n * p2 / 2))
    print("  tau %.2f  n %5d  exact %.3g  bound %.3g  normal %.3g" % (tau, n, exact, bound, normal))
    assert exact <= bound and abs(law.sum() - 1) < 1e-9

print("5b. Proposition 10.1(d): tests between the parameters 0 and 1 of the golden mean shift")
# a word of length n with k symbols 0, first symbol i and last symbol j has the measure
# pi_i * (e^t/lam)^(number of 00) * (e^t/lam^2)^(number of 01); the number of such words is binomial


def log_word_measures(t, n):
    """dictionary (k, i, j) -> log mu_t([w]) for the words with k zeros, first symbol i, last symbol j"""
    l = lam(t)
    a = a_(t)
    out = {}
    for k in range(1, n + 1):
        ones = n - k
        for i in (0, 1):
            for j in (0, 1):
                # every symbol 1 which is not the last one is followed by 0, every 1 which is not the first follows 0
                n01 = ones - (1 if i == 1 else 0)          # transitions 0 -> 1
                n10 = ones - (1 if j == 1 else 0)          # transitions 1 -> 0
                n00 = n - 1 - n01 - n10
                if n01 < 0 or n10 < 0 or n00 < 0:
                    continue
                out[(k, i, j)] = (math.log(a if i == 0 else 1 - a) + n00 * (t - math.log(l))
                                  + n01 * (t - 2 * math.log(l)))
    return out


def log_count(k, i, j, n):
    """log of the number of admissible words with k zeros and with end symbols i, j"""
    inner = n - k - i - j                 # symbols 1 strictly inside, placed in the k-1 gaps between the zeros
    if inner < 0 or inner > k - 1:
        return None
    return math.lgamma(k) - math.lgamma(inner + 1) - math.lgamma(k - inner)


def p_(t):
    return math.log(lam(t))


tb, tc = 0.0, 1.0
slope = (p_(tc) - p_(tb)) / (tc - tb)
lo_, hi_ = tb, tc
for _ in range(200):
    mid = (lo_ + hi_) / 2
    if a_(mid) < slope:
        lo_ = mid
    else:
        hi_ = mid
ts = lo_
expo = relent(tb, ts)
print("  b_* = %.6f, exponent %.8f = %.8f" % (ts, expo, relent(tc, ts)))
assert abs(expo - relent(tc, ts)) < 1e-12
assert expo >= (tc - tb) ** 2 / 8 * min(a_(t) * (1 - a_(t)) * (2 * a_(t) - 1) for t in (0.0, 0.25, 0.5, 0.75, 1.0))
prev = None
for n in (10, 100, 1000, 10000):
    u, v = log_word_measures(tb, n), log_word_measures(tc, n)
    terms, tot = [], []
    for key in u:
        c = log_count(*key, n)
        if c is not None:
            terms.append(c + min(u[key], v[key]))
            tot.append(c + u[key])
    m = max(terms)
    le = m + math.log(sum(math.exp(x - m) for x in terms))
    mt = max(tot)
    lt = mt + math.log(sum(math.exp(x - mt) for x in tot))
    rate = -le / n
    print("  n %5d  total mass %.12f  -log(eps_n)/n = %.6f  -log(eps_n)/n - exponent = %.6f" % (n, math.exp(lt), rate, rate - expo))
    assert abs(math.exp(lt) - 1) < 1e-7
    assert rate > expo - 1e-9 and (prev is None or rate < prev)
    assert rate - expo < (3 + math.log(n)) / n
    prev = rate

print("6. Example 10.6")


def Lam(g, p, c, repair=4.0):
    A, B = math.exp(g * c) * (1 - p), p * math.exp(g * (c + repair))
    return math.log((A + math.sqrt(A * A + 4 * B)) / 2) / g


lo, hi = 1e-3, 1.0
for _ in range(200):
    mid = (lo + hi) / 2
    if Lam(mid, 0.1, 0.0) < Lam(mid, 0.02, 0.35):
        lo = mid
    else:
        hi = mid
g = 0.2
q = 0.1 * math.exp(4 * g) / math.exp(2 * g * Lam(g, 0.1, 0.0))
pi0 = 1 / (1 + q)
re = pi0 * (q * math.log(q / 0.1) + (1 - q) * math.log((1 - q) / 0.9))
print("  mean costs %.4f %.4f; crossing at %.4f; values at 0.2: %.4f %.4f" % (
    0.4 / 1.1, 0.43 / 1.02, lo, Lam(g, 0.1, 0.0), Lam(g, 0.02, 0.35)))
print("  worst case: failure probability %.4f, mean cost %.4f, relative entropy %.4f" % (q, 4 * q * pi0, re))
assert abs(4 * q * pi0 - re / g - Lam(g, 0.1, 0.0)) < 1e-12
print("all checks passed")
