"""Part II: the points of the curves of six figures.

 1. Section 4.2: three copies of a system, the pressure in the plane of two parameters (checks only; the drawing is exact).
 2. Section 4.2: P(beta phi) - beta m(phi) and the entropy of the equilibrium state of beta phi, for the full shift on three
    symbols and the indicator function of two of them (closed formulas).
 3. Example 7.8: the Gurevich pressure of the renewal shifts with f_n = n^(-3)/zeta(3) and f_n = n^(-2)/zeta(2).
 4. Section 9.1: the quotients R_phi(s psi)/s^2 for the three examples of Table 2.
 5. Section 10.1: the relative entropies per unit time of mu_t with respect to mu_0 and mu_1 on the golden mean shift, and the
    exponents -(1/n) log eps_n of the best tests.
 6. Section 10.2: the posterior densities of the parameter t for three words of the golden mean shift.
Run: python p2_graphs.py    (numpy and mpmath; about ten seconds)
"""
import math
import os
import sys

import numpy as np
from mpmath import mp, mpf, polylog, quad, zeta

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from graphs import Figure, finish, ok, typed  # noqa: E402

mp.dps = 30
gm = (1 + math.sqrt(5)) / 2

# ---------------------------------------------------------------- 1. the triple point
# subgradients of max(t1, t2, 0): the vertices (1,0), (0,1), (0,0); the rays of coexistence are orthogonal to the edges
V = np.array([[1, 0], [0, 1], [0, 0]])
for ray, pair in (((1, 1), (0, 1)), ((0, -1), (0, 2)), ((-1, 0), (1, 2))):
    val = V @ np.array(ray)
    ok(f'ray {ray}: the maximum is attained at the vertices {pair}', set(np.flatnonzero(val == val.max())) == set(pair) and
       np.dot(V[pair[0]] - V[pair[1]], ray) == 0)

# ---------------------------------------------------------------- 2. zero temperature
P = lambda b: math.log(2 * math.exp(b) + 1)
mean = lambda b: 2 * math.exp(b) / (2 * math.exp(b) + 1)
bb = np.linspace(0, 6, 61)
fig = Figure(2, 'fig:zero_temperature')
fig.add('pressure', [(b, P(b) - b) for b in bb], 2, 4)
fig.add('entropy', [(b, P(b) - b * mean(b)) for b in bb], 2, 4)
fig.done()
ok('both curves start at log 3, decrease and tend to log 2',
   abs(P(0) - math.log(3)) < 1e-12 and abs(P(40) - 40 - math.log(2)) < 1e-12 and
   all(P(b) - b > P(c) - c and P(b) - b * mean(b) > P(c) - c * mean(c) for b, c in zip(bb, bb[1:])) and
   all(math.log(2) <= P(b) - b <= P(b) - b * mean(b) + 1e-12 for b in bb))

# ---------------------------------------------------------------- 3. renewal shifts
fig = Figure(2, 'fig:renewal')
for s in (3, 2):
    # e^t Li_s(e^-p) = zeta(s)
    ps = [1.35 * (k / 40) ** 2 for k in range(41)]
    pts = [(-1, 0), (0, 0)] + [(float(mp.log(zeta(s)) - mp.log(polylog(s, mp.exp(-mpf(p))))), p) for p in ps[1:]]
    fig.add(f's{s}', pts, 4, 4)
fig.done()
ok('slope at 0+ for s = 3: zeta(3)/zeta(2) = 0.7307', abs(float(zeta(3) / zeta(2)) - 0.73076) < 1e-5, f'{float(zeta(3) / zeta(2)):.5f}')
small = [mpf(10) ** -k for k in (3, 6, 12)]
sl3 = [float(p / (mp.log(zeta(3)) - mp.log(polylog(3, mp.exp(-p))))) for p in small]
sl2 = [float(p / (mp.log(zeta(2)) - mp.log(polylog(2, mp.exp(-p))))) for p in small]
ok('difference quotients for s = 3 and for s = 2', abs(sl3[2] - float(zeta(3) / zeta(2))) < 1e-9 and sl2[0] > sl2[1] > sl2[2],
   ', '.join(f'{x:.4f}' for x in sl3 + sl2))
# direct sum over the loops, and the pressure of a finite truncation of the shift
p = 0.4
t = float(mp.log(zeta(3)) - mp.log(polylog(3, mp.exp(-mpf(p)))))
n = np.arange(1, 4001)
ok('e^t sum f_n e^(-pn) = 1', abs(math.exp(t) * (n ** -3.0 * np.exp(-p * n)).sum() / float(zeta(3)) - 1) < 1e-12)
K = 60                                                     # states 0, ..., K-1: one loop of each length 1, ..., K
M = np.zeros((K, K))
M[0, :] = np.exp(t) * np.arange(1, K + 1) ** -3.0 / float(zeta(3))
for i in range(1, K):
    M[i, i - 1] = 1
ok('the matrix of the first 60 states', abs(math.log(max(abs(np.linalg.eigvals(M)))) - p) < 1e-9)

# ---------------------------------------------------------------- 4. the remainder
lam = lambda t: (math.exp(t) + math.sqrt(math.exp(2 * t) + 4 * math.exp(t))) / 2
gp = lambda t: (t if t > 50 else math.log(lam(t)))           # pressure of t 1_[0] on the golden mean shift


def quotient(name, s):
    if s < 0.02:
        s = mpf(s)
        e, sq, lg, ch, sh = mp.exp, mp.sqrt, mp.log, mp.cosh, mp.sinh
    else:
        e, sq, lg, ch, sh = math.exp, math.sqrt, math.log, math.cosh, math.sinh
    if name == 'golden':
        r = lg((e(s) + sq(e(2 * s) + 4 * e(s))) / 2) - lg((1 + sq(5)) / 2) - s * (1 + sq(5)) / 2 / sq(5)
    elif name == 'bernoulli':
        p = mpf(7) / 10 if not isinstance(s, float) else 0.7
        r = lg(p * e(s) + 1 - p) - p * s
    else:
        r = lg((e(1) * ch(s) + sq(e(2) * sh(s) ** 2 + e(-2))) / (2 * ch(1)))
    return float(r / s ** 2)


ss = [10 ** (-2 + 4 * k / 48) for k in range(49)]
fig = Figure(2, 'fig:remainder_quotients')
half = {'golden': 1 / (10 * math.sqrt(5)), 'bernoulli': 0.105, 'ising': math.exp(2) / 2}
for name in ('golden', 'bernoulli', 'ising'):
    fig.add(name, [(s, quotient(name, s)) for s in ss], 'e3', 'e3')
fig.done()
ok('limits as s -> 0: 0.0447, 0.105, 3.69', all(abs(quotient(k, 1e-4) / v - 1) < 1e-3 for k, v in half.items()) and
   round(half['golden'], 4) == 0.0447 and round(half['ising'], 2) == 3.69)
ok('s R/s^2 -> t_+ - mean as s -> infinity: 0.2764, 0.3, 1', all(abs(100 * quotient(k, 100.0) - v) < 0.03 for k, v in
   (('golden', 1 - gm / math.sqrt(5)), ('bernoulli', 0.3), ('ising', 1.0))))

# ---------------------------------------------------------------- 5. the exponent of the tests
r = lambda t: lam(t)
dp = lambda t: (r(t) + 1) / (r(t) + 2)
d0 = lambda t: gp(0) - gp(t) + t * dp(t)
d1 = lambda t: gp(1) - gp(t) + (t - 1) * dp(t)
gap = lambda t: (1 - t) * gp(0) + t * gp(1) - gp(t)
tt = np.linspace(0, 1, 81)
lo, hi = 0.0, 1.0
for _ in range(80):
    m = (lo + hi) / 2
    lo, hi = (m, hi) if dp(m) < gp(1) - gp(0) else (lo, m)
bs = lo
ok('b_* = 0.5025 and the exponent 0.01188', round(bs, 4) == 0.5025 and round(d0(bs), 5) == 0.01188 and abs(d0(bs) - d1(bs)) < 1e-12 and
   abs(gap(bs) - d0(bs)) < 1e-12, f'{bs:.6f}, {d0(bs):.7f}')


def exponent(n):
    """-(1/n) log of the smallest sum of the error probabilities of a test between t = 0 and t = 1 after n symbols."""
    lf = [0.0]
    for k in range(1, n + 2):
        lf.append(lf[-1] + math.log(k))
    C = lambda a, b: lf[a] - lf[b] - lf[a - b] if 0 <= b <= a else -math.inf
    terms = []
    for i in (0, 1):
        for j in (0, 1):
            for n1 in range(0, n // 2 + 1):
                n0 = n - n1
                # words of n0 zeros and n1 isolated ones, with prescribed end symbols: choose the gaps between zeros for the ones
                inner = n1 - i - j
                if n0 < 1 or inner < 0 or (n1 == 1 and i + j == 2):
                    continue
                c = C(n0 - 1, inner)
                if c == -math.inf:
                    continue
                L = []
                for t in (0.0, 1.0):
                    q = math.exp(t) / lam(t)               # h = (1, q), nu proportional to (lam, 1) after normalization
                    # mu([w]) = h(w_0) e^{t (zeros among w_0..w_{n-2})} lam^{-(n-1)} nu([w_{n-1}]), h nu = mu
                    a = dp(t)
                    nu = (a, (1 - a) / q)
                    L.append(math.log((1, q)[i]) + t * (n0 - (1 if j == 0 else 0)) - (n - 1) * math.log(lam(t)) + math.log(nu[j]))
                terms.append((c + min(L), c + L[0]))
    top = max(x for x, _ in terms)
    tot = max(y for _, y in terms)
    ok_total = math.log(sum(math.exp(y - tot) for _, y in terms)) + tot
    return -(top + math.log(sum(math.exp(x - top) for x, _ in terms))) / n, ok_total


ex = {}
for n in (50, 100, 200, 400, 800, 1000, 1600, 3200, 6400, 10000, 12800):
    ex[n], total = exponent(n)
    if n in (50, 1000):
        ok(f'n = {n}: the measures of the words add up to 1', abs(total) < 1e-9)
ok('0.01373 for n = 1000 and 0.01218 for n = 10000', round(ex[1000], 5) == 0.01373 and round(ex[10000], 5) == 0.01218, f'{ex[1000]:.6f}, {ex[10000]:.6f}')
fig = Figure(2, 'fig:chernoff')
fig.add('d0', [(t, d0(t)) for t in tt], 4, 6)
fig.add('d1', [(t, d1(t)) for t in tt], 4, 6)
fig.add('gap', [(t, gap(t)) for t in tt], 4, 6)
fig.add('tests', [(n, ex[n]) for n in (50, 100, 200, 400, 800, 1600, 3200, 6400, 12800)], 0, 6)
fig.done()

# ---------------------------------------------------------------- 6. posterior densities
fig = Figure(2, 'fig:posterior')
modes = []
for n, n0 in ((100, 72), (400, 289), (1600, 1158)):
    logl = lambda t: math.log(dp(t)) + t * (n0 - 1) - (n - 1) * gp(t)
    top = logl(math.log((2 * n0 / n - 1) ** 2 / (n0 / n * (1 - n0 / n))))
    xs = np.linspace(-2, 2, 40001)
    ys = np.array([math.exp(logl(x) - top) for x in xs[::8]])
    Z = np.trapezoid(ys, xs[::8])
    sd = math.sqrt(5 * math.sqrt(5) / n)
    grid = [k * 5 * sd / 40 for k in range(-40, 41)]
    grid = [x for x in grid if abs(x) <= 1.5]
    dens = [(x, math.exp(logl(x) - top) / Z) for x in grid]
    fig.add(f'n{n}', dens, 3, 3)
    modes.append((n, round(xs[::8][ys.argmax()], 3), round(max(y for _, y in dens), 2), round(1 / math.sqrt(2 * math.pi) / sd, 2)))
fig.done()
ok('n, mode, maximum of the density, maximum of the normal density', True, modes)
PEAK = 1 / math.sqrt(2 * math.pi * 5 * math.sqrt(5) / 100)
typed(2, [('0.693147', math.log(2)), ('0.73076', float(zeta(3) / zeta(2))), ('0.0447214', 1 / (10 * math.sqrt(5))), ('0.105', 0.105), ('3.6945280', math.exp(2) / 2),
          ('0.5025', float(bs)), ('0.01188', float(d0(bs))), ('22.360680', 10 * math.sqrt(5)), ('1.193116', PEAK), ('2.386231', 2 * PEAK), ('4.772463', 4 * PEAK)])
finish()
