"""Part II, Section 8: the golden mean shift with the potentials phi_t = t 1_[0] (Table 1 and the summary).

1. SymPy: the characteristic equation, the derivative formulas of Proposition 8.1, the entropy
   spectrum of Proposition 8.2 and the Legendre duality between t -> P(phi_t) and a -> -H(a).
2. mpmath at 50 digits: every decimal printed in Section 8, compared with the printed digits.
Run: python p2_verify.py   (writes p2_results.json and p2_results.md)
"""
import os
import sys
import sympy as sp
from mpmath import mp, mpf, log, sqrt, exp, findroot, nstr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from checks import check, check_true, report, RESULTS  # noqa: E402

mp.dps = 50
P = 'II'
t, a, lam = sp.symbols('t a lambda', real=True)
lam_t = (sp.exp(t) + sp.sqrt(sp.exp(2 * t) + 4 * sp.exp(t))) / 2
gold = (1 + sp.sqrt(5)) / 2

check_true(P, 'Sec. 8.2', 'lambda(t)^2 = e^t (lambda(t) + 1)', sp.simplify(lam_t ** 2 - sp.exp(t) * (lam_t + 1)) == 0, 'SymPy')
L = sp.Matrix([[sp.exp(t), 1], [sp.exp(t), 0]])
check_true(P, 'Sec. 8.2', 'characteristic polynomial of L(t) is lambda^2 - e^t lambda - e^t',
           sp.expand((L - lam * sp.eye(2)).det() - (lam ** 2 - sp.exp(t) * lam - sp.exp(t))) == 0, 'SymPy')
Pt = sp.log(lam_t)
a_t = sp.diff(Pt, t)
check_true(P, 'Prop. 8.1', "P'(t) = (lambda+1)/(lambda+2)", sp.simplify(a_t - (lam_t + 1) / (lam_t + 2)) == 0, 'SymPy')
xi2 = sp.diff(Pt, t, 2)
check_true(P, 'Prop. 8.1', "P''(t) = lambda(lambda+1)/(lambda+2)^3", sp.simplify(xi2 - lam_t * (lam_t + 1) / (lam_t + 2) ** 3) == 0, 'SymPy')
aa = (lam + 1) / (lam + 2)
check_true(P, 'Prop. 8.1', 'lambda(lambda+1)/(lambda+2)^3 = a(1-a)(2a-1) with a = (lambda+1)/(lambda+2)',
           sp.simplify(lam * (lam + 1) / (lam + 2) ** 3 - aa * (1 - aa) * (2 * aa - 1)) == 0, 'SymPy')
H = a * sp.log(a) - (1 - a) * sp.log(1 - a) - (2 * a - 1) * sp.log(2 * a - 1)
ta = sp.log((2 * a - 1) ** 2 / (a * (1 - a)))
# at t = t(a): lambda = (2a-1)/(1-a), and P(phi_t) - t a = H(a)
lam_a = (2 * a - 1) / (1 - a)
check_true(P, 'Prop. 8.2', 'e^{t(a)} = lambda^2/(lambda+1) with lambda = (2a-1)/(1-a)',
           sp.simplify(sp.exp(ta) - lam_a ** 2 / (lam_a + 1)) == 0, 'SymPy')
check_true(P, 'Prop. 8.2', 'P(phi_{t(a)}) - t(a) a = H(a)',
           sp.simplify(sp.expand_log(sp.log(lam_a) - ta * a - H, force=True)) == 0, 'SymPy')
ok = True
for av in [mpf('0.55'), mpf('0.6'), mpf('0.7236'), mpf('0.8'), mpf('0.95')]:
    tv = log((2 * av - 1) ** 2 / (av * (1 - av)))
    lv = (exp(tv) + sqrt(exp(2 * tv) + 4 * exp(tv))) / 2
    ok &= abs((lv + 1) / (lv + 2) - av) < mpf(10) ** -40
check_true(P, 'Prop. 8.2', 'a(t(a)) = a at five values of a', ok, 'mpmath, 50 digits')
# inf_t {P(phi_t) - t a} = H(a) numerically
Hn = lambda x: x * log(x) - (1 - x) * log(1 - x) - (2 * x - 1) * log(2 * x - 1)
Pn = lambda x: log((exp(x) + sqrt(exp(2 * x) + 4 * exp(x))) / 2)
ok = True
for av in [mpf('0.6'), mpf('0.75'), mpf('0.9')]:
    tstar = findroot(lambda x: (lambda l: (l + 1) / (l + 2))((exp(x) + sqrt(exp(2 * x) + 4 * exp(x))) / 2) - av, 0)
    ok &= abs(Pn(tstar) - tstar * av - Hn(av)) < mpf(10) ** -40
check_true(P, 'Prop. 8.2', 'inf_t {P(phi_t) - t a} = H(a) at three values of a', ok, 'findroot, 50 digits')
phi = (1 + sqrt(5)) / 2
check_true(P, 'Sec. 8.1', 'phi^2 = phi + 1, 2 phi - 1 = sqrt5, phi + 2 = sqrt5 phi',
           abs(phi ** 2 - phi - 1) < mpf(10) ** -45 and abs(2 * phi - 1 - sqrt(5)) < mpf(10) ** -45 and abs(phi + 2 - sqrt(5) * phi) < mpf(10) ** -45,
           'mpmath')
check(P, 'Sec. 8.2 and summary', 'log phi', '0.4812', log(phi))
check(P, 'Summary', 'phi', '1.6180', phi)
check(P, 'Sec. 8.4 and summary', 'mu_0([0]) = phi/sqrt5 = (5+sqrt5)/10', '0.7236', (5 + sqrt(5)) / 10)
check_true(P, 'Sec. 8.4', '(phi+1)/(phi+2) = phi/sqrt5 = (5+sqrt5)/10', abs((phi + 1) / (phi + 2) - phi / sqrt(5)) < mpf(10) ** -45
           and abs(phi / sqrt(5) - (5 + sqrt(5)) / 10) < mpf(10) ** -45, 'mpmath')
check(P, 'Sec. 8.5 and summary', 'xi^2 = 1/(5 sqrt5)', '0.08944', 1 / (5 * sqrt(5)))
pi1, pi2 = phi / sqrt(5), 1 / (sqrt(5) * phi)
check_true(P, 'Sec. 8.5', 'pi_1 pi_2 = 1/5 and (1/5)(1 - 2phi^{-2}/(1+phi^{-2})) = 1/(5 sqrt5)',
           abs(pi1 * pi2 - mpf(1) / 5) < mpf(10) ** -45 and abs((1 - 2 * phi ** -2 / (1 + phi ** -2)) / 5 - 1 / (5 * sqrt(5))) < mpf(10) ** -45,
           'mpmath')
check_true(P, 'Sec. 8.4', 'stationary vector (phi/sqrt5, 1/(sqrt5 phi)) of p_11 = 1/phi, p_12 = phi^{-2}, p_21 = 1',
           abs(pi1 / phi + pi2 - pi1) < mpf(10) ** -45 and abs(pi1 + pi2 - 1) < mpf(10) ** -45, 'mpmath')
# Table 1
table = {-2: ('-0.8171', '0.5905', '0.0437', '0.3638'), -1: ('-0.2012', '0.6451', '0.0664', '0.4439'),
         0: ('0.4812', '0.7236', '0.0894', '0.4812'), 1: ('1.2516', '0.8180', '0.0947', '0.4335'),
         2: ('2.1140', '0.9027', '0.0707', '0.3085')}
for tv, (pp, ap, xp, hp) in table.items():
    tv = mpf(tv)
    lv = (exp(tv) + sqrt(exp(2 * tv) + 4 * exp(tv))) / 2
    av = (lv + 1) / (lv + 2)
    check(P, 'Table 1', f't = {nstr(tv, 2)}: P(phi_t)', pp, log(lv))
    check(P, 'Table 1', f't = {nstr(tv, 2)}: a(t)', ap, av)
    check(P, 'Table 1', f't = {nstr(tv, 2)}: xi^2', xp, lv * (lv + 1) / (lv + 2) ** 3)
    check(P, 'Table 1', f't = {nstr(tv, 2)}: H(a(t)) = P - t a', hp, log(lv) - tv * av)
    check_true(P, 'Table 1', f't = {nstr(tv, 2)}: P - t a equals the closed formula H(a)', abs(log(lv) - tv * av - Hn(av)) < mpf(10) ** -40, 'mpmath')

# ---------------------------------------------------------------- Figures 4, 8, 9 and 14
import re as _re
from checks import tex_source  # noqa: E402
SRC = open(tex_source(2), encoding='utf-8').read()


def _coords(marker, which=0):
    """The pairs of the which-th 'coordinates {...}' list after the comment 'marker' of the LaTeX source."""
    i = SRC.index(marker)
    for _ in range(which + 1):
        j = SRC.index('coordinates {', i)
        i = j + 1
    k = SRC.index('}', j)
    return [(mpf(a_), mpf(b_)) for a_, b_ in _re.findall(r'\(\s*([-0-9.eE+]+)\s*,\s*([-0-9.eE+]+)\s*\)', SRC[j:k])]


def _ok(pairs, f, dec):
    dev = max(abs(y - f(x)) for x, y in pairs)
    return dev <= mpf(10) ** (-dec) / 2 + mpf(10) ** -12, dev


# Figure 4: two full shifts, psi = x_0 on X_1 and 1 + x_0 on X_2
P2 = lambda t_: log(1 + exp(t_)) + max(t_, 0)
hb = lambda x_: 0 if x_ in (0, 1) else -x_ * log(x_) - (1 - x_) * log(1 - x_)


def H2(a_):
    if a_ <= mpf(1) / 2:
        return hb(a_)
    if a_ <= mpf(3) / 2:
        return log(2)
    return hb(a_ - 1)


ok, dev = _ok(_coords('% P(t psi) = log(1 + e^t) + max(t, 0)'), P2, 4)
check_true(P, 'Figure 4(a)', 'the graph of P(t psi) = log(1 + e^t) + max{t, 0}, to 4 decimals', ok, f'max deviation {nstr(dev, 3)}')
ok, dev = _ok(_coords('% H(a): binary entropy on [0,1/2], log 2 on [1/2,3/2], binary entropy of a - 1 on [3/2,2]'), H2, 4)
check_true(P, 'Figure 4(b)', 'the graph of H, to 4 decimals', ok, f'max deviation {nstr(dev, 3)}')
check(P, 'Figure 4', 'log 2 (value at the corner and on the segment)', '0.693147', log(2))
dl = mp.diff(lambda t_: log(1 + exp(t_)), 0)
dr = mp.diff(lambda t_: t_ + log(1 + exp(t_)), 0)
check_true(P, 'Sec. 4.2 and Figure 4(a)', 'the left and right derivatives at t = 0 are 1/2 and 3/2; the supporting lines drawn are log 2 + t/2 and log 2 + 3t/2',
           abs(dl - mpf(1) / 2) < mpf(10) ** -30 and abs(dr - mpf(3) / 2) < mpf(10) ** -30 and '{0.693147 + 0.5*x}' in SRC and '{0.693147 + 1.5*x}' in SRC,
           f'{nstr(dl, 10)} and {nstr(dr, 10)}')
ok = True
for av in [mpf('0.1'), mpf('0.25'), mpf('0.5'), mpf('1'), mpf('1.5'), mpf('1.75'), mpf('1.9')]:
    if av < mpf(1) / 2:
        ts = log(av / (1 - av))
    elif av > mpf(3) / 2:
        ts = log((av - 1) / (2 - av))
    else:
        ts = mpf(0)
    val = P2(ts) - ts * av
    ok &= abs(val - H2(av)) < mpf(10) ** -30 and all(P2(ts + d_) - (ts + d_) * av >= val - mpf(10) ** -30 for d_ in (mpf('-1e-3'), mpf('1e-3'), mpf(-1), mpf(1)))
check_true(P, 'Sec. 4.2', 'H(a) = inf_t {P(t psi) - t a} at seven values of a, with H(a) = -(a-1)log(a-1) - (2-a)log(2-a) on [3/2, 2]',
           ok and 'H(a) &= -(a-1)\\log(a-1) - (2-a)\\log(2-a)' in SRC, 'closed-form minimizers, checked against neighbouring t')

# Figures 8 and 9: the golden mean shift with phi_t = t 1_[0]
lam_ = lambda t_: (exp(t_) + sqrt(exp(2 * t_) + 4 * exp(t_))) / 2
a_of = lambda t_: (lam_(t_) + 1) / (lam_(t_) + 2)
xi2_of = lambda t_: lam_(t_) * (lam_(t_) + 1) / (lam_(t_) + 2) ** 3
mk = '% the integral t a(t) of phi_t with respect to mu_t'
for name, f_, which, mark in [('t a(t)', lambda t_: t_ * a_of(t_), 0, mk),
                              ('h(mu_t) = P(phi_t) - t a(t)', lambda t_: log(lam_(t_)) - t_ * a_of(t_), 0, '% the entropy h(mu_t) = P(phi_t) - t a(t)'),
                              ('P(phi_t) = log lambda(t)', lambda t_: log(lam_(t_)), 0, '% the pressure P(phi_t) = log lambda(t)')]:
    ok, dev = _ok(_coords(mark, which), f_, 4)
    check_true(P, 'Figure 8', f'the graph of {name}, to 4 decimals', ok, f'max deviation {nstr(dev, 3)}')
mark8 = _re.search(r'\[only marks[^\n]*coordinates \{\((-?[\d.]+),(-?[\d.]+)\)\};', SRC[SRC.index('% the pressure P(phi_t) = log lambda(t)'):])
check_true(P, 'Figure 8', 'the marked point is (0, log phi), where P(phi_0) = h(mu_0) is the largest entropy',
           mark8 is not None and mpf(mark8[1]) == 0 and abs(mpf(mark8[2]) - log(lam_(mpf(0)))) <= mpf('0.5e-4') and abs(lam_(mpf(0)) - (1 + sqrt(5)) / 2) < mpf(10) ** -40, mark8[2])
i5 = SRC.index('\\label{fig:golden_mean_variance}')
fig5 = SRC[SRC.rfind('\\begin{figure}', 0, i5):i5]
lists5 = [[(mpf(a_), mpf(b_)) for a_, b_ in _re.findall(r'\(\s*([-0-9.eE+]+)\s*,\s*([-0-9.eE+]+)\s*\)', m_)]
          for m_ in _re.findall(r'coordinates \{([^}]*)\}', fig5)]
long_lists = [l_ for l_ in lists5 if len(l_) == 81]                  # the two curves, not the shaded region below the second one
ok_a, dev_a = (lambda d_: (d_ <= mpf('0.5e-4') + mpf(10) ** -12, d_))(max(abs(y - a_of(x)) for x, y in long_lists[0]))
ok_x, dev_x = (lambda d_: (d_ <= mpf('0.5e-5') + mpf(10) ** -12, d_))(max(abs(y - xi2_of(x)) for x, y in long_lists[1]))
check_true(P, 'Figure 9(a)', 'the graph of a(t) = mu_t([0]), to 4 decimals', ok_a and len(long_lists[0]) == 81, f'max deviation {nstr(dev_a, 3)}')
check_true(P, 'Figure 9(b)', 'the graph of xi^2(t), to 5 decimals', ok_x and len(long_lists[1]) == 81, f'max deviation {nstr(dev_x, 3)}')
av_ = sp.symbols('a_v', positive=True)
cub = av_ * (1 - av_) * (2 * av_ - 1)
ast = (3 + sp.sqrt(3)) / 6
check_true(P, 'Sec. 8.5 (after Figure 8)', "d/da a(1-a)(2a-1) = -6a^2 + 6a - 1, zero in (1/2,1) only at a_* = (3+sqrt3)/6; a_*(1-a_*) = 1/6, (2a_*-1)^2 = 1/3",
           sp.expand(sp.diff(cub, av_) - (-6 * av_ ** 2 + 6 * av_ - 1)) == 0
           and [r_ for r_ in sp.solve(sp.diff(cub, av_), av_) if sp.Rational(1, 2) < r_ < 1] == [ast]
           and sp.simplify(ast * (1 - ast) - sp.Rational(1, 6)) == 0 and sp.simplify((2 * ast - 1) ** 2 - sp.Rational(1, 3)) == 0, 'SymPy')
check_true(P, 'Sec. 8.5', 't(a_*) = log((2a_*-1)^2/(a_*(1-a_*))) = log 2 and xi^2 is largest there, with value 1/(6 sqrt3)',
           sp.simplify(sp.log((2 * ast - 1) ** 2 / (ast * (1 - ast))) - sp.log(2)) == 0 and abs(mp.diff(xi2_of, log(2))) < mpf(10) ** -30
           and abs(xi2_of(log(2)) - 1 / (6 * sqrt(3))) < mpf(10) ** -40, f'xi^2(log 2) = {nstr(xi2_of(log(2)), 15)}')
check(P, 'Sec. 8.5 and Figure 9', '1/(6 sqrt3)', '0.0962', 1 / (6 * sqrt(3)))
check(P, 'Figure 9(b)', 'the diamond: xi^2 at t = log 2', '0.096225', xi2_of(log(2)))
check(P, 'Figure 9(b)', 'the diamond: t = log 2', '0.693147', log(2))
check(P, 'Figure 9(a)', 'a(0) = phi/sqrt5', '0.7236', a_of(0))
check_true(P, 'Figure 9(a)', 'a(t) increases from 1/2 to 1', abs(a_of(mpf(-80)) - mpf(1) / 2) < mpf(10) ** -15 and abs(a_of(mpf(80)) - 1) < mpf(10) ** -30
           and all(mp.diff(a_of, mpf(t_)) > 0 for t_ in range(-10, 11)), 'limits at -80 and 80, positive derivative')

# Figure 13: the functions Lambda of Example 10.6 for the failure probabilities 0.1 and 0.02 and the costs 0 and 0.35
def _cost(p_, c_):
    f_ = lambda g_: log((exp(g_ * c_) * (1 - p_) + sqrt(exp(2 * g_ * c_) * (1 - p_) ** 2 + 4 * p_ * exp(g_ * (c_ + 4)))) / 2) / g_
    return lambda g_: f_(g_) if g_ > 0 else (c_ + 4 * p_) / (1 + p_)


reg1, reg2 = _cost(mpf('0.1'), mpf(0)), _cost(mpf('0.02'), mpf('0.35'))
i13 = SRC.index('\\label{fig:maintenance}')
fig13 = SRC[SRC.rfind('\\begin{figure}', 0, i13):i13]
lists13 = [[(mpf(a_), mpf(b_)) for a_, b_ in _re.findall(r'\(\s*([-0-9.]+)\s*,\s*([-0-9.]+)\s*\)', m_)] for m_ in _re.findall(r'coordinates \{([^}]*)\}', fig13)]
lists13 = [list(l_) for l_ in dict.fromkeys(map(tuple, lists13))]       # every curve once, without its white border
ok1, dev1 = _ok(lists13[0], reg1, 4)
ok2, dev2 = _ok(lists13[1], reg2, 4)
check_true(P, 'Figure 13', f'the graphs of the two functions Lambda ({len(lists13[0])} and {len(lists13[1])} points), to 4 decimals', ok1 and ok2 and len(lists13[0]) == len(lists13[1]) == 41,
           f'max deviation {nstr(max(dev1, dev2), 3)}')
g13 = mp.findroot(lambda g_: reg1(g_) - reg2(g_), mpf('0.13'))
check(P, 'Figure 13', 'the crossing gamma_*', '0.130241', g13)
check(P, 'Figure 13', 'the common value at gamma_*', '0.440051', reg1(g13))
check(P, 'Figure 13', 'the mean cost without maintenance', '0.363636', reg1(0))
check(P, 'Figure 13', 'the mean cost with maintenance', '0.421569', reg2(0))
check_true(P, 'Figure 13', 'these four numbers are the coordinates of the marks', '(0,0.363636) (0,0.421569) (0.130241,0.440051)' in fig13, 'found in the drawing')

# Figure 14: the two cases of Step 2 of the proof of Proposition B.1, drawn correctly
fFM = lambda x_: mpf('0.35') * (x_ - mpf('0.2')) ** 2 + 1
line1 = lambda x_: mpf('-0.3475') + (mpf('1.784') + mpf('0.3475')) / (mpf('2.5') + mpf('1.85')) * (x_ + mpf('1.85'))
line2 = lambda x_: mpf('0.1923') + (mpf('3.2901') - mpf('0.1923')) / (mpf('2.39') - mpf('1.7')) * (x_ - mpf('1.7'))
grid = [mpf('-1.5') + mpf('3.3') * j_ / 1000 for j_ in range(1001)]
check_true(P, 'Figure 14', 'both lines lie below f on dom(f) = [-1.5, 1.8]; the first passes above (x_0, t_0) = (0.9, 0.4), the second above (x_2, t_2) = (2.2, 2.3); the vertical line x = 2 separates dom(f) from x_2',
           all(line1(x_) < fFM(x_) and line2(x_) < fFM(x_) for x_ in grid) and line1(mpf('0.9')) > mpf('0.4') and line2(mpf('2.2')) > mpf('2.3')
           and mpf('1.8') < 2 < mpf('2.2') and '{$(x_2,t_2)$}' in SRC and '{$(x_0,t_0)$}' in SRC,
           f'line 1 at 0.9: {nstr(line1(mpf("0.9")), 4)}; line 2 at 2.2: {nstr(line2(mpf("2.2")), 4)}')


if __name__ == '__main__':
    here = os.getcwd()
    n_ok, n_all = report(os.path.join(here, 'p2_results.json'), os.path.join(here, 'p2_results.md'),
                         'Part II: verification of the numerical values')
    print(f'Part II: {n_all} checks, {n_ok} OK')
    for r_ in RESULTS:
        if r_['verdict'] != 'OK':
            print('  ', r_)
