"""Part II: the picture files of Figures 1, 5, 6, 12, 13 and 14.

python p2_figures.py [names]    writes them to ../Part2/figures  (numpy, Pillow, cairocffi, and gcc for Figure 5)"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figtools as ft  # noqa: E402
from figtools import cmap, grey  # noqa: E402

F = ft.Part(2)
gm = (1 + math.sqrt(5)) / 2


def exposed():
    """Figure 1: the exposed points of the convex hull of two discs, shaded by the direction of the exposing functional"""
    u, r = 1.42, .8
    v = ft.Vector(F.out, 'exposed.pdf', 11.6, 3.7, 0, 11.6 / u, -1.85 / u, 1.85 / u)
    c0, d0 = 2.2, 6.35                                               # centres of C and of the circle of directions
    ang = np.radians(np.arange(-90, 90.1, 1.5))
    col = lambda a: cmap('direction', (a / (2 * math.pi)) % 1.)
    R = [(c0 + 1 + r * math.cos(a), r * math.sin(a)) for a in ang]
    Lf = [(c0 - 1 - r * math.cos(a), -r * math.sin(a)) for a in ang]
    v.poly(R + Lf, grey(12))
    for a in np.radians(np.arange(-85, 86, 5)):
        for s, m in ((1, 0), (-1, math.pi)):
            x, y = c0 + s + s * r * math.cos(a), s * r * math.sin(a)
            v.poly([(x, y), (x + s * .17 * math.cos(a), y + s * .17 * math.sin(a))], None, col(a + m), 1.2, 1, close=False)
    v.poly(R + Lf, None, grey(100), 4.6)                              # black edges of the shaded boundary
    v.graded(R, [col((a + b) / 2) for a, b in zip(ang, ang[1:])], 3.2)
    v.graded(Lf, [col((a + b) / 2 + math.pi) for a, b in zip(ang, ang[1:])], 3.2)
    v.graded([(c0 - 1, r), (c0 + 1, r)], [col(math.pi / 2)], 3.2)
    v.graded([(c0 - 1, -r), (c0 + 1, -r)], [col(-math.pi / 2)], 3.2)
    al = np.radians(np.arange(0, 360.1, 2))
    v.poly([(d0 + .62 * math.cos(a), .62 * math.sin(a)) for a in al[:-1]], None, grey(100), 5.9)
    v.graded([(d0 + .62 * math.cos(a), .62 * math.sin(a)) for a in al], [col((a + b) / 2) for a, b in zip(al, al[1:])], 4.5)
    v.close()


def triple_point():
    """Figure 5: the graph of (t_1,t_2) -> max(t_1,t_2,0) over the three sectors in which one of the three functions is largest"""
    B, zb = 1.6, -2.9                                                 # half the side of the square, height of its projection
    s = ft.Scene(az=222, el=30, u=.86, w=5.6, h=6.1, c=(0, 0, 0), o=(2.75, 3.75), dpi=500, ss=3, light=(-.35, .5, .8), ao=.25, aorad=.4)
    m = s.material(ds1=.4, w1=.5, ds2=.4, w2=.5, line=(.2, .2, .2, .55), amb=.52, dif=.52, spec=.04)
    mb = s.material(amb=.95, dif=.06, spec=0, shadow=False, cast=False, ao=False)
    mt = s.material(amb=.6, dif=.45, spec=.05, ao=False)
    f = lambda x, y: max(x, y, 0)
    for Q, c in (([(0, 0), (B, B), (B, -B), (0, -B)], 40), ([(0, 0), (B, B), (-B, B), (-B, 0)], 24), ([(0, 0), (-B, 0), (-B, -B), (0, -B)], 10)):
        P = np.array([(x, y, f(x, y)) for x, y in Q])
        n = np.cross(P[1] - P[0], P[2] - P[0])
        T = np.array([[P[0], P[i], P[i + 1]] for i in (1, 2)])
        s.tri(T, np.broadcast_to(n / np.linalg.norm(n), T.shape), grey(c), 1., m, T[..., :2].copy())
        s.polygon([(x, y, zb) for x, y in Q], grey(c), mb)
    for x, y in ((B, B), (0, -B), (-B, 0)):                           # the lines on which two of the functions are equal
        s.tube([(0, 0, 0), (x, y, f(x, y))], .030, grey(100), mt)
        s.tube([(0, 0, zb), (x, y, zb)], .030, grey(100), mt)
    s.ball((0, 0, 0), .062, grey(100), mt)
    s.ball((0, 0, zb), .062, grey(100), mt)
    s.save(F.out, 'triple_point.png')


def zero_temperature():
    """Figure 6: P(beta phi) - h(m) - beta int phi dm for the Bernoulli measures m with the weights (p_0,p_1,p_2), beta = 0, 1, 2.5, 6;
    the shade is a function of the square root of the value, and the lines join equal values"""
    q3, k, top = math.sqrt(3) / 2, 2.75, 5.
    xl = lambda x: np.where(x > 0, x * np.log(np.maximum(x, 1e-300)), 0.)
    for j, b in enumerate((0., 1., 2.5, 6.)):
        s = ft.Sheet(F.out, f'free_energy_{j}.png', k, k * q3, 0, 1, 0, q3, dpi=496)
        X, Y = s.grid(3)
        p2 = Y / q3
        p1 = X - p2 / 2
        p0 = 1 - p1 - p2
        inside = np.minimum(np.minimum(p0, p1), p2) > 0
        d = math.log(2 * math.exp(b) + 1) - (-xl(p0) - xl(p1) - xl(p2) + b * (p0 + p1))
        ft.check(f'figure 6: beta = {b:g}: the smallest value is 0', -1e-12 < d[inside].min() < 1e-4, f'largest value {d[inside].max():.3f}')
        v = np.sqrt(np.clip(d, 0, None) / top)
        c = cmap('density', .04 + .92 * v)
        g = np.sqrt(np.clip(d, 0, None) * 25)
        gg = np.hypot(*np.gradient(np.where(inside, g, 0)))
        line = np.clip(1.2 - np.abs((g + .5) % 1 - .5) / np.maximum(gg, 1e-6) / 1.6, 0, 1)[..., None]
        dark = np.clip((v - .42) / .12, 0, 1)[..., None]               # darker lines on light ground, white lines on dark ground
        c = c + line * (dark * .80 * (1 - c) - (1 - dark) * .62 * c)
        s.img = s.down(np.where(inside[..., None], c, 1.), 3).astype(np.float32)
        s.save()
    F.out.bar('bar_density_h.png', cmap('density', .04 + .92 * np.linspace(0, 1, 256)), vertical=False)


def lam(t):
    """leading eigenvalue for the potential t 1_[0] on the golden mean shift"""
    return (np.exp(t) + np.sqrt(np.exp(2 * t) + 4 * np.exp(t))) / 2


def posterior():
    """Figure 12(a): the density of t given n observations with the frequency phi/sqrt 5 of the symbol 0, 25 <= n <= 1600; the likelihood of
    a word of length n which begins with 0 and has n_0 symbols 0 is mu_t([0]) exp(t (n_0 - 1) - (n - 1) P(t))"""
    dP = lambda t: np.exp(t) * (1 + (np.exp(t) + 2) / np.sqrt(np.exp(2 * t) + 4 * np.exp(t))) / 2 / lam(t)
    N = [n for n in range(20, 1700) if abs(n * gm / math.sqrt(5) - round(n * gm / math.sqrt(5))) < .09]
    X, fine = np.linspace(-1.5, 1.5, 901), np.linspace(-2, 2, 4001)
    D = []
    for n in N:
        n0 = round(n * gm / math.sqrt(5))
        q = lambda t: np.log(dP(t)) + t * (n0 - 1) - (n - 1) * np.log(lam(t))
        top = q(fine).max()
        D.append(np.exp(q(X) - top) / np.trapezoid(np.exp(q(fine) - top), fine))
    D = np.array(D)
    big = D[int(np.argmin(np.abs(np.array(N) - 1600)))].max()
    ft.check('figure 12: the largest density for n = 1600 is close to that of the normal distribution', abs(big - 4.77) < .1, f'{big:.3f}')
    G = np.geomspace(25, 1600, 760)                                   # rows at equal distances of log n
    Z = np.array([np.interp(np.log(G), np.log(N), D[:, j]) for j in range(len(X))]).T
    F.out.image('posterior_map.png', cmap('density', np.sqrt(np.minimum(Z / 4.8, 1)))[::-1])
    F.out.bar('bar_density_v.png', cmap('density', np.linspace(0, 1, 256)))


def maintenance():
    """Figure 13(b): cost with maintenance minus cost without it, as a function of gamma and of the cost of the maintenance"""
    def cost(p, c, g):
        e = lambda g: np.log((np.exp(g * c) * (1 - p) + np.sqrt(np.exp(2 * g * c) * (1 - p) ** 2 + 4 * p * np.exp(g * (c + 4)))) / 2) / g
        return np.where(g > 1e-9, e(np.maximum(g, 1e-9)), (c + 4 * p) / (1 + p))
    d = lambda g, c: cost(.02, c, g) - cost(.1, 0., g)
    ft.check('figure 13: the two averages are equal at gamma = 0.130241 for c = 0.35', abs(float(d(np.array(.130241), .35))) < 1e-6)
    s = ft.Sheet(F.out, 'maintenance_map.png', 4.0, 4.5, 0, .5, 0, .8, dpi=500)
    g, c = s.grid()
    s.img = cmap('signed', .5 + np.clip(d(g, c), -.5, .5)).astype(np.float32)
    s.save()
    F.out.bar('bar_signed_v.png', cmap('signed', np.linspace(0, 1, 256)))


def fenchel_moreau():
    """Figure 14: the epigraph of f(x) = 0.35 (x - 0.2)^2 + 1 on [-1.5, 1.8] and affine minorants of f, which touch the graph"""
    f = lambda x: .35 * (x - .2) ** 2 + 1
    ux, uy, X = 1.95, 1.35, (-2.3, 2.75, -.5, 3.4)
    b0, b1 = -1.5, 1.8
    v = ft.Vector(F.out, 'fenchel_moreau.pdf', (X[1] - X[0]) * ux, (X[3] - X[2]) * uy, *X)
    t = np.linspace(b0, b1, 200)
    for a in np.radians(np.arange(-85, 86, 5)):
        m = math.tan(a) * ux / uy                                     # slope in the coordinates of the figure
        x = min(max(.2 + m / .7, b0), b1)
        ft.check(f'figure 14: affine minorant of slope {m:.2f}', (f(t) - f(x) - m * (t - x)).min() > -1e-9)
        v.poly([(x - 6, f(x) - 6 * m), (x + 6, f(x) + 6 * m)], None, grey(56), .7, 1, close=False)
    v.poly([(x, f(x)) for x in t] + [(b1, X[3]), (b0, X[3])], grey(14))
    v.close()


if __name__ == '__main__':
    ft.run({'exposed': exposed,
            'triple_point': triple_point,
            'zero_temperature': zero_temperature,
            'posterior': posterior,
            'maintenance': maintenance,
            'fenchel_moreau': fenchel_moreau})
