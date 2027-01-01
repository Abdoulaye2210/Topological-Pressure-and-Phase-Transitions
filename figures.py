"""Draws the figures of the folder figures/. Run:  python figures.py   (after python make_data.py)"""

import pathlib

import numpy as np
import pandas as pd
from matplotlib.colors import PowerNorm, TwoSlopeNorm
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import pressure as P
from plotstyle import *

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "figures"
LOG = np.log(P.PHI)


def table(name):
    return pd.read_csv(HERE / "data" / f"{name}.csv")


def finish(fig, name):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.png")
    plt.close(fig)


def duality():
    d, h = table("golden_mean_pressure"), table("golden_mean_entropy_spectrum")
    fig = plt.figure(figsize=(10.6, 4.35))
    a, b = axes(fig, 0.6, 1.1, 2.75, 2.8), axes(fig, 4.15, 1.1, 2.35, 2.8)
    c = axes(fig, 6.55, 0.55, 3.95, 3.85, projection="3d", computed_zorder=False)
    t = np.linspace(-3, 3, 2)
    a.plot(t, t / 2, color=LIGHT, lw=5)
    a.plot(t, t, color=LIGHT, lw=5)
    a.plot(t, LOG + P.mean(0) * t, color=CORAL, ls=DASH)
    a.plot(d.t, d.pressure, color=SKY, lw=2.2)
    a.plot(0, LOG, "o", color=CORAL, ms=7, mec="white", mew=1, zorder=5)
    a.set(xlim=(-3, 3), ylim=(-2, 3.3), xlabel="$t$", title=r"(a) pressure $P(t\psi)$")
    b.fill_between(h.a, h.H, color="#DCEFFA", lw=0)
    b.plot(h.a, h.H, color=SKY, lw=2.2)
    b.plot(P.mean(0), LOG, "o", color=CORAL, ms=7, mec="white", mew=1, zorder=5)
    b.set(xlim=(0.5, 1), ylim=(0, 0.54), xlabel="$a$", title=r"(b) entropy $H(a)$")
    T, A = np.meshgrid(np.linspace(-4, 4, 161), np.linspace(0.5, 1, 101), indexing="ij")
    Z = P.pressure(T) - T * A - P.entropy(A)
    c.plot_surface(T, A, Z, facecolors=lit(LIGHTMAP(np.clip(Z / 1.2, 0, 1) ** 0.6), T, A, Z, light=(-0.2, -0.5, 0.8), dark=0.86), rstride=1, cstride=1, linewidth=0, antialiased=False, shade=False)
    t = np.linspace(-4, 4, 200)
    c.plot(t, P.mean(t), np.full_like(t, 0.01), color=CORAL, lw=2.4, zorder=5)
    c.set(xlim=(-4, 4), ylim=(0.5, 1), zlim=(0, 2.2))
    space(c, (1, 1, 0.72), 0.92, (34, -60), ([-4, 0, 4], [0.5, 0.75, 1], [0, 1, 2]), ("$t$", "$a$", ""), (2, 2, 0))
    fig.text(8.6 / 10.6, 4.08 / 4.35, r"(c) $P(t\psi)-ta-H(a)$", ha="center", fontsize=12.5)
    key(fig, [line(SKY, "pressure and entropy", 2.2), line(CORAL, "tangent at $t=0$", style=DASH), line(LIGHT, "asymptotes $t/2$ and $t$", 5), dots(CORAL, "measure of maximal entropy", 7), line(CORAL, "zeros: $a=a(t)$", 2.4)], 5, 5.3, 0.36)
    finish(fig, "duality")


def golden_mean():
    d = table("golden_mean_pressure")
    fig = plt.figure(figsize=(10.6, 3.95))
    a, b, c = axes(fig, 0.6, 1.05, 3.5, 2.5), axes(fig, 5.0, 1.05, 2.1, 2.5), axes(fig, 8.2, 1.05, 2.1, 2.5)
    a.plot(d.t, d.pressure, color=SKY, lw=2.2)
    a.plot(d.t, d.t * d["mean"], color=LEAF)
    a.plot(d.t, d.entropy, color=CORAL)
    a.set(xlim=(-4, 4), ylim=(-2.2, 4.2), xlabel="$t$", title=r"(a) pressure $=$ integral $+$ entropy")
    b.axhline(0.5, color=LIGHT, lw=3)
    b.axhline(1, color=LIGHT, lw=3)
    b.plot(d.t, d["mean"], color=LEAF, lw=2.2)
    b.plot(0, P.mean(0), "o", color=LEAF, ms=7, mec="white", mew=1, zorder=5)
    b.set(xlim=(-5, 5), ylim=(0.47, 1.03), xlabel="$t$", title="(b) mean $a(t)$")
    c.fill_between(d.t, d.asymptotic_variance, color="#EFE8F7", lw=0)
    c.plot(d.t, d.asymptotic_variance, color=LILAC, lw=2.2)
    c.plot(0, P.variance(0), "o", color=LILAC, ms=7, mec="white", mew=1, zorder=5)
    c.plot(np.log(2), P.variance(np.log(2)), "D", color=CORAL, ms=6.5, mec="white", mew=1, zorder=5)
    c.set(xlim=(-5, 5), ylim=(0, 0.107), xlabel="$t$", title="(c) asymptotic variance")
    key(fig, [line(SKY, "pressure", 2.2), line(LEAF, r"integral $t\,a(t)$, mean $a(t)$"), line(CORAL, "entropy"), line(LILAC, "variance", 2.2), dots(GRAY, "$t=0$", 7), dots(CORAL, r"maximum at $t=\log 2$", 6.5, "D")], 6, 5.3, 0.36)
    finish(fig, "golden_mean")


def first_order():
    d = table("two_copies_pressure")
    fig = plt.figure(figsize=(10.6, 4.1))
    a, b = axes(fig, 0.7, 1.05, 4.2, 2.65), axes(fig, 6.0, 1.05, 4.2, 2.65)
    t = np.array([-3, 3])
    a.fill_between(t, np.log(2) + t / 2, np.log(2) + 1.5 * t, color="#F3EDF9", lw=0)
    a.plot(t, np.log(2) + t / 2, color=LEAF, ls=DASH)
    a.plot(t, np.log(2) + 1.5 * t, color=CORAL, ls=DASH)
    a.plot(d.t, d.pressure, color=SKY, lw=2.4)
    a.plot(0, np.log(2), "o", color=LILAC, ms=8, mec="white", mew=1, zorder=5)
    a.set(xlim=(-3, 3), ylim=(-1, 6.3), xlabel="$t$", ylabel=r"$P(t\psi)$", title="(a) pressure with a corner at $t=0$")
    x = np.linspace(0, 2, 801)
    b.fill_between(x, P.two_copies_entropy(x), color="#DCEFFA", lw=0)
    b.plot(x, P.two_copies_entropy(x), color=SKY, lw=2.4)
    b.plot([0.5, 1.5], [np.log(2)] * 2, color=LILAC, lw=5, alpha=0.75)
    b.plot(0.5, np.log(2), "o", color=LEAF, ms=8, mec="white", mew=1, zorder=5)
    b.plot(1.5, np.log(2), "o", color=CORAL, ms=8, mec="white", mew=1, zorder=5)
    b.set(xlim=(0, 2), ylim=(0, 0.8), xlabel="$a$", ylabel="$H(a)$", title="(b) entropy with an affine piece")
    key(fig, [line(SKY, "pressure and entropy", 2.4), line(LEAF, "slope 1/2, measure $\\mu_1$", style=DASH), line(CORAL, "slope 3/2, measure $\\mu_2$", style=DASH), line(LILAC, "all equilibrium states at $t=0$", 5, alpha=0.75)], 4, 5.3, 0.36)
    finish(fig, "first_order_transition")


def three_phases():
    tint = ("#CFE8F8", "#FBDCD0", "#D9EFD8")
    fig = plt.figure(figsize=(10.6, 4.4))
    a = axes(fig, 0.6, 1.0, 2.95, 2.95)
    b = axes(fig, 3.65, 0.5, 3.9, 4.0, projection="3d", computed_zorder=False)
    b.patch.set_visible(False)
    c = axes(fig, 7.95, 1.2, 2.45, 2.45)
    L = 2.0
    sectors = ([(0, 0), (0, -L), (L, -L), (L, L)], [(0, 0), (L, L), (-L, L), (-L, 0)], [(0, 0), (-L, 0), (-L, -L), (0, -L)])
    names = (r"$\mu_1$", r"$\mu_2$", r"$\mu_3$")
    places = ((1.15, -0.55), (-0.55, 1.15), (-1.05, -1.05))
    for q, color, name, place in zip(sectors, tint, names, places):
        a.fill(*np.array(q).T, color=color, lw=0)
        a.text(*place, name, ha="center", va="center", fontsize=14)
    for x, y in ((L, L), (-L, 0), (0, -L)):
        a.plot([0, x], [0, y], color=LILAC, lw=3)
    a.plot(0, 0, "o", color=CORAL, ms=9, mec="white", mew=1, zorder=5)
    a.set(xlim=(-L, L), ylim=(-L, L), aspect="equal", xticks=[-2, 0, 2], yticks=[-2, 0, 2], xlabel="$t_1$", ylabel="$t_2$", title="(a) equilibrium states")
    a.grid(False)
    top = lambda p: np.log(2) + max(p[0], p[1], 0)
    for q, shade in zip((sectors[1], sectors[2], sectors[0]), (1.0, 0.97, 0.93)):
        color = np.clip(np.array(to_rgb(tint[sectors.index(q)])) * shade, 0, 1)
        b.add_collection3d(Poly3DCollection([[(x, y, top((x, y))) for x, y in q]], fc=color, ec="white", lw=0.5))
        b.add_collection3d(Poly3DCollection([[(x, y, -1.3) for x, y in q]], fc=tint[sectors.index(q)], ec="white", lw=0.5, alpha=0.75), zs=-1.3)
    for x, y in ((L, L), (-L, 0), (0, -L)):
        b.plot([0, x], [0, y], [top((0, 0)), top((x, y))], color=LILAC, lw=2.6, zorder=5)
    b.plot([0], [0], [np.log(2)], "o", color=CORAL, ms=8, mec="white", mew=1, zorder=6)
    b.set(xlim=(-L, L), ylim=(-L, L), zlim=(-1.3, 2.8))
    space(b, (1, 1, 1), 0.95, (24, -118), ([-2, 0, 2], [-2, 0, 2], [0, 1, 2]), ("$t_1$", "$t_2$", ""), (2, 2, 0))
    fig.text(5.6 / 10.6, 4.1 / 4.4, r"(b) pressure $P(t_1\psi_1+t_2\psi_2)$", ha="center", fontsize=12.5)
    v = np.array([(1, 0), (0, 1), (0, 0)])
    c.fill(*v.T, color="#FDF2DA", lw=0)
    c.plot(*np.r_[v, v[:1]].T, color=LILAC, lw=3)
    for p, color, name, shift in zip(v, (SKY, CORAL, LEAF), names, ((0.0, 0.10), (0.11, 0.02), (-0.09, -0.07))):
        c.plot(*p, "o", color=color, ms=10, mec="white", mew=1, zorder=5, clip_on=False)
        c.text(*(p + shift), name, ha="center", va="center", fontsize=14)
    c.set(xlim=(-0.15, 1.15), ylim=(-0.15, 1.15), aspect="equal", xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel=r"$\int\,\psi_1\,d\mu$", ylabel=r"$\int\,\psi_2\,d\mu$", title=r"(c) the set $\partial P(0)$")
    key(fig, [area(tint[i], f"only {names[i]}") for i in range(3)] + [line(LILAC, "two ergodic equilibrium states", 3), dots(CORAL, "three, at the origin", 8)], 5, 5.3, 0.36)
    finish(fig, "three_phases")


def zero_temperature():
    d = table("zero_temperature")
    fig = plt.figure(figsize=(10.6, 6.45))
    corner = np.array([(0, 0), (1, 0), (0.5, 3**0.5 / 2)])               # the measures with m([0]) = 1, m([1]) = 1, m([2]) = 1
    n = 220
    i, j = np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing="ij")
    keep = i + j <= n
    m = np.stack([i[keep], j[keep], n - i[keep] - j[keep]], 1) / n
    x, y = (m @ corner).T
    levels = np.arange(0, 16) ** 2 / 25
    path = np.array([(q, q, 1 - 2 * q) for q in P.zero_temperature(np.linspace(0, 12, 200))[2]]) @ corner
    for k, beta in enumerate((0, 1, 2.5, 6)):
        a = axes(fig, 0.35 + 2.57 * k, 3.45, 2.3, 2.15)
        q = P.zero_temperature(beta)[2]
        mu = np.array([q, q, 1 - 2 * q])
        gap = P.xlogx(m).sum(1) - (m * np.log(mu)).sum(1)
        a.tricontourf(x, y, gap, levels=np.r_[levels[:12], 9], cmap=LIGHTMAP, norm=PowerNorm(0.5, 0, 5))
        a.tricontour(x, y, gap, levels=levels[1:12], colors="white", linewidths=0.8)
        a.plot(*path.T, color=LILAC, lw=2)
        a.plot(*(mu @ corner), "o", color=CORAL, ms=8.5, mec="white", mew=1, zorder=5)
        a.plot(*np.r_[corner, corner[:1]].T, color=GRAY, lw=0.9)
        for p, name, shift in zip(corner, ("[0]", "[1]", "[2]"), ((0, -0.08), (0, -0.08), (0, 0.06))):
            a.text(*(p + shift), name, ha="center", va="center", fontsize=10.5)
        a.set(xlim=(-0.05, 1.05), ylim=(-0.13, 0.98), aspect="equal", title=rf"$\beta={beta}$")
        a.axis("off")
    a, b = axes(fig, 0.75, 1.1, 4.2, 1.95), axes(fig, 6.0, 1.1, 4.2, 1.95)
    a.axhline(np.log(2), color=LIGHT, lw=5)
    a.plot(d.beta, d.pressure_minus_beta, color=SKY)
    a.plot(d.beta, d.entropy, color=LEAF)
    a.set(xlim=(0, 8), ylim=(0.65, 1.15), xlabel=r"$\beta$", title="(b) pressure and entropy")
    b.stackplot(d.beta, d.measure_of_0, d.measure_of_0, d.measure_of_2, colors=("#BFE2F6", "#DCEFFA", "#FBD9CC"), lw=0)
    b.set(xlim=(0, 8), ylim=(0, 1), xlabel=r"$\beta$", title="(c) measures of the cylinders [0], [1], [2]")
    fig.text(0.5, 6.15 / 6.45, r"(a) the numbers $P(\beta\varphi)-h_m-\beta\int\,\varphi\,dm$ for the Bernoulli measures $m$", ha="center", fontsize=12.5)
    key(fig, [dots(CORAL, r"equilibrium state $\mu_\beta$", 8), line(LILAC, r"its path for $\beta\geq 0$", 2), line(SKY, r"$P(\beta\varphi)-\beta$"), line(LEAF, "entropy"), line(LIGHT, r"$\log 2$", 5),
              area("#BFE2F6", "[0]"), area("#DCEFFA", "[1]"), area("#FBD9CC", "[2]")], 8, 5.3, 0.36, columnspacing=1.2, handlelength=1.6)
    finish(fig, "zero_temperature")


def neutral():
    r = table("renewal_pressure")
    fig = plt.figure(figsize=(10.6, 4.2))
    a, b, c = axes(fig, 0.65, 1.05, 2.75, 2.75), axes(fig, 4.15, 1.05, 2.75, 2.75), axes(fig, 7.65, 1.05, 2.7, 2.75)
    alpha = 0.7
    x = np.linspace(0, 1, 4001)[:-1]
    y = x + x ** (1 + alpha)
    for part in (y < 1, y >= 1):
        a.plot(x[part], y[part] % 1.0, color=SKY, lw=2.4)
    a.plot([0, 1], [0, 1], color=GRAY, lw=0.8)
    o = P.manneville(alpha, 0.115, 24)
    a.plot(np.repeat(o, 2)[:-1], np.r_[0, np.repeat(o[1:], 2)], color=CORAL, lw=1.0)
    a.plot(0, 0, "o", color=LILAC, ms=8, mec="white", mew=1, zorder=5, clip_on=False)
    a.set(xlim=(0, 1), ylim=(0, 1), xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="$x$", ylabel="$T(x)$", title=r"(a) $T(x)=x+x^{1.7}$ mod 1")
    z = P.manneville(alpha, 0.3141, 700)
    b.plot(z, "-", color=LIGHT, lw=0.7)
    b.plot(z, "o", color=CORAL, ms=1.9, mew=0)
    b.set(xlim=(0, 700), ylim=(0, 1), yticks=[0, 0.5, 1], xlabel="$n$", ylabel="$T^n(x)$", title="(b) an orbit stays long near 0")
    left = np.array([-1, 0])
    for name, color in (("t_for_f_n=n^-3/zeta(3)", SKY), ("t_for_f_n=n^-2/zeta(2)", LEAF)):
        c.plot(np.r_[left, r[name]], np.r_[0, 0, r.pressure], color=color, lw=2.2)
    s = np.array([0, 1.6])
    c.plot(s, 0.7307629694 * s, color=CORAL, ls=DASH, lw=1.5)
    c.set(xlim=(-1, 1.5), ylim=(-0.05, 1.3), xlabel="$t$", ylabel="pressure", title="(c) renewal shifts")
    key(fig, [line(SKY, r"graph of $T$; $f_n=n^{-3}/\zeta(3)$", 2.2), line(CORAL, "orbits", 1.0), dots(LILAC, "neutral fixed point", 8), line(LEAF, r"$f_n=n^{-2}/\zeta(2)$", 2.2), line(CORAL, r"slope $\zeta(3)/\zeta(2)$", 1.5, DASH)], 5, 5.3, 0.36)
    finish(fig, "neutral_fixed_point")


def remainder():
    d = table("remainder")
    fig = plt.figure(figsize=(7.4, 4.5))
    a = axes(fig, 0.9, 1.15, 6.1, 2.95)
    for name, color, label in (("Ising", SKY, "Ising potential"), ("Bernoulli", LEAF, "Bernoulli potential"), ("golden mean", SAND, "golden mean shift")):
        a.axhline(P.line(name, 0.0)[2] / 2, color=color, lw=6, alpha=0.25)
        a.loglog(d.s, d[name], color=color, lw=2.2)
    slope(a, 9, 0.9, 7, -1, "$-1$", below=False)
    a.set(xlim=(0.01, 100), ylim=(1.5e-3, 10), xlabel="$s$", ylabel=r"$(P(\varphi+s\psi)-P(\varphi)-s\int\,\psi\,d\mu)/s^2$", title="remainder of the linear approximation of the pressure")
    key(fig, [line(SKY, "Ising potential", 2.2), line(LEAF, "Bernoulli potential", 2.2), line(SAND, "golden mean shift", 2.2), line(GRAY, "limits for small $s$", 6, alpha=0.35)], 4, 3.95, 0.4, columnspacing=1.2)
    finish(fig, "remainder")


def estimation():
    e, p = table("test_exponents"), table("posterior_density")
    fig = plt.figure(figsize=(10.6, 7.75))
    a, b = axes(fig, 0.8, 4.95, 4.2, 2.4), axes(fig, 6.1, 4.95, 4.1, 2.4)
    c, d = axes(fig, 0.8, 1.05, 4.2, 2.4), axes(fig, 6.1, 1.05, 4.1, 2.4)
    t = np.linspace(0, 1, 201)
    a.plot(t, P.relative_entropy(0.0, t), color=SKY)
    a.plot(t, P.relative_entropy(1.0, t), color=CORAL)
    a.plot(t, (1 - t) * P.pressure(0) + t * P.pressure(1) - P.pressure(t), color=LEAF, ls=DASH)
    s = P.meeting_point()
    a.plot(s, P.relative_entropy(0.0, s), "o", color=LILAC, ms=8, mec="white", mew=1, zorder=5)
    a.set(xlim=(0, 1), ylim=(0, 0.052), xlabel="$t$", ylabel="relative entropy per unit time", title="(a) tests between $t=0$ and $t=1$")
    b.axhline(P.relative_entropy(0.0, s), color=LILAC, lw=5, alpha=0.5)
    b.semilogx(e.n, e.exponent, "-o", color=SKY, ms=5, mew=0)
    b.set(xlim=(40, 16000), ylim=(0.01, 0.0305), xlabel="$n$", ylabel="exponent of the error", title="(b) best tests after $n$ observations")
    n = np.array([int(k[2:]) for k in p.columns[1:]])
    Z = p[p.columns[1:]].values.T
    c.pcolormesh(p.t, n, Z, cmap=LIGHTMAP, norm=plt.Normalize(0, 4.8), shading="gouraud", rasterized=True)
    w = 1.96 * (5 * 5**0.5 / n) ** 0.5
    for side in (-1, 1):
        c.plot(side * w, n, color=CORAL, ls=DASH, lw=1.5)
    c.set(xlim=(-1, 1), ylim=(25, 1600), yscale="log", xlabel="$t$", ylabel="$n$", title="(c) posterior density of $t$")
    c.grid(False)
    for k, color in ((1600, SKY), (400, LEAF), (100, SAND)):
        q = P.posterior(k, np.linspace(-2, 2, 4001))
        x = np.linspace(-2, 2, 4001)
        v = 5 * 5**0.5 / k
        d.plot(x, np.exp(-x * x / (2 * v)) / (2 * np.pi * v) ** 0.5, color=LIGHT, lw=5)
        d.plot(x, q, color=color, lw=2)
    d.set(xlim=(-1, 1), ylim=(0, 5), xlabel="$t$", ylabel="density", title="(d) posterior density for three $n$")
    key(fig, [line(SKY, r"$d_{\varphi_0}(\mu_t)$; best tests"), line(CORAL, r"$d_{\varphi_1}(\mu_t)$"), line(LEAF, "chord minus graph of the pressure", style=DASH), dots(LILAC, "they meet at $t=0.5025$", 8)], 4, 5.3, 4.33)
    key(fig, [line(CORAL, r"$\pm 1.96\,(5\sqrt{5}/n)^{1/2}$", 1.5, DASH), line(SAND, "$n=100$", 2), line(LEAF, "$n=400$", 2), line(SKY, "$n=1600$", 2), line(LIGHT, "normal densities", 5)], 5, 5.3, 0.38)
    finish(fig, "estimation")


def risk():
    d = table("risk_sensitive_costs")
    fig = plt.figure(figsize=(10.6, 4.3))
    a, b = axes(fig, 0.75, 1.1, 4.2, 2.75), axes(fig, 6.0, 1.1, 3.55, 2.75)
    a.plot(d.gamma, d.without_maintenance, color=CORAL, lw=2.2)
    a.plot(d.gamma, d.with_maintenance, color=SKY, lw=2.2)
    g = P.equal_costs()
    a.plot(g, P.cost(g), "o", color=LILAC, ms=8, mec="white", mew=1, zorder=5)
    a.set(xlim=(0, 0.5), ylim=(0.34, 0.75), xlabel=r"$\gamma$, aversion to risk", ylabel="average cost", title="(a) maintenance costs 0.35")
    G, C = np.meshgrid(np.linspace(0, 0.5, 201), np.linspace(0, 0.8, 161))
    Z = P.cost(G, C, 0.02) - P.cost(G)
    cmap = LinearSegmentedColormap.from_list("two", ["#8CCBEF", "#E8F4FB", "#FFFFFF", "#FCE7DE", "#F5A78C"])
    top = 0.5
    b.contourf(G, C, Z, levels=np.linspace(-top, top, 41), cmap=cmap, norm=TwoSlopeNorm(0, -top, top))
    b.contour(G, C, Z, levels=[-0.4, -0.2, 0.2, 0.4], colors="white", linewidths=1.0)
    b.contour(G, C, Z, levels=[0], colors=LILAC, linewidths=2.6)
    b.axhline(0.35, color=GRAY, ls=(0, (1.5, 2)), lw=1.5)
    b.plot(g, 0.35, "o", color=LILAC, ms=8, mec="white", mew=1, zorder=5)
    b.set(xlim=(0, 0.5), ylim=(0, 0.8), xlabel=r"$\gamma$, aversion to risk", ylabel="cost of the maintenance", title="(b) cost with minus cost without it")
    color_bar(fig, (9.75, 1.1, 0.16, 2.75), cmap, -top, top, "", ticks=[-0.5, -0.25, 0, 0.25, 0.5])
    key(fig, [line(CORAL, "without maintenance", 2.2), line(SKY, "with maintenance", 2.2), dots(LILAC, r"equal costs at $\gamma=0.130$", 8), line(LILAC, "equal costs", 2.6), line(GRAY, "the example in (a)", 1.5, (0, (1.5, 2)))], 5, 5.3, 0.36)
    finish(fig, "risk_sensitive_costs")


if __name__ == "__main__":
    for picture in (duality, golden_mean, first_order, three_phases, zero_temperature, neutral, remainder, estimation, risk):
        picture()
        print("drawn:", picture.__name__)
