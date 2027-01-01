"""Computes the tables of the folder data/. Run:  python make_data.py"""

import csv
import pathlib

import numpy as np

import pressure as P

DATA = pathlib.Path(__file__).resolve().with_name("data")


def save(name, header, rows):
    DATA.mkdir(exist_ok=True)
    with open(DATA / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows([[v if isinstance(v, (str, int, np.integer)) else f"{v:.10g}" for v in r] for r in rows])
    print(f"data/{name}: {len(rows)} rows")


def golden_mean():
    t = np.round(np.arange(-6, 6.01, 0.05), 2)
    save("golden_mean_pressure.csv", ["t", "pressure", "mean", "asymptotic_variance", "entropy"], list(zip(t, P.pressure(t), P.mean(t), P.variance(t), P.entropy(P.mean(t)))))
    a = np.linspace(0.5, 1, 201)
    save("golden_mean_entropy_spectrum.csv", ["a", "H"], list(zip(a, P.entropy(a))))


def remainders():
    s = np.geomspace(0.01, 100, 161)
    save("remainder.csv", ["s"] + ["golden mean", "Bernoulli", "Ising"], list(zip(s, *(P.remainder(k, s) / s**2 for k in ("golden mean", "Bernoulli", "Ising")))))


def estimation():
    rows = [(tau, n, P.error_probability(tau, n), P.error_bound(tau, n), P.error_normal(tau, n)) for tau in (0.25, 0.5) for n in (100, 200, 400, 1000, 2000, 4000, 10000)]
    save("estimation_errors.csv", ["tau", "n", "exact_probability", "bound_68", "normal_approximation"], rows)
    save("test_exponents.csv", ["n", "exponent"], [(int(n), P.test_exponent(int(n))) for n in 50 * 2 ** np.arange(9)])
    t = np.round(np.linspace(-2, 2, 801), 4)
    n = np.unique(np.round(np.geomspace(25, 1600, 61)).astype(int))
    d = np.array([P.posterior(int(k), t) for k in n])
    save("posterior_density.csv", ["t"] + [f"n={k}" for k in n], [(a, *(0.0 if v < 1e-12 else v for v in r)) for a, r in zip(t[200:601], d.T[200:601])])


def transitions():
    t = np.round(np.arange(-3, 3.001, 0.05), 2)
    save("two_copies_pressure.csv", ["t", "pressure"], list(zip(t, P.two_copies(t))))
    b = np.round(np.arange(0, 8.001, 0.05), 2)
    p, h, m = P.zero_temperature(b)
    save("zero_temperature.csv", ["beta", "pressure_minus_beta", "entropy", "measure_of_0", "measure_of_2"], list(zip(b, p, h, m, 1 - 2 * m)))
    q = np.r_[0, np.geomspace(1e-7, 1.4, 160)]
    rows = [(v, 0.0 if v == 0 else P.renewal(v, 3), 0.0 if v == 0 else P.renewal(v, 2)) for v in q]
    save("renewal_pressure.csv", ["pressure", "t_for_f_n=n^-3/zeta(3)", "t_for_f_n=n^-2/zeta(2)"], rows)


def costs():
    g = np.round(np.arange(0, 0.5001, 0.005), 3)
    save("risk_sensitive_costs.csv", ["gamma", "without_maintenance", "with_maintenance"], list(zip(g, P.cost(g), P.cost(g, 0.35, 0.02))))


if __name__ == "__main__":
    for job in (golden_mean, remainders, estimation, transitions, costs):
        job()
