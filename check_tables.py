"""Compares the numbers printed in the paper with the values computed here. Run:  python check_tables.py"""

import csv
import pathlib

import numpy as np
from scipy.special import zeta

import pressure as P

ROWS = []


def compare(place, quantity, printed, value):
    """`printed` is the number as in the paper; three dots at its end mean that the decimals are cut off, not rounded."""
    cut = printed.endswith("...")
    text = printed.removesuffix("...")
    mantissa, _, power = text.partition("e")
    unit = 10.0 ** (int(power or 0) - len(mantissa.partition(".")[2]))
    good = abs(value - float(text)) <= (1.0 if cut else 0.5) * unit * (1 + 1e-9)
    ROWS.append((place, quantity, printed, f"{value:.8g}", "yes" if good else "NO"))


if __name__ == "__main__":
    table = {-2: ("-0.8171", "0.5905", "0.0437", "0.3638"), -1: ("-0.2012", "0.6451", "0.0664", "0.4439"), 0: ("0.4812", "0.7236", "0.0894", "0.4812"),
             1: ("1.2516", "0.8180", "0.0947", "0.4335"), 2: ("2.1140", "0.9027", "0.0707", "0.3085")}
    for t, row in table.items():
        for what, text, value in zip(("pressure", "a(t)", "asymptotic variance", "entropy"), row, (P.pressure(t), P.mean(t), P.variance(t), P.entropy(P.mean(t)))):
            compare("Table 1", f"{what}, t = {t}", text, float(value))
    for name, bound, exact, u in (("golden mean", "0.0655", "0.0447", 1 / (1 + P.PHI**-2)), ("Bernoulli", "0.125", "0.105", 1.0), ("Ising", "8.80", "3.69", 2 / (1 - np.tanh(1)))):
        compare("Table 2", f"var_0(u)^2 / 8, {name}", bound, u * u / 8)
        compare("Table 2", f"exact value, {name}", exact, P.line(name, 0.0)[2] / 2)
    table = {(0.5, 100): ("0.142", "0.764", "0.135"), (0.5, 1000): ("3.4e-6", "4.7e-5", "2.3e-6"), (0.5, 10000): ("4.7e-47", "1.7e-45", "1.5e-50"),
             (0.25, 1000): ("0.0174", "0.133", "0.0181"), (0.25, 10000): ("1.3e-13", "2.5e-12", "7.6e-14")}
    for (tau, n), row in table.items():
        for what, text, f in zip(("exact probability", "bound (68)", "normal approximation"), row, (P.error_probability, P.error_bound, P.error_normal)):
            compare("Table 3", f"{what}, tau = {tau}, n = {n}", text, float(f(tau, n)))
    b = P.meeting_point()
    compare("Example 10.2", "b*", "0.5025", b)
    compare("Example 10.2", "exponent of the best tests", "0.01188", float(P.relative_entropy(0.0, b)))
    compare("Example 10.2", "-(1/n) log of the error, n = 1000", "0.01373", float(P.test_exponent(1000)))
    compare("Example 10.2", "-(1/n) log of the error, n = 10000", "0.01218", float(P.test_exponent(10000)))
    compare("Example 7.8", "zeta(3) / zeta(2)", "0.7307...", zeta(3) / zeta(2))
    compare("Section 8.5", "largest asymptotic variance", "0.0962", float(P.variance(np.log(2))))
    for what, text, value in (("mean cost without maintenance", "0.364", P.cost(0.0)), ("mean cost with maintenance", "0.422", P.cost(0.0, 0.35, 0.02)), ("gamma with equal costs", "0.130", P.equal_costs()),
                              ("cost at 0.2 without maintenance", "0.485", P.cost(0.2)), ("cost at 0.2 with maintenance", "0.452", P.cost(0.2, 0.35, 0.02)),
                              ("probability of a failure, worst law", "0.183", P.worst_law(0.2)[0]), ("mean cost, worst law", "0.620", P.worst_law(0.2)[1]), ("relative entropy, worst law", "0.0268", P.worst_law(0.2)[2])):
        compare("Example 10.6", what, text, float(value))
    with open(pathlib.Path(__file__).resolve().parent / "data" / "printed_and_computed.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["place in the paper", "quantity", "printed", "computed", "agrees"])
        w.writerows(ROWS)
    for r in ROWS:
        print(f"{r[0]:13s} {r[1]:45s} {r[2]:>10s} {r[3]:>15s}  {r[4]}")
    print(f"{sum(r[4] == 'yes' for r in ROWS)} of {len(ROWS)} printed numbers agree")
