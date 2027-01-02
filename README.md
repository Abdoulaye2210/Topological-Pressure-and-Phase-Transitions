# Topological pressure and phase transitions

The paper with its programs, data, tables and figures

> Abdoulaye Thiam, **The Convex-Analytic Structure of Topological Pressure, Variational Principles, Equilibrium States, and Phase Transitions in the Thermodynamic Formalism of Dynamical Systems**, preprint, January 2027. Part II of a six-part series on the thermodynamic formalism of hyperbolic dynamical systems.
>
> **[Open the paper (PDF, 106 pages)](paper/Thiam_2027_Part_II_Topological_Pressure_Equilibrium_States_and_Phase_Transitions.pdf)**

| | |
|:---|:---|
| **Comments** | 106 pages, 14 figures, 3 tables. Part II of a six-part series. This version of January 2027 is newer than the versions on arXiv |
| **Key words and phrases** | topological pressure, Legendre-Fenchel duality, equilibrium states, variational principle, phase transitions, strict convexity, countable Markov shifts |
| **Subjects** | Dynamical Systems (math.DS); Functional Analysis (math.FA); Mathematical Physics (math-ph) |
| **MSC classes** | 37D35, 82B05, 52A41, 37A35, 46A22 |
| **Cite as** | [arXiv:2604.17531](https://arxiv.org/abs/2604.17531) [math.DS] |
| **DOI** | [10.48550/arXiv.2604.17531](https://doi.org/10.48550/arXiv.2604.17531) |
| **ResearchGate** | [researchgate.net/publication/404203458](https://www.researchgate.net/publication/404203458) |
| **License** | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |

Author: Abdoulaye Thiam, School of Mathematics and Natural Sciences, Allen University, Columbia, SC 29204, USA, athiam@allenuniversity.edu

<p align="center"><img src="figures/three_phases.png" width="900" alt="Coexistence of three phases, the pressure as three planes, and the set of equilibrium states"></p>

**Figure 4.** Three phases. (a) The plane of the parameters $`(t_{1}, t_{2})`$: one equilibrium state in each open sector, two ergodic ones on each ray, three at the origin. (b) The graph of the pressure $`\log\,2 + \max(t_{1}, t_{2}, 0)`$ above this plane. (c) The set of all equilibrium states at the origin is a triangle.

## Abstract of the paper

We study the pressure of a continuous map of a compact metric space with finite topological entropy as a convex function of the potential. By the variational principle it is the Legendre-Fenchel transform of the negative entropy. From this identity we derive the classical theory: the conjugate of the pressure is the negative of the upper semicontinuous envelope of the entropy, the tangent functionals are invariant measures which include the equilibrium states, and first-order phase transitions are the points of non-differentiability. We then make the theory quantitative. If the entropy map is upper semicontinuous, the distance in the uniform norm from a potential to the potentials with prescribed ergodic equilibrium states is one half of the largest free energy defect of these measures. For Hölder potentials on mixing subshifts of finite type the remainder of the linear approximation of the pressure is a relative entropy, which we bound for perturbations of every size, and the second derivative of the pressure, the asymptotic variance, is bounded below by a power of the distance to the functions cohomologous to constants, with the best exponent for every potential. Hence potentials with close equilibrium states are almost cohomologous modulo constants. For countable Markov shifts we compute the conjugate of the Gurevich pressure and show that one of its tangent functionals is a measure exactly when the potential is positive recurrent. We also prove a universal variational principle for convex, monotone functionals which commute with adding constants and are invariant under adding coboundaries; it contains the classical, subadditive and relative ones. The results are applied to the estimation of a potential from one orbit and to risk-sensitive control. The constants are closed formulas, uniform on bounded sets of potentials, but far from sharp. This is Part II of a six-part series on the thermodynamic formalism of hyperbolic dynamical systems.

## What is computed here

The paper treats the topological pressure $`P(\varphi)`$ as a convex function of the potential $`\varphi`$. By the variational principle it is the Legendre-Fenchel transform of the negative entropy; equilibrium states are its tangent functionals, and phase transitions are the points where it is not differentiable. The programs compute the examples of the paper:

- the pressure, the mean, the asymptotic variance and the entropy spectrum for the potentials $`t\cdot 1_{[0]}`$ on the golden mean shift, in closed form;
- phase transitions: two and three coexisting phases, the limit of zero temperature, a map with a neutral fixed point, and renewal shifts with countably many states;
- the remainder of the linear approximation of the pressure, which is a relative entropy;
- the estimation of a potential from one orbit: exact error probabilities, best tests between two potentials, and posterior densities;
- risk-sensitive average costs of a machine with two maintenance regimes.

## Figures

<p align="center"><img src="figures/duality.png" width="900" alt="Pressure and entropy of the golden mean shift as conjugate convex functions"></p>

**Figure 1.** Duality between pressure and entropy for the golden mean shift, $`\psi = 1_{[0]}`$. (a) The pressure $`P(t\psi)`$, its tangent at $`t = 0`$ and its asymptotes. (b) The largest entropy $`H(a)`$ of an invariant measure with $`\int \psi\,d\mu = a`$. (c) The function $`P(t\psi) - ta - H(a)`$ is never negative, and it vanishes exactly on the curve $`a = a(t)`$ of the equilibrium states.

<p align="center"><img src="figures/golden_mean.png" width="900" alt="Pressure, mean and asymptotic variance for the potentials t 1_[0]"></p>

**Figure 2.** The potentials $`t\cdot 1_{[0]}`$ on the golden mean shift. (a) The pressure is the sum of the integral and of the entropy. (b) The mean $`a(t)`$, the first derivative of the pressure, increases from 1/2 to 1. (c) The asymptotic variance, the second derivative, is largest at $`t = \log\,2`$, where it is $`1/(6\sqrt{3}) = 0.0962`$.

<p align="center"><img src="figures/first_order_transition.png" width="900" alt="A pressure function with a corner and the entropy function with an affine piece"></p>

**Figure 3.** A first-order phase transition: two disjoint copies of the full shift on two symbols. (a) The pressure $`\log(1 + e^{t}) + \max(t, 0)`$ has a corner at $`t = 0`$ with the two supporting lines of slopes 1/2 and 3/2. (b) The corner corresponds to an interval on which the entropy function is affine; its points are the averages of all equilibrium states at $`t = 0`$.

*Figure 4 stands at the top of this page.*

<p align="center"><img src="figures/zero_temperature.png" width="900" alt="The equilibrium state moves to the side of a triangle when the temperature tends to zero"></p>

**Figure 5.** The limit $`\beta \to \infty`$ for the function $`\varphi`$ on the full shift on three symbols that is 1 on the symbols 0 and 1 and 0 on the symbol 2. (a) The free energy defect of the Bernoulli measures, which are the points of a triangle; it vanishes only at the equilibrium state. (b) Pressure and entropy tend to $`\log\,2`$, the residual entropy. (c) The measures of the three symbols.

<p align="center"><img src="figures/neutral_fixed_point.png" width="900" alt="A map with a neutral fixed point, one of its orbits, and the pressure of two renewal shifts"></p>

**Figure 6.** Transitions caused by a neutral fixed point. (a) The Manneville-Pomeau map with exponent 0.7 and 24 steps of an orbit. (b) The orbit returns to long stays near 0. (c) The pressure of $`\varphi + t\cdot 1_{[0]}`$ for two renewal shifts: with $`f_{n} = n^{-3}/\zeta(3)`$ it has a corner at $`t = 0`$, where the slope jumps from 0 to $`\zeta(3)/\zeta(2) = 0.7307\dots`$; with $`f_{n} = n^{-2}/\zeta(2)`$ it is differentiable but not analytic.

<p align="center"><img src="figures/remainder.png" width="900" alt="Remainder of the linear approximation of the pressure on logarithmic scales"></p>

**Figure 7.** The remainder $`P(\varphi + s\psi) - P(\varphi) - s\int \psi\,d\mu`$ divided by $`s^{2}`$, in three examples. For small $`s`$ it tends to one half of the asymptotic variance (3.69, 0.105 and 0.0447), for large $`s`$ it decreases like $`1/s`$.

<p align="center"><img src="figures/estimation.png" width="900" alt="Tests between two potentials and posterior densities of the parameter"></p>

**Figure 8.** Estimation of the parameter $`t`$ of the potentials $`t\cdot 1_{[0]}`$ from one orbit. (a) Relative entropies per unit time; the curves meet at $`t = 0.5025`$. (b) The exponent of the smallest error probability after $`n`$ observations decreases to 0.01188. (c), (d) The posterior density of $`t`$ after $`n`$ observations with the frequency $`\varphi/\sqrt{5}`$ of the symbol 0, and the normal densities with variance $`5\sqrt{5}/n`$.

<p align="center"><img src="figures/risk_sensitive_costs.png" width="900" alt="Risk-sensitive costs of two maintenance regimes"></p>

**Figure 9.** Risk-sensitive control (Example 10.6): a machine with or without maintenance. (a) The average costs as functions of the aversion $`\gamma`$ to risk, for a maintenance that costs 0.35. The mean cost $`(\gamma = 0)`$ is smaller without maintenance, but for $`\gamma > 0.130`$ maintenance is better. (b) The difference of the two costs for every cost of the maintenance.

## Tables

The program `check_tables.py` compares 55 numbers that are printed in the paper with the values computed here; all agree (`data/printed_and_computed.csv`).

The golden mean shift with the potentials $`t\cdot 1_{[0]}`$ (Table 1 of the paper):

| $`t`$ | pressure | mean $`a(t)`$ | asymptotic variance | entropy |
|---:|---:|---:|---:|---:|
| -2 | -0.8171 | 0.5905 | 0.0437 | 0.3638 |
| -1 | -0.2012 | 0.6451 | 0.0664 | 0.4439 |
| 0 | 0.4812 | 0.7236 | 0.0894 | 0.4812 |
| 1 | 1.2516 | 0.8180 | 0.0947 | 0.4335 |
| 2 | 2.1140 | 0.9027 | 0.0707 | 0.3085 |

Estimation of the parameter $`t = 0`$ from $`n`$ symbols: the probability that the error is at least $`\tau`$ (Table 3):

| $`\tau`$ | $`n`$ | exact probability | bound (68) | normal approximation |
|---:|---:|---:|---:|---:|
| 0.5 | 100 | 0.142 | 0.764 | 0.135 |
| 0.5 | 1000 | $`3.4 \cdot 10^{-6}`$ | $`4.7 \cdot 10^{-5}`$ | $`2.3 \cdot 10^{-6}`$ |
| 0.5 | 10000 | $`4.7 \cdot 10^{-47}`$ | $`1.7 \cdot 10^{-45}`$ | $`1.5 \cdot 10^{-50}`$ |
| 0.25 | 1000 | 0.0174 | 0.133 | 0.0181 |
| 0.25 | 10000 | $`1.3 \cdot 10^{-13}`$ | $`2.5 \cdot 10^{-12}`$ | $`7.6 \cdot 10^{-14}`$ |

The coefficient of $`s^{2}`$ in the remainder $`P(\varphi + s\psi) - P(\varphi) - s\int \psi\,d\mu`$ as $`s \to 0`$ (from Table 2):

|  | golden mean shift | Bernoulli, $`p = 0.7`$ | Ising, $`\beta = 1`$ |
|---|---:|---:|---:|
| upper bound, one eighth of the square of the oscillation of $`u`$ | 0.0655 | 0.125 | 8.80 |
| exact value, one half of the asymptotic variance | 0.0447 | 0.105 | 3.69 |

## Contents

| File | Contents |
|:---|:---|
| **[The paper (PDF)](paper/Thiam_2027_Part_II_Topological_Pressure_Equilibrium_States_and_Phase_Transitions.pdf)** | Version of January 2027, 106 pages |
| [`paper/figures/`](paper/figures/) | The 14 figures and the 3 tables of the paper as pictures |
| [`paper/programs/`](paper/programs/) | The programs that are named in the paper |
| [`paper/data/`](paper/data/) | What these programs print, and the coordinates of the curves in the figures of the paper |
| **Programs** |  |
| [`pressure.py`](pressure.py) | All computations: closed formulas for the golden mean shift, phase transitions, exact error probabilities, posterior densities, risk-sensitive costs |
| [`make_data.py`](make_data.py) | Writes the tables of `data/` |
| [`figures.py`](figures.py) | Draws the figures of `figures/` |
| [`plotstyle.py`](plotstyle.py) | Colours and letters of the figures |
| [`check_tables.py`](check_tables.py) | Compares the numbers printed in the paper with the computed values |
| **Data**, in the folder [`data/`](data/) |  |
| [`golden_mean_pressure.csv`](data/golden_mean_pressure.csv) | Pressure, mean, asymptotic variance and entropy for $`-6 \le t \le 6`$ |
| [`golden_mean_entropy_spectrum.csv`](data/golden_mean_entropy_spectrum.csv) | The function $`H(a)`$ |
| [`two_copies_pressure.csv`](data/two_copies_pressure.csv) | Pressure with a corner (two phases) |
| [`zero_temperature.csv`](data/zero_temperature.csv) | Pressure, entropy and measures for $`0 \le \beta \le 8`$ |
| [`renewal_pressure.csv`](data/renewal_pressure.csv) | Pressure of two renewal shifts |
| [`remainder.csv`](data/remainder.csv) | Remainder divided by $`s^{2}`$, three examples |
| [`estimation_errors.csv`](data/estimation_errors.csv) | Exact error probabilities, bounds and normal approximations |
| [`test_exponents.csv`](data/test_exponents.csv) | Exponents of the best tests, $`n = 50, \dots , 12800`$ |
| [`posterior_density.csv`](data/posterior_density.csv) | Posterior densities for 61 values of $`n`$ between 25 and 1600 |
| [`risk_sensitive_costs.csv`](data/risk_sensitive_costs.csv) | Average costs with and without maintenance |
| [`printed_and_computed.csv`](data/printed_and_computed.csv) | The printed numbers beside the computed ones |

## How to repeat the computations

```
pip install -r requirements.txt
python pressure.py            # prints the main numbers
python make_data.py           # writes data/ (a few seconds)
python figures.py             # draws figures/
python check_tables.py        # compares with the tables of the paper
```

## The six Parts

| Part | Title | Paper | Programs and data |
|---|---|---|---|
| I | Equivalent Characterizations, Limit Theorems, and Sharp Stability Estimates for Gibbs Measures on Subshifts of Finite Type with Explicit Constants | [PDF](https://github.com/Abdoulaye2210/Gibbs-Measures-Explicit-Constants/blob/main/paper/Thiam_2027_Part_I_Gibbs_Measures_on_Subshifts_of_Finite_Type.pdf) | [Gibbs-Measures-Explicit-Constants](https://github.com/Abdoulaye2210/Gibbs-Measures-Explicit-Constants) |
| II | The Convex-Analytic Structure of Topological Pressure, Variational Principles, Equilibrium States, and Phase Transitions in the Thermodynamic Formalism of Dynamical Systems | [PDF](paper/Thiam_2027_Part_II_Topological_Pressure_Equilibrium_States_and_Phase_Transitions.pdf) | this repository |
| III | From Uniform Hyperbolicity to Symbolic Dynamics through Shadowing, Markov Partitions, and the Coding of Axiom A Diffeomorphisms with Explicit Constants | [PDF](https://github.com/Abdoulaye2210/Shadowing-and-Markov-Partitions/blob/main/paper/Thiam_2027_Part_III_Shadowing_Markov_Partitions_and_Coding_of_Axiom_A_Diffeomorphisms.pdf) | [Shadowing-and-Markov-Partitions](https://github.com/Abdoulaye2210/Shadowing-and-Markov-Partitions) |
| IV | Transfer Operators with Spectral Gap, SRB Measures, the Pesin Formula, Volume Lemmas, and Sharp Stability Estimates for Axiom A Diffeomorphisms | [PDF](https://github.com/Abdoulaye2210/SRB-Measures-and-Transfer-Operators/blob/main/paper/Thiam_2027_Part_IV_Transfer_Operators_and_SRB_Measures_for_Axiom_A_Diffeomorphisms.pdf) | [SRB-Measures-and-Transfer-Operators](https://github.com/Abdoulaye2210/SRB-Measures-and-Transfer-Operators) |
| V | Statistical Limit Theorems for Axiom A Diffeomorphisms, from Exponential Mixing to the Central Limit Theorem, Large Deviations, and Concentration Inequalities | [PDF](https://github.com/Abdoulaye2210/Limit-Theorems-for-Axiom-A-Diffeomorphisms/blob/main/paper/Thiam_2027_Part_V_Statistical_Limit_Theorems_for_Axiom_A_Diffeomorphisms.pdf) | [Limit-Theorems-for-Axiom-A-Diffeomorphisms](https://github.com/Abdoulaye2210/Limit-Theorems-for-Axiom-A-Diffeomorphisms) |
| VI | Livšic Rigidity, Dimension and Multifractal Analysis, Conditional Measures, and Fluctuation Theorems with the Gallavotti-Cohen Symmetry for Axiom A Diffeomorphisms | [PDF](https://github.com/Abdoulaye2210/Multifractal-Analysis-and-Fluctuation-Theorems/blob/main/paper/Thiam_2027_Part_VI_Livsic_Rigidity_Multifractal_Analysis_and_Fluctuation_Theorems.pdf) | [Multifractal-Analysis-and-Fluctuation-Theorems](https://github.com/Abdoulaye2210/Multifractal-Analysis-and-Fluctuation-Theorems) |

## Citation

```bibtex
@misc{Thiam2026PartII,
  author = {Abdoulaye Thiam},
  title  = {The Convex-Analytic Structure of Topological Pressure, Variational Principles,
            Equilibrium States, and Phase Transitions in the Thermodynamic Formalism of
            Dynamical Systems},
  year   = {2026},
  note   = {Part II of a six-part series on the thermodynamic formalism of hyperbolic
            dynamical systems. Preprint, version of January 2027},
  doi    = {10.48550/arXiv.2604.17531},
  eprint = {2604.17531},
  archivePrefix = {arXiv}
}
```

© 2026 Abdoulaye Thiam. The paper, the programs, the data, the tables and the figures of this repository are under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0), see the file `LICENSE`. Everybody may use, change and share them, on the condition that the author is named.
