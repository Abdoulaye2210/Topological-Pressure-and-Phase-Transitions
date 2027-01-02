# Part II: the paper

Abdoulaye Thiam, **The Convex-Analytic Structure of Topological Pressure, Variational Principles, Equilibrium States, and Phase Transitions in the Thermodynamic Formalism of Dynamical Systems**, preprint, January 2027.

**[PDF, 106 pages](Thiam_2027_Part_II_Topological_Pressure_Equilibrium_States_and_Phase_Transitions.pdf)**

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

Back to the [main page of the repository](../README.md), with the abstract and with colour figures of the same examples.

## Figures of the paper

<p align="center"><img src="figures/figure_01.png" width="720" alt="Figure 1 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_02.png" width="720" alt="Figure 2 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_03.png" width="720" alt="Figure 3 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_04.png" width="720" alt="Figure 4 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_05.png" width="720" alt="Figure 5 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_06.png" width="720" alt="Figure 6 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_06_zero_temperature.csv">figure_06_zero_temperature.csv</a></sub></p>

<p align="center"><img src="figures/figure_07.png" width="720" alt="Figure 7 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_07_renewal.csv">figure_07_renewal.csv</a></sub></p>

<p align="center"><img src="figures/figure_08.png" width="720" alt="Figure 8 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_09.png" width="720" alt="Figure 9 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_10.png" width="720" alt="Figure 10 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_10_remainder_quotients.csv">figure_10_remainder_quotients.csv</a></sub></p>

<p align="center"><img src="figures/figure_11.png" width="720" alt="Figure 11 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_11_chernoff.csv">figure_11_chernoff.csv</a></sub></p>

<p align="center"><img src="figures/figure_12.png" width="720" alt="Figure 12 of the paper with its caption"></p>

<p align="center"><sub>Coordinates of the curves: <a href="data/figure_12_posterior.csv">figure_12_posterior.csv</a></sub></p>

<p align="center"><img src="figures/figure_13.png" width="720" alt="Figure 13 of the paper with its caption"></p>

<p align="center"><img src="figures/figure_14.png" width="720" alt="Figure 14 of the paper with its caption"></p>

## Tables of the paper

<p align="center"><img src="figures/table_1.png" width="720" alt="Table 1 of the paper with its caption"></p>

<p align="center"><img src="figures/table_2.png" width="720" alt="Table 2 of the paper with its caption"></p>

<p align="center"><img src="figures/table_3.png" width="720" alt="Table 3 of the paper with its caption"></p>

## Programs

The programs are in the folder [`programs`](programs), and what they print is in the folder [`data`](data).

| Program | What it computes | Recorded run |
|---|---|---|
| `p2_verify.py` | Section 8, Figures 4, 8, 9, 13 and 14 (67 comparisons) | 67 of 67 checks pass, 33 of 33 printed values found in the source |
| `p2_quantitative.py` | Sections 7, 9 and 10, Tables 2 and 3 | ran to its end |
| `p2_graphs.py` | the points of Figures 6, 7 and 10 to 12, and the pressure of the example of Figure 5 | ran to its end |
| `p2_figures.py` | the picture files of the figures, with `figtools.py`, `threads.c`, `fields.c` and `surface_render.c` | all picture files equal to those of the paper |

`checks.py` and `graphs.py` are helper files.

A printed decimal is compared at the precision printed: a value that ends in an ellipsis must be a truncation of the computed value, any other value must be its rounding.

### How to run

```
cd programs
pip install -r requirements.txt
python p2_quantitative.py                  # one program, prints its results
python p2_graphs.py --write curves         # the points of the curves of the figures
FIGURES_OUT=pictures python p2_figures.py  # the picture files of the figures (needs GCC)
```

`p2_verify.py`, and `p2_graphs.py` without `--write`, compare their results with the numbers in the LaTeX source of the paper. They look for the file `Part_II.tex` in the folder that is named in the environment variable `SERIES_TEX_DIR`.

### Which function draws which figure

| Figure | Function | Picture files |
|---|---|---|
| 1 | `exposed` | `exposed.pdf` |
| 5 | `triple_point` | `triple_point.png` |
| 6 | `zero_temperature` | `free_energy_0.png` to `free_energy_3.png`, `bar_density_h.png` |
| 12 | `posterior` | `posterior_map.png`, `bar_density_v.png` |
| 13 | `maintenance` | `maintenance_map.png`, `bar_signed_v.png` |
| 14 | `fenchel_moreau` | `fenchel_moreau.pdf` |

## Data

**Coordinates of the curves.** Each file has the columns `curve`, `x` and `y`, or the two end points `x1`, `y1`, `x2`, `y2` of segments and the two corners of rectangles, with the numbers of the LaTeX drawing of the figure. They are the values on its axes, up to a change of unit in some figures.

| File | Figure | Curves | Points |
|---|---|---|---:|
| [`figure_06_zero_temperature.csv`](data/figure_06_zero_temperature.csv) | 6 | 2 | 122 |
| [`figure_07_renewal.csv`](data/figure_07_renewal.csv) | 7 | 2 | 84 |
| [`figure_10_remainder_quotients.csv`](data/figure_10_remainder_quotients.csv) | 10 | 3 | 147 |
| [`figure_11_chernoff.csv`](data/figure_11_chernoff.csv) | 11 | 4 | 252 |
| [`figure_12_posterior.csv`](data/figure_12_posterior.csv) | 12 | 3 | 233 |

**What the programs print.** [`p2_graphs.txt`](data/p2_graphs.txt), [`p2_quantitative.txt`](data/p2_quantitative.txt), [`p2_results.md`](data/p2_results.md), [`p2_verify.txt`](data/p2_verify.txt). The file `p2_results.md` has all comparisons one by one.

© 2027 Abdoulaye Thiam. The paper, the figures, the tables, the programs and the data are under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0). Everybody may use, change and share them, on the condition that the author is named.
