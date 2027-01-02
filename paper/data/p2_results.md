# Part II: verification of the numerical values

| Where | Quantity | Printed | Computed | Verdict |
|---|---|---|---|---|
| Sec. 8.2 | lambda(t)^2 = e^t (lambda(t) + 1) |  | SymPy | OK |
| Sec. 8.2 | characteristic polynomial of L(t) is lambda^2 - e^t lambda - e^t |  | SymPy | OK |
| Prop. 8.1 | P'(t) = (lambda+1)/(lambda+2) |  | SymPy | OK |
| Prop. 8.1 | P''(t) = lambda(lambda+1)/(lambda+2)^3 |  | SymPy | OK |
| Prop. 8.1 | lambda(lambda+1)/(lambda+2)^3 = a(1-a)(2a-1) with a = (lambda+1)/(lambda+2) |  | SymPy | OK |
| Prop. 8.2 | e^{t(a)} = lambda^2/(lambda+1) with lambda = (2a-1)/(1-a) |  | SymPy | OK |
| Prop. 8.2 | P(phi_{t(a)}) - t(a) a = H(a) |  | SymPy | OK |
| Prop. 8.2 | a(t(a)) = a at five values of a |  | mpmath, 50 digits | OK |
| Prop. 8.2 | inf_t {P(phi_t) - t a} = H(a) at three values of a |  | findroot, 50 digits | OK |
| Sec. 8.1 | phi^2 = phi + 1, 2 phi - 1 = sqrt5, phi + 2 = sqrt5 phi |  | mpmath | OK |
| Sec. 8.2 and summary | log phi | 0.4812 | 0.481211825059603 | OK |
| Summary | phi | 1.6180 | 1.61803398874989 | OK |
| Sec. 8.4 and summary | mu_0([0]) = phi/sqrt5 = (5+sqrt5)/10 | 0.7236 | 0.723606797749979 | OK |
| Sec. 8.4 | (phi+1)/(phi+2) = phi/sqrt5 = (5+sqrt5)/10 |  | mpmath | OK |
| Sec. 8.5 and summary | xi^2 = 1/(5 sqrt5) | 0.08944 | 0.0894427190999916 | OK |
| Sec. 8.5 | pi_1 pi_2 = 1/5 and (1/5)(1 - 2phi^{-2}/(1+phi^{-2})) = 1/(5 sqrt5) |  | mpmath | OK |
| Sec. 8.4 | stationary vector (phi/sqrt5, 1/(sqrt5 phi)) of p_11 = 1/phi, p_12 = phi^{-2}, p_21 = 1 |  | mpmath | OK |
| Table 1 | t = -2.0: P(phi_t) | -0.8171 | -0.817082028835868 | OK |
| Table 1 | t = -2.0: a(t) | 0.5905 | 0.590452413408082 | OK |
| Table 1 | t = -2.0: xi^2 | 0.0437 | 0.0437461087011484 | OK |
| Table 1 | t = -2.0: H(a(t)) = P - t a | 0.3638 | 0.363822797980295 | OK |
| Table 1 | t = -2.0: P - t a equals the closed formula H(a) |  | mpmath | OK |
| Table 1 | t = -1.0: P(phi_t) | -0.2012 | -0.201200742915759 | OK |
| Table 1 | t = -1.0: a(t) | 0.6451 | 0.645106692127635 | OK |
| Table 1 | t = -1.0: xi^2 | 0.0664 | 0.0664426269460947 | OK |
| Table 1 | t = -1.0: H(a(t)) = P - t a | 0.4439 | 0.443905949211876 | OK |
| Table 1 | t = -1.0: P - t a equals the closed formula H(a) |  | mpmath | OK |
| Table 1 | t = 0.0: P(phi_t) | 0.4812 | 0.481211825059603 | OK |
| Table 1 | t = 0.0: a(t) | 0.7236 | 0.723606797749979 | OK |
| Table 1 | t = 0.0: xi^2 | 0.0894 | 0.0894427190999916 | OK |
| Table 1 | t = 0.0: H(a(t)) = P - t a | 0.4812 | 0.481211825059603 | OK |
| Table 1 | t = 0.0: P - t a equals the closed formula H(a) |  | mpmath | OK |
| Table 1 | t = 1.0: P(phi_t) | 1.2516 | 1.25157789855114 | OK |
| Table 1 | t = 1.0: a(t) | 0.8180 | 0.818044680505621 | OK |
| Table 1 | t = 1.0: xi^2 | 0.0947 | 0.0946803628148984 | OK |
| Table 1 | t = 1.0: H(a(t)) = P - t a | 0.4335 | 0.433533218045519 | OK |
| Table 1 | t = 1.0: P - t a equals the closed formula H(a) |  | mpmath | OK |
| Table 1 | t = 2.0: P(phi_t) | 2.1140 | 2.11400149680632 | OK |
| Table 1 | t = 2.0: a(t) | 0.9027 | 0.902736155654027 | OK |
| Table 1 | t = 2.0: xi^2 | 0.0707 | 0.0707233597157961 | OK |
| Table 1 | t = 2.0: H(a(t)) = P - t a | 0.3085 | 0.308529185498269 | OK |
| Table 1 | t = 2.0: P - t a equals the closed formula H(a) |  | mpmath | OK |
| Figure 4(a) | the graph of P(t psi) = log(1 + e^t) + max{t, 0}, to 4 decimals |  | max deviation 4.99e-5 | OK |
| Figure 4(b) | the graph of H, to 4 decimals |  | max deviation 4.72e-5 | OK |
| Figure 4 | log 2 (value at the corner and on the segment) | 0.693147 | 0.693147180559945 | OK |
| Sec. 4.2 and Figure 4(a) | the left and right derivatives at t = 0 are 1/2 and 3/2; the supporting lines drawn are log 2 + t/2 and log 2 + 3t/2 |  | 0.5 and 1.5 | OK |
| Sec. 4.2 | H(a) = inf_t {P(t psi) - t a} at seven values of a, with H(a) = -(a-1)log(a-1) - (2-a)log(2-a) on [3/2, 2] |  | closed-form minimizers, checked against neighbouring t | OK |
| Figure 8 | the graph of t a(t), to 4 decimals |  | max deviation 4.95e-5 | OK |
| Figure 8 | the graph of h(mu_t) = P(phi_t) - t a(t), to 4 decimals |  | max deviation 4.97e-5 | OK |
| Figure 8 | the graph of P(phi_t) = log lambda(t), to 4 decimals |  | max deviation 4.94e-5 | OK |
| Figure 8 | the marked point is (0, log phi), where P(phi_0) = h(mu_0) is the largest entropy |  | 0.4812 | OK |
| Figure 9(a) | the graph of a(t) = mu_t([0]), to 4 decimals |  | max deviation 4.88e-5 | OK |
| Figure 9(b) | the graph of xi^2(t), to 5 decimals |  | max deviation 4.97e-6 | OK |
| Sec. 8.5 (after Figure 8) | d/da a(1-a)(2a-1) = -6a^2 + 6a - 1, zero in (1/2,1) only at a_* = (3+sqrt3)/6; a_*(1-a_*) = 1/6, (2a_*-1)^2 = 1/3 |  | SymPy | OK |
| Sec. 8.5 | t(a_*) = log((2a_*-1)^2/(a_*(1-a_*))) = log 2 and xi^2 is largest there, with value 1/(6 sqrt3) |  | xi^2(log 2) = 0.0962250448649376 | OK |
| Sec. 8.5 and Figure 9 | 1/(6 sqrt3) | 0.0962 | 0.0962250448649376 | OK |
| Figure 9(b) | the diamond: xi^2 at t = log 2 | 0.096225 | 0.0962250448649376 | OK |
| Figure 9(b) | the diamond: t = log 2 | 0.693147 | 0.693147180559945 | OK |
| Figure 9(a) | a(0) = phi/sqrt5 | 0.7236 | 0.723606797749979 | OK |
| Figure 9(a) | a(t) increases from 1/2 to 1 |  | limits at -80 and 80, positive derivative | OK |
| Figure 13 | the graphs of the two functions Lambda (41 and 41 points), to 4 decimals |  | max deviation 4.99e-5 | OK |
| Figure 13 | the crossing gamma_* | 0.130241 | 0.1302413182555 | OK |
| Figure 13 | the common value at gamma_* | 0.440051 | 0.440050988773976 | OK |
| Figure 13 | the mean cost without maintenance | 0.363636 | 0.363636363636364 | OK |
| Figure 13 | the mean cost with maintenance | 0.421569 | 0.42156862745098 | OK |
| Figure 13 | these four numbers are the coordinates of the marks |  | found in the drawing | OK |
| Figure 14 | both lines lie below f on dom(f) = [-1.5, 1.8]; the first passes above (x_0, t_0) = (0.9, 0.4), the second above (x_2, t_2) = (2.2, 2.3); the vertical line x = 2 separates dom(f) from x_2 |  | line 1 at 0.9: 1.0; line 2 at 2.2: 2.437 | OK |

67 checks: 67 OK, 0 to look at.
