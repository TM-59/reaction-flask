# 1. Reaction kinetics and rate laws

One reactant A is used up by an irreversible reaction whose rate depends only on its concentration $a = [\mathrm{A}]$. Concentrations are in mol/L and time in s. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S01 — The rate law and its numerical integration

**Statement.** For a reaction of order $n$ in A the rate law is

$$-\frac{\mathrm{d}a}{\mathrm{d}t} = k\,a^n , \qquad a(0) = a_0 ,$$

with $k > 0$ the rate constant ($n = 1$: unit 1/s, e.g. a unimolecular decomposition; $n = 2$: unit L/(mol s), e.g. $2\mathrm{A} \to$ products). The program integrates this equation numerically with the classical fourth-order Runge–Kutta method, whose global error at a fixed time falls as $\Delta t^4$:

$$k_1 = f(a), \; k_2 = f(a + \tfrac{\Delta t}{2} k_1), \; k_3 = f(a + \tfrac{\Delta t}{2} k_2), \; k_4 = f(a + \Delta t\, k_3), \qquad a \leftarrow a + \tfrac{\Delta t}{6}(k_1 + 2k_2 + 2k_3 + k_4),$$

with $f(a) = -k a^n$.

![Error of the integration against the step](figures/convergence.svg)

*Figure: $\log_{10}$ of the relative error at $t = 20$ s against $\log_{10} \Delta t$ for both orders (dots), with lines of slope 4 through the smallest step. The dots lie on the slope-4 lines over the whole range; see [figures/values.md](figures/values.md) for the numbers.*

**Assumptions and where they break.** The reaction is irreversible, the volume and temperature are constant (so $k$ is constant) and the mixture is uniform. Real reactions with a reverse step approach an equilibrium instead of zero; at very small $\Delta t$ the error stops falling because of rounding ($\approx 10^{-16}$ per step).

**Derivation.** The method agrees with the Taylor series of the exact solution through the $\Delta t^4$ term, so the error made in one step is $O(\Delta t^5)$; summed over $t/\Delta t$ steps the error at a fixed time is $O(\Delta t^4)$. Halving the step therefore divides the error by $2^4 = 16$, and the observed order $\log_2(\varepsilon_{\Delta t}/\varepsilon_{\Delta t/2})$ tends to 4.

**Code.** `kinetics_rate` in `src/kinetics.c` evaluates $k a^n$; `kinetics_step` takes one Runge–Kutta step; `kinetics_integrate` fills the concentrations on the grid $t_i = i\,\Delta t$.

**Tests.** `test_rk4_error_falls_as_dt_to_the_fourth` measures the error at $t = 20$ s for $\Delta t = 0.2$ s and $0.1$ s against the exact laws of S02 and S03 and requires the observed order within 2.5 % of 4 for both orders.

## S02 — The integrated first-order law

**Statement.** For $n = 1$,

$$a(t) = a_0\,e^{-kt}, \qquad \ln a(t) = \ln a_0 - k t ,$$

so a plot of $\ln a$ against $t$ is a straight line of slope $-k$.

![Concentration against time](figures/concentration.svg)

*Figure: the integrated laws of S02 and S03 (lines) and the numerical solution (dots, every 2 s) for $k = 0.3$ and $a_0 = 1$ mol/L. With the same initial rate the second-order reaction slows down sooner, because its rate falls with the square of the concentration.*

![ln a against time](figures/first-order-log.svg)

*Figure: $\ln(a/a_0)$ of the first-order run against $t$; the numerical solution (dots) lies on the line of slope $-k$.*

**Assumptions and where they break.** As in S01. Also used for radioactive decay, where $k$ is the decay constant and the law holds for a large number of nuclei.

**Derivation.** Separate the variables: $\mathrm{d}a / a = -k\,\mathrm{d}t$, integrate from $0$ to $t$: $\ln a - \ln a_0 = -kt$.

**Code.** `kinetics_first_order` in `src/kinetics.c` evaluates the law; `kinetics_slope` fits the straight line.

**Tests.** `test_first_order_matches_integrated_law`: with $\Delta t = 0.01$ s the numerical solution must stay within a relative $1 \times 10^{-8}$ of $a_0 e^{-kt}$ for $0 \le t \le 20$ s, and the least-squares slope of $\ln a$ against $t$ must be $-k$ within a relative $1 \times 10^{-8}$.

## S03 — The integrated second-order law

**Statement.** For $n = 2$,

$$\frac{1}{a(t)} = \frac{1}{a_0} + k t, \qquad a(t) = \frac{a_0}{1 + k a_0 t} ,$$

so a plot of $1/a$ against $t$ is a straight line of slope $k$.

![1/a against time](figures/second-order-inverse.svg)

*Figure: $1/a$ of the second-order run against $t$; the numerical solution (dots) lies on the line of slope $k$. Plotting $\ln a$ instead would give a curve, which is how the order is read off measured data.*

**Assumptions and where they break.** As in S01. The law also covers $\mathrm{A} + \mathrm{B} \to$ products with equal initial concentrations $[\mathrm{A}]_0 = [\mathrm{B}]_0$; with unequal ones the integrated law is different (a later model).

**Derivation.** Separate the variables: $\mathrm{d}a / a^2 = -k\,\mathrm{d}t$, integrate: $-1/a + 1/a_0 = -kt$.

**Code.** `kinetics_second_order` in `src/kinetics.c` evaluates the law; `kinetics_slope` fits the straight line.

**Tests.** `test_second_order_matches_integrated_law`: with $\Delta t = 0.01$ s the numerical solution must stay within a relative $1 \times 10^{-8}$ of $a_0/(1 + k a_0 t)$ for $0 \le t \le 20$ s, and the least-squares slope of $1/a$ against $t$ must be $k$ within a relative $1 \times 10^{-8}$.

## S04 — Half-lives

**Statement.** The half-life $t_{1/2}$ is the time for $a$ to fall from a value to half of it:

$$n = 1: \; t_{1/2} = \frac{\ln 2}{k} \quad \text{(the same from every starting concentration)}, \qquad n = 2: \; t_{1/2} = \frac{1}{k a_0} .$$

For second order, the next half-life (from $a_0/2$ to $a_0/4$) is $2/(k a_0)$, twice the first.

![Half-life against initial concentration](figures/half-life.svg)

*Figure: half-lives measured on the numerical solution (dots) and the formulas (lines) against $a_0$ for $k = 0.3$. The first-order half-life is flat; the second-order one falls as $1/a_0$.*

**Assumptions and where they break.** As in S01. A constant half-life is the signature of first order; a half-life that doubles from one halving to the next is the signature of second order.

**Derivation.** Put $a = a_0/2$ in S02: $\ln 2 = k t_{1/2}$. Put $a = a_0/2$ in S03: $2/a_0 - 1/a_0 = k t_{1/2}$. Starting the second-order law again from $a_0/2$ gives $1/(k\,a_0/2) = 2/(k a_0)$.

**Code.** `kinetics_half_life` in `src/kinetics.c` evaluates the formulas; `kinetics_time_to_reach` integrates until $a$ falls to a given level and places the crossing inside the last step by cubic Hermite interpolation (it uses $a$ and $\mathrm{d}a/\mathrm{d}t$ at both ends of the step, so its error is $O(\Delta t^4)$ like the integration).

**Tests.** `test_first_order_half_life_does_not_depend_on_a0` (for $a_0 = 0.1, 1, 10$ the first and the second half-life equal $\ln 2/k$ within a relative $1 \times 10^{-8}$) and `test_second_order_half_life_is_one_over_k_a0` (for $a_0 = 0.5, 1, 2$ the first half-life equals $1/(k a_0)$ and the second $2/(k a_0)$ within a relative $1 \times 10^{-8}$).
