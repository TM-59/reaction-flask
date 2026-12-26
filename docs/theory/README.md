# Theory handbook

Why the program is correct, from the repository alone: every law, theorem and numerical rule the code relies on, each stated in Markdown **with a figure**, the place in the code that implements it, and the test that checks it against theory within a stated tolerance.

- Units: concentrations in mol/L, time in s; a first-order rate constant in 1/s, a second-order one in L/(mol s).
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Reaction kinetics and rate laws](01-rate-laws.md) — the rate law and its numerical integration, the integrated first- and second-order laws, half-lives

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 rate law -da/dt = k a^n, Runge-Kutta integration"] --> S02["S02 first order: a = a0 exp(-kt)"]
    S01 --> S03["S03 second order: 1/a = 1/a0 + kt"]
    S02 --> S04["S04 half-lives: ln 2 / k and 1 / (k a0)"]
    S03 --> S04
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | Rate law $-\mathrm{d}a/\mathrm{d}t = k a^n$ integrated by the classical Runge–Kutta method with global error $O(\Delta t^4)$ | [1](01-rate-laws.md) | `figures/convergence.svg` | `src/kinetics.c#kinetics_rate`, `src/kinetics.c#kinetics_step`, `src/kinetics.c#kinetics_integrate` | `tests/test_kinetics.c#test_rk4_error_falls_as_dt_to_the_fourth` |
| S02 | First order: $a(t) = a_0 e^{-kt}$, so $\ln a$ falls linearly with slope $-k$ | [1](01-rate-laws.md) | `figures/concentration.svg`, `figures/first-order-log.svg` | `src/kinetics.c#kinetics_first_order` | `tests/test_kinetics.c#test_first_order_matches_integrated_law` |
| S03 | Second order: $1/a(t) = 1/a_0 + kt$, so $1/a$ rises linearly with slope $k$ | [1](01-rate-laws.md) | `figures/second-order-inverse.svg` | `src/kinetics.c#kinetics_second_order` | `tests/test_kinetics.c#test_second_order_matches_integrated_law` |
| S04 | Half-lives: $t_{1/2} = \ln 2 / k$ (first order, independent of $a_0$) and $t_{1/2} = 1/(k a_0)$ (second order, each half-life twice the one before) | [1](01-rate-laws.md) | `figures/half-life.svg` | `src/kinetics.c#kinetics_half_life`, `src/kinetics.c#kinetics_time_to_reach` | `tests/test_kinetics.c#test_first_order_half_life_does_not_depend_on_a0`, `tests/test_kinetics.c#test_second_order_half_life_is_one_over_k_a0` |

## Checks and tolerances

All runs use $k = 0.3$ (in 1/s or L/(mol s)) and the step $\Delta t = 0.01$ s unless stated.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_rk4_error_falls_as_dt_to_the_fourth` | both orders, $a_0 = 1$: observed order $\log_2(\varepsilon_{\Delta t} / \varepsilon_{\Delta t/2})$ of the error at $t = 20$ s for $\Delta t = 0.2, 0.1$ s | within 2.5 % of 4 |
| `test_first_order_matches_integrated_law` | $a_0 = 1$, $0 \le t \le 20$ s: largest relative difference from $a_0 e^{-kt}$; least-squares slope of $\ln a$ against $t$ | $1 \times 10^{-8}$; slope within $1 \times 10^{-8}$ of $-k$ (relative) |
| `test_second_order_matches_integrated_law` | $a_0 = 1$, $0 \le t \le 20$ s: largest relative difference from $1/(1/a_0 + kt)$; least-squares slope of $1/a$ against $t$ | $1 \times 10^{-8}$; slope within $1 \times 10^{-8}$ of $k$ (relative) |
| `test_first_order_half_life_does_not_depend_on_a0` | $a_0 = 0.1, 1, 10$: time for $a$ to fall to $a_0/2$, and from $a_0/2$ to $a_0/4$, against $\ln 2 / k$ | $1 \times 10^{-8}$ (relative) |
| `test_second_order_half_life_is_one_over_k_a0` | $a_0 = 0.5, 1, 2$: time to $a_0/2$ against $1/(k a_0)$; time from $a_0/2$ to $a_0/4$ against $2/(k a_0)$ | $1 \times 10^{-8}$ (relative) |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/kinetics.c#kinetics_slope` | the least-squares slope of $y$ against $x$, used to read $k$ off the straight-line plots |
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
