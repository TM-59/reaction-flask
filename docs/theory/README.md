# Theory handbook

Why the program is correct, from the repository alone: every law, theorem and numerical rule the code relies on, each stated in Markdown **with a figure**, the place in the code that implements it, and the test that checks it against theory within a stated tolerance.

- Units: concentrations in mol/L, time in s, energies in J/mol, temperatures in K; a first-order rate constant in 1/s, a second-order one in L/(mol s).
- Figures and the numbers quoted in the text are produced by the code itself: `make theory-figs` rewrites [figures/](figures/) and [figures/values.md](figures/values.md).
- `make theory-check` fails when a statement has no figure, a link or figure is broken, a referenced function or test no longer exists, or a public function is missing from the tables below.

## Pages

1. [Reaction kinetics and rate laws](01-rate-laws.md) — the rate law and its numerical integration, the integrated first- and second-order laws, half-lives
2. [The Arrhenius law](02-arrhenius.md) — the rate constant against temperature, the energies of colliding molecules
3. [Chemical equilibrium and Le Chatelier's principle](03-equilibrium.md) — the equilibrium constant and the approach to it, shifts after a disturbance, the effect of temperature
4. [Acid–base titration curves](04-titration.md) — the charge balance, the half-equivalence point, the jump and the buffer plateau
5. [The Brusselator, an oscillating reaction](05-brusselator.md) — small oscillations, the onset at $b = 1 + a^2$, the amplitude above it
6. [The Belousov–Zhabotinsky reaction and the Oregonator](06-oregonator.md) — the range of oscillation, the period of the relaxation oscillation, the speed of waves

## How the pieces depend on each other

```mermaid
flowchart TD
    S01["S01 rate law -da/dt = k a^n, Runge-Kutta integration"] --> S02["S02 first order: a = a0 exp(-kt)"]
    S01 --> S03["S03 second order: 1/a = 1/a0 + kt"]
    S02 --> S04["S04 half-lives: ln 2 / k and 1 / (k a0)"]
    S03 --> S04
    S02 --> S05["S05 Arrhenius law: ln k falls as Ea / RT"]
    S03 --> S05
    S06["S06 collisions above the threshold energy"] --> S05
    S01 --> S07["S07 forward and reverse rates balance at Q = K"]
    S07 --> S08["S08 Le Chatelier: shifts after a disturbance"]
    S05 --> S09["S09 van 't Hoff: K against temperature"]
    S07 --> S09
    S07 --> S10["S10 titration: the charges cancel"]
    S10 --> S11["S11 half-equivalence: pH = pKa"]
    S10 --> S12["S12 steepest at equivalence, buffer capacity"]
    S01 -. "Runge-Kutta for two species" .-> S13["S13 Brusselator: small deviations oscillate"]
    S13 --> S14["S14 onset of oscillation at b = 1 + a^2"]
    S14 --> S15["S15 amplitude grows as a square root"]
    S14 -. "same bifurcation" .-> S16["S16 Oregonator: oscillates between two values of f"]
    S16 --> S17["S17 period = T0 + c eps^(2/3)"]
    S16 --> S18["S18 waves of speed C sqrt(D / eps)"]
```

## Coverage: statement → page → figure → code → test

| ID | Statement | Page | Figure | Code | Test |
|---|---|---|---|---|---|
| S01 | Rate law $-\mathrm{d}a/\mathrm{d}t = k a^n$ integrated by the classical Runge–Kutta method with global error $O(\Delta t^4)$ | [1](01-rate-laws.md) | `figures/convergence.svg` | `src/kinetics.c#kinetics_rate`, `src/kinetics.c#kinetics_step`, `src/kinetics.c#kinetics_integrate` | `tests/test_kinetics.c#test_rk4_error_falls_as_dt_to_the_fourth` |
| S02 | First order: $a(t) = a_0 e^{-kt}$, so $\ln a$ falls linearly with slope $-k$ | [1](01-rate-laws.md) | `figures/concentration.svg`, `figures/first-order-log.svg` | `src/kinetics.c#kinetics_first_order` | `tests/test_kinetics.c#test_first_order_matches_integrated_law` |
| S03 | Second order: $1/a(t) = 1/a_0 + kt$, so $1/a$ rises linearly with slope $k$ | [1](01-rate-laws.md) | `figures/second-order-inverse.svg` | `src/kinetics.c#kinetics_second_order` | `tests/test_kinetics.c#test_second_order_matches_integrated_law` |
| S04 | Half-lives: $t_{1/2} = \ln 2 / k$ (first order, independent of $a_0$) and $t_{1/2} = 1/(k a_0)$ (second order, each half-life twice the one before) | [1](01-rate-laws.md) | `figures/half-life.svg` | `src/kinetics.c#kinetics_half_life`, `src/kinetics.c#kinetics_time_to_reach` | `tests/test_kinetics.c#test_first_order_half_life_does_not_depend_on_a0`, `tests/test_kinetics.c#test_second_order_half_life_is_one_over_k_a0` |
| S05 | $k = A e^{-E_a/RT}$, so $\ln k$ against $1/T$ is a line of slope $-E_a/R$ | [2](02-arrhenius.md) | `figures/arrhenius-plot.svg`, `figures/arrhenius-decay.svg` | `src/arrhenius.c#arrhenius_rate`, `src/arrhenius.c#arrhenius_energy`, `src/arrhenius.c#arrhenius_fit`, `src/arrhenius.c#arrhenius_measured_rate` | `tests/test_arrhenius.c#test_arrhenius_plot_is_a_line_of_slope_minus_ea_over_r`, `tests/test_arrhenius.c#test_arrhenius_parameters_are_recovered`, `tests/test_arrhenius.c#test_arrhenius_hydrogen_iodide` |
| S06 | Collisions above a threshold energy $E_0$ give $k \propto \sqrt{T}\,e^{-E_0/RT}$ and $E_a = E_0 + RT/2$ | [2](02-arrhenius.md) | `figures/arrhenius-energies.svg`, `figures/arrhenius-collision.svg` | `src/arrhenius.c#collision_cross_section`, `src/arrhenius.c#collision_rate` | `tests/test_arrhenius.c#test_collision_rate_is_an_exponential`, `tests/test_arrhenius.c#test_collision_activation_energy` |
| S07 | The rates of a reversible reaction balance at $Q = K = k_f/k_r$ from any start; small deviations decay as $e^{-t/\tau}$ | [3](03-equilibrium.md) | `figures/equilibrium-starts.svg` | `src/equilibrium.c#reaction_rate`, `src/equilibrium.c#reaction_step`, `src/equilibrium.c#reaction_run`, `src/equilibrium.c#reaction_relaxation` | `tests/test_equilibrium.c#test_equilibrium_does_not_depend_on_the_start`, `tests/test_equilibrium.c#test_equilibrium_relaxation_rate` |
| S08 | A disturbed equilibrium shifts so as to weaken the disturbance, back to $Q = K$ | [3](03-equilibrium.md) | `figures/equilibrium-disturbance.svg`, `figures/equilibrium-quotient.svg` | `src/equilibrium.c#equilibrium_shift`, `src/equilibrium.c#reaction_quotient` | `tests/test_equilibrium.c#test_equilibrium_shifts_against_the_disturbance`, `tests/test_equilibrium.c#test_equilibrium_shifts_with_the_volume` |
| S09 | Van 't Hoff: $\ln K$ against $1/T$ has the slope $-\Delta H/R$ | [3](03-equilibrium.md) | `figures/equilibrium-temperature.svg` | `src/equilibrium.c#van_t_hoff` | `tests/test_equilibrium.c#test_equilibrium_constant_follows_van_t_hoff` |
| S10 | $[\mathrm{H^+}]$ is the one positive root of the charge balance of acid, base and water | [4](04-titration.md) | `figures/titration-curves.svg` | `src/titration.c#titration_charge`, `src/titration.c#titration_ph` | `tests/test_titration.c#test_titration_matches_the_published_table`, `tests/test_titration.c#test_titration_balances_the_charges` |
| S11 | $\mathrm{pH} = \mathrm{p}K_a + \log_{10}([\mathrm{A^-}]/[\mathrm{HA}])$, so $\mathrm{pH} \approx \mathrm{p}K_a$ at half equivalence | [4](04-titration.md) | `figures/titration-half.svg` | `src/titration.c#henderson_hasselbalch`, `src/titration.c#titration_equivalence` | `tests/test_titration.c#test_titration_half_equivalence_is_pka`, `tests/test_titration.c#test_titration_half_equivalence_fails_when_dilute` |
| S12 | The curve is steepest at equivalence and flattest near $\mathrm{pH} = \mathrm{p}K_a$, where the buffer capacity is about $\frac{\ln 10}{4}C$ | [4](04-titration.md) | `figures/titration-slope.svg`, `figures/titration-buffer.svg` | `src/titration.c#titration_steepest`, `src/titration.c#buffer_capacity` | `tests/test_titration.c#test_titration_is_steepest_at_equivalence` |
| S13 | Small deviations from the steady state $(a, b/a)$ change as $e^{\sigma t}\cos\omega t$ with $\sigma = \frac12(b - 1 - a^2)$, $\omega = \sqrt{a^2 - \sigma^2}$ | [5](05-brusselator.md) | `figures/brusselator-time.svg` | `src/brusselator.c#brusselator_derivative`, `src/brusselator.c#brusselator_eigenvalue`, `src/brusselator.c#brusselator_measured_growth`, `src/ode.c#ode_rk4` | `tests/test_brusselator.c#test_brusselator_small_oscillations` |
| S14 | Oscillations begin at the Hopf bifurcation $b = 1 + a^2$, without hysteresis | [5](05-brusselator.md) | `figures/brusselator-growth.svg` | `src/brusselator.c#brusselator_hopf`, `src/brusselator.c#brusselator_onset` | `tests/test_brusselator.c#test_brusselator_onset_is_at_the_hopf_point`, `tests/test_brusselator.c#test_brusselator_is_quiet_below_the_onset` |
| S15 | Above the onset the amplitude of $x$ is $2a\sqrt{(b - b_c)/(2 + a^2)}$; the mean of $x$ is $a$ | [5](05-brusselator.md) | `figures/brusselator-amplitude.svg`, `figures/brusselator-cycle.svg` | `src/brusselator.c#brusselator_cycle`, `src/brusselator.c#brusselator_onset_amplitude` | `tests/test_brusselator.c#test_brusselator_amplitude_grows_as_a_square_root`, `tests/test_brusselator.c#test_brusselator_mean_is_the_feed` |
| S16 | The Oregonator's steady state is unstable where $1 - 2x_0 - 2qfx_0/(x_0 + q)^2 > \varepsilon$, between two values of $f$ | [6](06-oregonator.md) | `figures/oregonator-window.svg` | `src/oregonator.c#oregonator_full`, `src/oregonator.c#oregonator_reduced`, `src/oregonator.c#oregonator_steady`, `src/oregonator.c#oregonator_eigenvalue`, `src/oregonator.c#oregonator_measured_growth`, `src/stiff.c#stiff_try`, `src/stiff.c#stiff_step` | `tests/test_oregonator.c#test_stiff_integrator`, `tests/test_oregonator.c#test_oregonator_steady_state`, `tests/test_oregonator.c#test_oregonator_oscillates_between_two_values_of_f` |
| S17 | The period is $T_0 + c\,\varepsilon^{2/3}$ for small $\varepsilon$: the time on the slow branches and the delay at the folds | [6](06-oregonator.md) | `figures/oregonator-time.svg`, `figures/oregonator-period.svg` | `src/oregonator.c#oregonator_cycle`, `src/oregonator.c#oregonator_relaxation_period`, `src/oregonator.c#oregonator_fold_coefficient` | `tests/test_oregonator.c#test_oregonator_period_scaling`, `tests/test_oregonator.c#test_oregonator_reduction` |
| S18 | Waves move at $C(z)\sqrt{D/\varepsilon}$ with $C < 2$ from the travelling-wave equation | [6](06-oregonator.md) | `figures/oregonator-speed.svg`, `figures/oregonator-wave.svg` | `src/oregonator.c#oregonator_front_speed`, `src/oregonator.c#oregonator_medium_step`, `src/oregonator.c#oregonator_wave_speed` | `tests/test_oregonator.c#test_oregonator_front_speed`, `tests/test_oregonator.c#test_oregonator_wave_speed` |

## Checks and tolerances

The runs of the rate laws use $k = 0.3$ (in 1/s or L/(mol s)) and the step $\Delta t = 0.01$ s unless stated.

| Test | What is compared | Tolerance |
|---|---|---|
| `test_rk4_error_falls_as_dt_to_the_fourth` | both orders, $a_0 = 1$: observed order $\log_2(\varepsilon_{\Delta t} / \varepsilon_{\Delta t/2})$ of the error at $t = 20$ s for $\Delta t = 0.2, 0.1$ s | within 2.5 % of 4 |
| `test_first_order_matches_integrated_law` | $a_0 = 1$, $0 \le t \le 20$ s: largest relative difference from $a_0 e^{-kt}$; least-squares slope of $\ln a$ against $t$ | $1 \times 10^{-8}$; slope within $1 \times 10^{-8}$ of $-k$ (relative) |
| `test_second_order_matches_integrated_law` | $a_0 = 1$, $0 \le t \le 20$ s: largest relative difference from $1/(1/a_0 + kt)$; least-squares slope of $1/a$ against $t$ | $1 \times 10^{-8}$; slope within $1 \times 10^{-8}$ of $k$ (relative) |
| `test_first_order_half_life_does_not_depend_on_a0` | $a_0 = 0.1, 1, 10$: time for $a$ to fall to $a_0/2$, and from $a_0/2$ to $a_0/4$, against $\ln 2 / k$ | $1 \times 10^{-8}$ (relative) |
| `test_second_order_half_life_is_one_over_k_a0` | $a_0 = 0.5, 1, 2$: time to $a_0/2$ against $1/(k a_0)$; time from $a_0/2$ to $a_0/4$ against $2/(k a_0)$ | $1 \times 10^{-8}$ (relative) |
| `test_arrhenius_plot_is_a_line_of_slope_minus_ea_over_r` | $E_a = 180$ kJ/mol, 555 to 781 K, both orders: rate constants read off simulated decays, distance of $\ln k$ from the line and its slope against $-E_a/R$ | $1 \times 10^{-8}$; $1 \times 10^{-8}$ (relative) |
| `test_arrhenius_parameters_are_recovered` | $k$ against the law; $E_a$ and $A$ from the fit and from two points | $1 \times 10^{-12}$; $1 \times 10^{-10}$ and $1 \times 10^{-9}$ (relative) |
| `test_arrhenius_hydrogen_iodide` | $E_a$ from five measured rate constants of HI against the $183.05 \pm 3.68$ kJ/mol evaluated by Baulch et al. from the reverse reaction and the equilibrium constant | 3.68 kJ/mol, the stated uncertainty (2.0 %) |
| `test_collision_rate_is_an_exponential` | $E_0 = 180$ kJ/mol, 300 to 900 K: the integral over energies against the closed form | $1 \times 10^{-8}$ (relative) |
| `test_collision_activation_energy` | $E_0 = 20$ kJ/mol: $E_a$ from $k(T \pm 1$ K$)$ against $E_0 + RT/2$ | $1 \times 10^{-5}$ (relative) |
| `test_equilibrium_does_not_depend_on_the_start` | ester with $K = 4$ from five starts: concentrations against the exact fractions, $Q$ against 4 | $1 \times 10^{-10}$ (relative) |
| `test_equilibrium_relaxation_rate` | HI, deviation $10^{-5}$ mol/L: decay rate against $k_f([\mathrm{H_2}] + [\mathrm{I_2}]) + 4k_r[\mathrm{HI}]$ | $1 \times 10^{-4}$ (relative) |
| `test_equilibrium_shifts_against_the_disturbance` | HI with $K = 50$, four disturbances: direction; extent against the quadratic formula; $Q$ against 50 | exact; $1 \times 10^{-9}$; $1 \times 10^{-10}$ (relative) |
| `test_equilibrium_shifts_with_the_volume` | N₂O₄ at half the volume against the quadratic formula; net rate of compressed HI | $1 \times 10^{-10}$ (relative); $1 \times 10^{-15}$ mol/(L s) |
| `test_equilibrium_constant_follows_van_t_hoff` | N₂O₄, 260 to 360 K, Arrhenius rates: $Q$ at the end and the slope of $\ln Q$ against $1/T$ | $1 \times 10^{-9}$ (relative) |
| `test_titration_matches_the_published_table` | 0.1 M strong and acetic acid with 0.1 M NaOH: pH against 19 rows of the OpenStax table | 0.01 |
| `test_titration_balances_the_charges` | 101 points of the curve: residue of the cubic in $[\mathrm{H^+}]$ over the sum of its terms | $1 \times 10^{-12}$ |
| `test_titration_half_equivalence_is_pka` | $K_a = 10^{-4}$ to $10^{-8}$, 0.1 M: pH at half equivalence against $\mathrm{p}K_a$; the shift against the exact expression | 0.01; $1 \times 10^{-10}$ |
| `test_titration_half_equivalence_fails_when_dilute` | 0.001 M acetic acid: the shift | above 0.01 |
| `test_titration_is_steepest_at_equivalence` | steepest point against 25 mL; buffer capacity against the slope; its maximum against $\mathrm{p}K_a$ and $\frac{\ln 10}{4}C$ | 0.1 %; $1 \times 10^{-4}$; 0.01 and 0.2 % |
| `test_brusselator_small_oscillations` | $a = 0.5, 1, 2$, $\sigma = \pm0.05$: growth rate and frequency read off runs against the eigenvalues | $1 \times 10^{-5}$; $1 \times 10^{-6}$ (relative) |
| `test_brusselator_onset_is_at_the_hopf_point` | $a = 0.5, 1, 2, 3$: $b$ at which the measured growth changes sign against $1 + a^2$ | $1 \times 10^{-6}$ (relative) |
| `test_brusselator_is_quiet_below_the_onset` | $a = 1$, $b = 1.95$ from $(2.5, 1)$: distance from the steady state at $t = 800$ | $1 \times 10^{-6}$ |
| `test_brusselator_amplitude_grows_as_a_square_root` | $b - b_c = 0.001$: amplitude and period against the formulas; amplitude ratio at 0.004 and 0.001 against 2 | 0.5 %; 2 % |
| `test_brusselator_mean_is_the_feed` | $a = 1$, $b = 2.1, 3, 5$: mean of $x$ over a cycle against $a$ | $1 \times 10^{-8}$ (relative) |
| `test_stiff_integrator` | stiff problem with the solution $(e^{-2t}, e^{-t})$: observed order; error at a tolerance of $10^{-9}$ | within 10 % of 3; $1 \times 10^{-7}$ (relative) |
| `test_oregonator_steady_state` | $f = 0.6, 1, 3$: right-hand sides of both forms at $x_0$ | $1 \times 10^{-14}$ |
| `test_oregonator_oscillates_between_two_values_of_f` | 0.2 % inside and outside both ends of the range: sign and size of the growth rate read off runs | exact; 1 % |
| `test_oregonator_period_scaling` | $\varepsilon = 10^{-5}, 10^{-6}, 10^{-7}$: coefficient of $\varepsilon^{2/3}$ in $T - T_0$ against $c$ | 5 % |
| `test_oregonator_reduction` | $\varepsilon' = 2 \times 10^{-7}$ and $10^{-7}$: ratio of the differences in period from the reduced model against 2 | 5 % |
| `test_oregonator_front_speed` | $z = 0.004, 0.01, 0.03$ held fixed: speed of the simulated front against the travelling-wave equation | 0.5 % |
| `test_oregonator_wave_speed` | resting medium with recovery: speed extrapolated to $\varepsilon = 0$ against $C(z_0)$ | 1 % |

## Public functions that state no law

These are plumbing; they appear here so that the check can tell "not a law" from "forgotten".

| Function | What it is |
|---|---|
| `src/kinetics.c#kinetics_slope` | the least-squares slope of $y$ against $x$, used to read $k$ off the straight-line plots |
| `src/svg.c#svg_plot` | writes the line and point charts of this handbook (`make theory-figs`) |
