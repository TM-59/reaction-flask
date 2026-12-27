# 6. The Belousov–Zhabotinsky reaction and the Oregonator

Bromate oxidises malonic acid with a metal ion as catalyst, and the colour of the catalyst swings back and forth for hours. The Oregonator keeps five steps of its mechanism. With Tyson's scaling

$$\varepsilon\,\dot x = qy - xy + x(1 - x), \qquad \varepsilon'\,\dot y = -qy - xy + fz, \qquad \dot z = x - z,$$

$x$ is bromous acid, $y$ bromide and $z$ the oxidised catalyst; time is in units of $1/k_cB$, about 50 s in the example. The example is the mixture of the Scholarpedia article (0.06 M bromate, 0.02 M malonic acid, 0.8 M H⁺): $\varepsilon = 9.90 \times 10^{-3}$, $\varepsilon' = 1.98 \times 10^{-5}$, $q = 7.62 \times 10^{-5}$, $f = 1$. Because $\varepsilon'$ is tiny, bromide follows at once, $y = fz/(q + x)$, and two equations remain:

$$\varepsilon\,\dot x = F(x, z) \equiv x(1 - x) - fz\,\frac{x - q}{x + q}, \qquad \dot z = x - z .$$

Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S16 — The mixture oscillates between two values of f

**Statement.** The one steady state with positive concentrations is

$$x_0 = z_0 = \tfrac12\Bigl[1 - f - q + \sqrt{(1 - f - q)^2 + 4q(1 + f)}\Bigr] .$$

In the reduced model it is unstable, and the mixture oscillates, where $\partial F/\partial x = 1 - 2x_0 - 2qfx_0/(x_0 + q)^2 > \varepsilon$. That holds between a value of $f$ near 1/2 and one near $1 + \sqrt2$.

![Growth rate against f](figures/oregonator-window.svg)

*Figure: growth rate of small deviations against the stoichiometric factor $f$, from the eigenvalues (line) and read off runs (dots). At the kinks the eigenvalues become real and the deviations no longer oscillate.*

**Assumptions and where they break.** The bromate and the malonic acid do not run out, and the mixture is stirred. $f$ stands for the bromide set free per catalyst ion and is fitted, not measured.

**Derivation.** Setting the derivatives to zero gives $x^2 + (f + q - 1)x - q(1 + f) = 0$. The Jacobian of the reduced model has the trace $F_x/\varepsilon - 1$ and a positive determinant, so the sign of the trace decides (Field and Noyes 1974; Tyson 1985). For $q, \varepsilon \to 0$ the condition reads $x_0 = 1 - f < 1/2$ on one side, and on the other $x_0 = q(f + 1)/(f - 1)$ gives $f^2 - 2f - 1 < 0$.

**Code.** `oregonator_steady` and `oregonator_eigenvalue` in `src/oregonator.c` are the formulas, `oregonator_measured_growth` reads the rate off a run. The fast and slow times differ by up to $10^7$, so the runs use `stiff_step` of `src/stiff.c`: RODAS3, a linearly implicit method of order 3 with an error estimate of order 2 (Sandu et al. 1997).

**Tests.** `test_stiff_integrator`: on a stiff problem with the solution $(e^{-2t}, e^{-t})$ the order is 3 within 10 % and a tolerance of $10^{-9}$ per step ends within $1 \times 10^{-7}$. `test_oregonator_steady_state`: both forms of the model rest there. `test_oregonator_oscillates_between_two_values_of_f`: 0.2 % inside and outside of each end of the range the measured growth has the right sign and agrees with the trace within 1 %; the growth over one period is only a few per cent there, so the last digit of the maxima counts.

## S17 — The period comes from the slow branches

**Statement.** For $\varepsilon \to 0$ the oscillation jumps between the two branches of $F(x, z) = 0$ on which it is stable, $x$ near $q$ (reduced) and $x$ above 1/2 (oxidised), and spends its time creeping along them:

$$T = T_0 + c\,\varepsilon^{2/3} + O(\varepsilon\ln\varepsilon), \qquad T_0 = \int\frac{\mathrm dz}{x(z) - z} \text{ over both branches} .$$

$$c = \Omega\sum_{\text{folds}}\Bigl[\tfrac12F_z\,g\,F_{xx}\Bigr]^{-1/3}\Bigl(1 + \frac{|g|}{|g_\text{land}|}\Bigr), \qquad g = x - z, \quad \Omega = 2.33811 .$$

$g$ is taken at the fold where a branch ends and $g_\text{land}$ where the jump arrives. In the full model $T$ approaches the value of the reduced one linearly in $\varepsilon'$.

![Oscillation of the reaction](figures/oregonator-time.svg)

*Figure: $\log_{10}$ of the three concentrations in the full model for the mixture of the example.*

![Excess of the period over the relaxation limit](figures/oregonator-period.svg)

*Figure: $T - T_0$ against $\varepsilon$ on logarithmic axes, from runs (dots) and $c\,\varepsilon^{2/3}$ (line).*

**Assumptions and where they break.** The steady state must lie between the folds. The expansion needs $\varepsilon^{1/3} \ll 1$, which real mixtures ($\varepsilon \sim 0.01$) do not meet; there $T_0$ is only a rough guide.

**Derivation.** On a branch $\dot z = x(z) - z$ gives $T_0$. Near a fold $F \approx F_z\,g\,t + \tfrac12F_{xx}u^2$, so $\varepsilon\dot u$ obeys a Riccati equation, whose solution leaves the fold only at $\Omega$ times its time unit $[\varepsilon^2/(\tfrac12F_zgF_{xx})]^{1/3}$, $-\Omega$ being the first zero of the Airy function. During this delay $z$ moves on by $g$ times the delay, and that stretch has to be covered again on the other branch at the speed $g_\text{land}$. Applied to van der Pol's equation the rule gives $T = (3 - 2\ln2)\mu + 3\Omega\mu^{-1/3}$, the known result (Grasman 1987).

**Code.** `oregonator_relaxation_period` finds the folds and landing points on $z(x)$ and integrates by Simpson's rule; `oregonator_fold_coefficient` is $c$; `oregonator_cycle` runs either model onto its cycle.

**Tests.** `test_oregonator_period_scaling`: at $\varepsilon = 10^{-5}, 10^{-6}, 10^{-7}$ the ratio $(T - T_0)/c\,\varepsilon^{2/3}$ comes steadily closer to 1. The next terms, of order $\varepsilon\ln(1/\varepsilon)$ and $\varepsilon$, still make up $\varepsilon^{1/3}\ln(1/\varepsilon) = 7$ % at the smallest value, so they are eliminated from the three runs; what remains agrees with $c$ within 5 % (the terms after those are smaller by $\varepsilon^{2/3} = 5 \times 10^{-4}$ and are magnified by the elimination). `test_oregonator_reduction`: halving $\varepsilon'$ from $2 \times 10^{-7}$ halves the difference of the two models within 5 %.

## S18 — The speed of a chemical wave

**Statement.** With diffusion the reduced model reads $\partial_t x = F(x, z)/\varepsilon + D\,\nabla^2x$, $\partial_t z = x - z$. A front that oxidises a medium with the catalyst level $z$ moves at

$$v = C(z)\,\sqrt{D/\varepsilon}, \qquad C(z) < 2,$$

where $C$ is the one value for which $X'' + CX' + F(X, z) = 0$ connects the two stable states. $C$ falls with $z$: a wave is slower where the medium has not yet recovered from the one before. For $\varepsilon \to 0$ a wave in the resting medium moves at $C(z_0)$. Since $1/\varepsilon \propto [\mathrm{H^+}][\mathrm{BrO_3^-}]$, the speed grows as the square root of both concentrations.

![Front speed against the catalyst level](figures/oregonator-speed.svg)

*Figure: $C(z)$ from the travelling-wave equation (line) and from simulated fronts with the catalyst held fixed (dots), $q = 0.002$, $f = 3$.*

![Wave in an excitable medium](figures/oregonator-wave.svg)

*Figure: a wave with $\varepsilon = 0.01$, moving to the right through the resting medium: $x$ (red) and the catalyst $z$ (blue), which marks the slow recovery behind it.*

**Assumptions and where they break.** A flat front in one dimension; a curved one moves at $v - D/R$. The catalyst does not diffuse. The medium must be excitable ($f$ above the range of S16), or it oxidises by itself.

**Derivation.** With $\xi = (r - vt)\sqrt{1/\varepsilon D}$ the front is a steady solution of the ordinary equation above. For $x > q$, $F$ lies below $x(1 - x)$, whose fronts (Fisher's equation) have $C = 2$; a smaller $F$ gives a slower front. The front exists while $z$ lies between the two folds of S17: below the lower one the medium oxidises by itself, and near the upper one the front stops (Tyson and Fife 1980; Field and Noyes 1974b derived the square root and compared it with experiments).

**Code.** `oregonator_front_speed` shoots in the plane of $X$ and $-X'$, `oregonator_wave_speed` times a front in the medium advanced by `oregonator_medium_step`.

**Tests.** `test_oregonator_front_speed`: for $z = 0.004, 0.01, 0.03$ the two speeds agree within 0.5 %; the grid (0.2) changes the speed by about $0.2^2/12 = 0.3$ % and the time step (0.001) by 0.1 %. $C$ is below 2 and falls evenly over 100 levels between 0.004 and 0.0535. `test_oregonator_wave_speed`: with recovery on, the speeds at $\varepsilon = 0.002$ and 0.001 extrapolate linearly to $C(z_0)$ within 1 %.

## References

- R. J. Field and R. M. Noyes, "Oscillations in chemical systems. IV. Limit cycle behavior in a model of a real chemical reaction", *Journal of Chemical Physics* 60 (1974) 1877–1884.
- R. J. Field and R. M. Noyes, "Oscillations in chemical systems. V. Quantitative explanation of band migration in the Belousov–Zhabotinskii reaction", *Journal of the American Chemical Society* 96 (1974) 2001–2006 (1974b).
- J. J. Tyson and P. C. Fife, "Target patterns in a realistic model of the Belousov–Zhabotinskii reaction", *Journal of Chemical Physics* 73 (1980) 2224–2237.
- J. J. Tyson, "A quantitative account of oscillations, bifurcations, and traveling waves in the Belousov–Zhabotinskii reaction", in R. J. Field and M. Burger (eds.), *Oscillations and Traveling Waves in Chemical Systems*, Wiley, 1985.
- R. J. Field, "Oregonator", [*Scholarpedia* 2(5):1386](http://www.scholarpedia.org/article/Oregonator) (2007): the scaled equations and the parameters of the example.
- J. Grasman, *Asymptotic Methods for Relaxation Oscillations and Applications*, Springer, 1987.
- A. Sandu et al., "Benchmarking stiff ODE solvers for atmospheric chemistry problems II: Rosenbrock solvers", *Atmospheric Environment* 31 (1997) 3459–3472.
