# 5. The Brusselator, an oscillating reaction

Four steps, A → X, 2X + Y → 3X, B + X → Y + D and X → E, with A and B held constant. In units that make all rate constants 1 the concentrations $x$, $y$ of X and Y follow

$$\dot x = a + x^2y - (b + 1)x, \qquad \dot y = bx - x^2y .$$

All quantities are dimensionless. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S13 — Small deviations from the steady state oscillate

**Statement.** The only steady state is $(a, b/a)$. Small deviations from it change as $e^{\sigma t}\cos\omega t$ with

$$\sigma = \tfrac12(b - 1 - a^2), \qquad \omega = \sqrt{a^2 - \sigma^2} \quad (|\sigma| < a) .$$

![Deviations below and above the onset](figures/brusselator-time.svg)

*Figure: $x$ against time for $a = 1$ from the same start, below the onset ($b = 1.8$) and above it ($b = 2.2$).*

**Assumptions and where they break.** The vessel is stirred, and A and B do not run out. In a real closed vessel they do, and the oscillation ends.

**Derivation.** The sum of the two equations gives $x = a$ and the second $y = b/a$. The Jacobian there is $\begin{pmatrix} b - 1 & a^2 \\ -b & -a^2\end{pmatrix}$ with the trace $b - 1 - a^2$ and the determinant $a^2$, and its eigenvalues are $\sigma \pm i\omega$ (Prigogine and Lefever 1968; Strogatz, section 8.3).

**Code.** `brusselator_derivative` in `src/brusselator.c` is the right-hand side, advanced by the Runge–Kutta step `ode_rk4` of `src/ode.c`. `brusselator_eigenvalue` is the formula. `brusselator_measured_growth` starts a run $10^{-8}$ beside the steady state and follows the maxima of $x$.

**Tests.** `test_brusselator_small_oscillations`: for $a = 0.5, 1, 2$ and $\sigma = \pm0.05$ the measured growth agrees within a relative $1 \times 10^{-5}$ and the frequency within $1 \times 10^{-6}$. A deviation of $10^{-8}$ on numbers of order 1 carries a rounding error of $10^{-8}$ of itself, which spread over 12 periods stays below these bounds; the step of 1/500 of a period adds $(2\pi/500)^4/120 = 2 \times 10^{-10}$.

## S14 — Oscillations begin at b = 1 + a²

**Statement.** The steady state is stable for $b < 1 + a^2$ and unstable for $b > 1 + a^2$. At

$$b_c = 1 + a^2$$

the pair of eigenvalues crosses the imaginary axis at $\pm ia$ (a Hopf bifurcation). The bifurcation is supercritical: below $b_c$ no oscillation survives, whatever the start.

![Measured growth rate against b](figures/brusselator-growth.svg)

*Figure: growth rate read off runs (dots) and $\tfrac12(b - 1 - a^2)$ (lines) for three values of $a$. The rate crosses zero at $b_c$.*

**Assumptions and where they break.** As in S13. Diffusion can destabilise the uniform state earlier (the Turing instability) when Y spreads much faster than X.

**Derivation.** The determinant is positive, so the sign of the trace decides. It vanishes at $b_c$.

**Code.** `brusselator_onset` in `src/brusselator.c` bisects for the $b$ at which the measured growth changes sign, without the formula; `brusselator_hopf` is the formula.

**Tests.** `test_brusselator_onset_is_at_the_hopf_point`: for $a = 0.5, 1, 2, 3$ the onset lies within a relative $1 \times 10^{-6}$ of $1 + a^2$. `test_brusselator_is_quiet_below_the_onset`: at $a = 1$, $b = 1.95$ a start far away, $(2.5, 1)$, ends within $1 \times 10^{-6}$ of the steady state after a time of 800, in which linear theory allows $e^{-20} = 2 \times 10^{-9}$.

## S15 — The amplitude grows from zero

**Statement.** Just above the onset $x$ oscillates about $a$ with the period $2\pi/a$ and the amplitude

$$\Delta x = 2a\,\sqrt{\frac{b - b_c}{2 + a^2}} .$$

On the limit cycle the mean of $x$ is exactly $a$ at any $b$.

![Amplitude above the onset](figures/brusselator-amplitude.svg)

*Figure: half the peak-to-peak height of $x$ for $a = 1$ against $b$, measured (dots) and from the formula (line). The formula holds near $b_c = 2$.*

![Limit cycles](figures/brusselator-cycle.svg)

*Figure: limit cycles for $a = 1$ and $b = 2.1$, 2.5 and 3, around their steady states.*

**Assumptions and where they break.** The amplitude formula is the first term in $b - b_c$; its relative error is of order $b - b_c$. Far above the onset the oscillation becomes a train of sharp pulses.

**Derivation.** On the plane of the two critical directions the motion reduces to $\dot z = (\sigma + i\omega)z - g|z|^2z$. For the Brusselator the standard projection gives $\operatorname{Re} g = (2 + a^2)/(2a^2)$ in units in which the amplitude of $x$ is $2|z|$, so $|z|^2 = \sigma/\operatorname{Re} g = (b - b_c)\,a^2/(2 + a^2)$ (Kuramoto 1984 reduces the Brusselator in this way; Kuznetsov, section 3.5, gives the projection formula, which was evaluated for $a = 0.5, 1, 2, 3$ and agrees with this expression). For the mean, add the two equations: $\dot x + \dot y = a - x$, and the left side averages to zero over a period.

**Code.** `brusselator_cycle` in `src/brusselator.c` runs until successive maxima agree within $10^{-12}$ and measures one period; `brusselator_onset_amplitude` is the formula.

**Tests.** `test_brusselator_amplitude_grows_as_a_square_root`: for $a = 0.5, 1, 2$ at $b - b_c = 0.001$ the amplitude is within 0.5 % of the formula and the period within 0.5 % of $2\pi/a$ (five times the distance from the onset); four times the distance doubles the amplitude within 2 %. `test_brusselator_mean_is_the_feed`: the mean is $a$ within $1 \times 10^{-8}$ for $b = 2.1, 3, 5$.

## References

- I. Prigogine and R. Lefever, "Symmetry breaking instabilities in dissipative systems. II", *Journal of Chemical Physics* 48 (1968) 1695–1700.
- Y. Kuramoto, *Chemical Oscillations, Waves, and Turbulence*, Springer, 1984.
- S. H. Strogatz, *Nonlinear Dynamics and Chaos*, Westview Press.
- Y. A. Kuznetsov, *Elements of Applied Bifurcation Theory*, Springer.
