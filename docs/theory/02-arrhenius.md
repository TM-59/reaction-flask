# 2. The Arrhenius law

How fast a reaction runs at another temperature. Energies are in J/mol, temperatures in K and $R = 8.314462618$ J/(mol K). The example is the decomposition of hydrogen iodide, 2 HI → H₂ + I₂, a second-order reaction with rate constants measured between 555 and 781 K. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S05 — The rate constant grows as exp(−Eₐ/RT)

**Statement.**

$$k(T) = A\,e^{-E_a/RT}, \qquad \ln k = \ln A - \frac{E_a}{R}\,\frac1T .$$

Plotted against $1/T$, $\ln k$ is a straight line of slope $-E_a/R$. Two rate constants give $E_a = R\,\ln(k_2/k_1)\,/\,(1/T_1 - 1/T_2)$.

![Arrhenius plot of hydrogen iodide](figures/arrhenius-plot.svg)

*Figure: measured rate constants of the decomposition of HI (dots, OpenStax), the least-squares line through them, and rate constants read off decays simulated with the $A$ and $E_a$ of that line (blue dots).*

![Decay at three temperatures](figures/arrhenius-decay.svg)

*Figure: the simulated decays behind three of those points.*

**Assumptions and where they break.** $A$ and $E_a$ do not depend on temperature and one step limits the rate. Over wide ranges $A$ varies slowly (S06). Tunnelling at low temperature, a change of mechanism and enzymes that unfold all bend the line.

**Derivation.** Arrhenius (1889) wrote the temperature dependence of $k$ in the form van 't Hoff had found for equilibrium constants, $\mathrm{d}\ln k/\mathrm{d}T = E_a/RT^2$; integration gives the law. S06 gives the reason in terms of molecules.

**Code.** `arrhenius_rate` in `src/arrhenius.c` is the law and `arrhenius_fit` and `arrhenius_energy` invert it. `arrhenius_measured_rate` goes the way of an experiment: it runs the decay of S01 at one temperature for three half-lives in 400 steps and takes the slope of $\ln a$ or $1/a$ against time.

**Tests.** `test_arrhenius_plot_is_a_line_of_slope_minus_ea_over_r`: for both orders and five temperatures the points stay within $1 \times 10^{-8}$ of the line and its slope within a relative $1 \times 10^{-8}$ of $-E_a/R$; the bound is that of S02 and S03 on the integrator, whose error here is about $10^{-11}$. `test_arrhenius_parameters_are_recovered` checks the fit. `test_arrhenius_hydrogen_iodide`: the least-squares slope through the five measured points against the $183.05 \pm 3.68$ kJ/mol that Baulch et al. (1981) recommend for 400 to 800 K; the tolerance is the uncertainty they state, 2.0 %. The two values are independent: the rate constants in the table are Bodenstein's direct measurements of the decomposition (1899), and the evaluation goes through the reverse reaction, H₂ + I₂ → 2 HI, as measured by Sullivan and by Rosenbaum and Hogness, and the equilibrium constant.

The fit gives 185.31 kJ/mol, 1.2 % above the evaluated value and inside its uncertainty. Two other numbers do not agree this well. The textbook that prints the five rate constants gives 180 kJ/mol, 2.9 % below the fit, because it rounds the slope of −22 300 K to −2.2 × 10⁴ K and the energy to two digits. Graven (1956) measured 206 kJ/mol between 873 and 1050 K, where the evaluation finds that free hydrogen and iodine atoms carry most of the reaction; its recommendation ends at 800 K.

## S06 — Where the exponential comes from

**Statement.** Molecules that react when they meet with at least the energy $E_0$ along the line of their centres have the reactive cross-section $\sigma(E) = \pi d^2(1 - E_0/E)$ for $E > E_0$ and zero below. Averaged over the thermal distribution of energies this gives

$$k(T) = N_A\,\pi d^2\,\sqrt{\frac{8k_BT}{\pi\mu}}\;e^{-E_0/RT}, \qquad E_a \equiv -R\,\frac{\mathrm{d}\ln k}{\mathrm{d}(1/T)} = E_0 + \tfrac12RT .$$

Only the few collisions in the tail of the distribution react, and the tail grows exponentially with $T$.

![Energies of colliding molecules](figures/arrhenius-energies.svg)

*Figure: share of all collisions per kJ/mol at three temperatures, and the threshold of 20 kJ/mol. Only the collisions to its right can react.*

![Collision rates against 1/T](figures/arrhenius-collision.svg)

*Figure: $\ln k$ from the integral over energies (dots) and the closed form (line) for $E_0 = 20$ kJ/mol.*

**Assumptions and where they break.** Hard spheres, equilibrium energies, no preferred orientation. Real reactions need a steric factor below 1 in front, and $d$ has to be guessed, so the size of $A$ is only an estimate. The $\tfrac12RT$ is 1.2 kJ/mol at 300 K, small against most activation energies, and the plot of S05 looks straight.

**Derivation.** The number of collisions per volume and time with energy in $\mathrm{d}E$ gives $k = \sqrt{8/\pi\mu}\,(k_BT)^{-3/2}\int_{E_0}^{\infty}\sigma(E)\,E\,e^{-E/k_BT}\,\mathrm{d}E$. With $\sigma E = \pi d^2(E - E_0)$ the integral is $\pi d^2(k_BT)^2e^{-E_0/k_BT}$. The derivative of $\tfrac12\ln T$ with respect to $1/T$ is $-T/2$ (Atkins and de Paula, chapter "Reaction dynamics").

**Code.** `collision_cross_section` and `collision_rate` in `src/arrhenius.c`. The integral is done by Simpson's rule from the threshold to 40 $k_BT$ above it, without using the closed form.

**Tests.** `test_collision_rate_is_an_exponential`: closed form within a relative $1 \times 10^{-8}$ from 300 to 900 K (what is cut off at 40 $k_BT$ is $2 \times 10^{-16}$; Simpson's error with 4000 intervals is of order $(0.01)^4/180$). `test_collision_activation_energy`: the slope between $T \pm 1$ K gives $E_0 + RT/2$ within $1 \times 10^{-5}$; the finite difference alone contributes up to $(1/300)^2/3 = 4 \times 10^{-6}$ of the small term $RT/2$.

## References

- S. Arrhenius, "Über die Reaktionsgeschwindigkeit bei der Inversion von Rohrzucker durch Säuren", *Zeitschrift für physikalische Chemie* 4 (1889) 226–248.
- P. Atkins and J. de Paula, *Physical Chemistry*, Oxford University Press: the chapters on chemical kinetics and reaction dynamics.
- Rate constants of HI: P. Flowers, K. Theopold, R. Langley and W. R. Robinson, *Chemistry 2e*, OpenStax 2019, [section 12.5](https://openstax.org/books/chemistry-2e/pages/12-5-collision-theory), the example on the determination of $E_a$.
- W. M. Graven, "High temperature reaction kinetics of the system H₂-HI-I₂", *Journal of the American Chemical Society* 78 (1956) 3297, as listed in the [NIST Chemical Kinetics Database](https://kinetics.nist.gov/kinetics/Detail?id=1956GRA3297:2).
- Activation energy of the decomposition of HI: D. L. Baulch, J. Duxbury, S. J. Grant and D. C. Montague, "Evaluated kinetic data for high temperature reactions, volume 4", *Journal of Physical and Chemical Reference Data* 10, supplement 1 (1981), [reaction D7, pages 1-531 to 1-533](https://srd.nist.gov/JPCRD/jpcrdS1Vol10.pdf).
