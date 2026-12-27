# reaction-flask

Chemistry in C11: rate laws, equilibrium, oscillating reactions and titration curves, each checked against theory.

Plain C11 with only `libm`. Every model is checked against theory: each law or equation the code relies on is stated in the theory handbook ([docs/theory](docs/theory/README.md)) with a figure, the function that implements it and the test that checks it.

## Models

### Reaction kinetics and rate laws

One reactant A used up by an irreversible reaction of order $n = 1$ or $n = 2$, $-\mathrm{d}a/\mathrm{d}t = k a^n$, integrated with the classical Runge–Kutta method and compared with the integrated rate laws and the half-lives ([src/kinetics.c](src/kinetics.c), theory in [docs/theory/01-rate-laws.md](docs/theory/01-rate-laws.md)).

![Concentration against time for first and second order](docs/theory/figures/concentration.svg)

![Half-life against initial concentration](docs/theory/figures/half-life.svg)

What `make test` compares with theory (measured on the current code, $k = 0.3$, $\Delta t = 0.01$ s):

| Check | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| Observed order of the Runge–Kutta error, first / second order | 4.036 / 3.993 | 4 | 0.90 % / 0.17 % | 2.5 % |
| First order, $0 \le t \le 20$ s, largest relative difference | $4.1 \times 10^{-12}$ | $a_0 e^{-kt}$ | — | $1 \times 10^{-8}$ |
| Second order, $0 \le t \le 20$ s, largest relative difference | $5.3 \times 10^{-13}$ | $a_0 / (1 + k a_0 t)$ | — | $1 \times 10^{-8}$ |
| First-order half-life, $a_0 = 0.1, 1, 10$ mol/L | 2.3104906019 s | $\ln 2 / k = 2.3104906019$ s | $\le 6.7 \times 10^{-13}$ | $1 \times 10^{-8}$ |
| Second-order half-life, $a_0 = 1$ mol/L | 3.3333333333 s | $1/(k a_0) = 3.3333333333$ s | $4.8 \times 10^{-13}$ | $1 \times 10^{-8}$ |
| Second-order second half-life, $a_0 = 1$ mol/L | 6.6666666667 s | $2/(k a_0)$ | $3.1 \times 10^{-13}$ | $1 \times 10^{-8}$ |

The first-order half-life is the same from every starting concentration; the second-order one doubles from one halving to the next, which is how the order is told apart in measured data.

### The Arrhenius law

How a rate constant grows with temperature, $k = A e^{-E_a/RT}$ ([src/arrhenius.c](src/arrhenius.c), theory in [docs/theory/02-arrhenius.md](docs/theory/02-arrhenius.md)). The constants are read off simulated decays, as in an experiment, and the exponential is derived a second way by adding up the energies of colliding molecules.

![Arrhenius plot of hydrogen iodide](docs/theory/figures/arrhenius-plot.svg)

| Check | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| Slope of $\ln k$ against $1/T$, 555–781 K, $E_a = 180$ kJ/mol | −21649.0239 K | $-E_a/R$ | below $1 \times 10^{-10}$ | $1 \times 10^{-8}$ |
| $E_a$ from the measured rate constants of HI | 185.31 kJ/mol | $183.05 \pm 3.68$ kJ/mol (Baulch et al. 1981, from the reverse reaction) | 1.2 % | 2.0 %, the stated uncertainty |
| Integral over the collision energies, 300–900 K | — | $N_A \pi d^2 \sqrt{8k_BT/\pi\mu}\,e^{-E_0/RT}$ | $1.7 \times 10^{-10}$ | $1 \times 10^{-8}$ |
| $E_a$ of the colliding spheres, 300 K | 21.2472 kJ/mol | $E_0 + RT/2 = 21.2472$ kJ/mol | $4.4 \times 10^{-7}$ | $1 \times 10^{-5}$ |

### Chemical equilibrium and Le Chatelier's principle

A reversible reaction with mass-action rates runs until the forward and the reverse rate balance at $K = k_f/k_r$, and runs again after something is added, removed, compressed or heated ([src/equilibrium.c](src/equilibrium.c), theory in [docs/theory/03-equilibrium.md](docs/theory/03-equilibrium.md)).

![Iodide equilibrium after two disturbances](docs/theory/figures/equilibrium-disturbance.svg)

| Check | Theory | Largest difference | Tolerance |
|---|---|---|---|
| Ester, $K = 4$, from five starting mixtures | 1/3 and 2/3 mol/L, or 0.1833 and 0.3667 mol/L | $6.8 \times 10^{-15}$ | $1 \times 10^{-10}$ |
| Relaxation rate near equilibrium, HI | $k_f([\mathrm{H_2}] + [\mathrm{I_2}]) + 4k_r[\mathrm{HI}]$ | $7.1 \times 10^{-6}$ | $1 \times 10^{-4}$ |
| Shift after four disturbances of HI, $K = 50$ | root of $(h + 2x)^2 = K(a - x)(b - x)$ | $4.6 \times 10^{-14}$ | $1 \times 10^{-9}$ |
| N₂O₄ at half the volume | quadratic formula | $8.8 \times 10^{-15}$ | $1 \times 10^{-10}$ |
| $K$ of N₂O₄ from runs at 260–360 K | van 't Hoff's equation | $2.0 \times 10^{-14}$ | $1 \times 10^{-9}$ |

### Acid–base titration curves

The pH while a strong base is added to an acid, from the balance of all charges in the solution ([src/titration.c](src/titration.c), theory in [docs/theory/04-titration.md](docs/theory/04-titration.md)): the half-equivalence point, the jump at equivalence and the buffer capacity.

![Titration curves](docs/theory/figures/titration-curves.svg)

| Check | Theory | Largest difference | Tolerance |
|---|---|---|---|
| pH at half equivalence, 0.1 M acids with $K_a = 10^{-4}$ to $10^{-8}$ | $\mathrm{p}K_a$ | 0.0026 (acetic acid 0.0005) | 0.01 |
| 19 rows of a published table, strong and acetic acid | printed pH, two decimals | 0.0053 | 0.01 |
| Steepest point of both curves | 25 mL, the equivalence point | $5.6 \times 10^{-8}$ (relative) | 0.1 % |
| Largest buffer capacity of 0.1 M acetic acid | $\frac{\ln 10}{4}C$ | 0.07 % | 0.2 % |

At 0.001 M the half-equivalence pH of acetic acid is 0.043 above its $\mathrm{p}K_a$: the rule needs an acid that is not too dilute.

### The Brusselator

The simplest scheme of an oscillating reaction, $\dot x = a + x^2y - (b + 1)x$, $\dot y = bx - x^2y$ ([src/brusselator.c](src/brusselator.c), theory in [docs/theory/05-brusselator.md](docs/theory/05-brusselator.md)). The onset of oscillation is searched on simulated runs and falls on the Hopf bifurcation $b = 1 + a^2$.

![Measured growth rate against b](docs/theory/figures/brusselator-growth.svg)

| Check | Theory | Largest difference | Tolerance |
|---|---|---|---|
| Onset found on runs, $a = 0.5, 1, 2, 3$ | $b = 1 + a^2$ | $3.9 \times 10^{-8}$ | $1 \times 10^{-6}$ |
| Growth rate and frequency of small deviations | $\frac12(b - 1 - a^2)$ and $\sqrt{a^2 - \sigma^2}$ | $8.8 \times 10^{-6}$ and $7.4 \times 10^{-7}$ | $1 \times 10^{-5}$ and $1 \times 10^{-6}$ |
| Amplitude at $b - b_c = 0.001$ | $2a\sqrt{(b - b_c)/(2 + a^2)}$ | 0.14 % | 0.5 % |
| Mean of $x$ over a cycle, $b = 2.1, 3, 5$ | $a$ | $1.8 \times 10^{-14}$ | $1 \times 10^{-8}$ |

### The Belousov–Zhabotinsky reaction

The Oregonator, three concentrations of the oscillating bromate–malonic acid mixture ([src/oregonator.c](src/oregonator.c), theory in [docs/theory/06-oregonator.md](docs/theory/06-oregonator.md)). Its times differ by a factor of up to $10^7$, so it runs on a stiff integrator ([src/stiff.c](src/stiff.c)). The period is compared with the asymptotic theory of relaxation oscillations, the speed of chemical waves with the travelling-wave equation.

![Oscillation of the reaction](docs/theory/figures/oregonator-time.svg)

![Front speed against the catalyst level](docs/theory/figures/oregonator-speed.svg)

| Check | Measured | Theory | Difference | Tolerance |
|---|---|---|---|---|
| Coefficient of $\varepsilon^{2/3}$ in the period | 10.5609 | 10.5622 | 0.012 % | 5 % |
| Growth rate at both ends of the oscillating range of $f$ | — | trace of the Jacobian | 0.009 % | 1 % |
| Front speed at $z = 0.004, 0.01, 0.03$, in $\sqrt{D/\varepsilon}$ | 1.5315, 1.2036, 0.6893 | 1.5320, 1.2047, 0.6902 | 0.14 % | 0.5 % |
| Wave speed in the resting medium for $\varepsilon \to 0$ | 1.5335 | 1.5340 | 0.03 % | 1 % |

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (about ten seconds)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Chemistry: radioactive decay chains and diffusion-limited aggregation.

## License

MIT, see [LICENSE](LICENSE).
