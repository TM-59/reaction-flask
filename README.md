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

## Running

```sh
make               # build the tests and the figure generator
make test          # the models against theory (well under a second)
make check         # build, tests and the theory handbook check
make theory-figs   # regenerate docs/theory/figures and values.md
make theory-check  # docs/theory against the code
```

Needs a C11 compiler and `make`; the handbook check needs Python 3 (standard library only).

## Planned models

Chemistry: the Arrhenius law, chemical equilibrium, the Brusselator, the Belousov–Zhabotinsky reaction, titration curves, radioactive decay chains and diffusion-limited aggregation.

## License

MIT, see [LICENSE](LICENSE).
