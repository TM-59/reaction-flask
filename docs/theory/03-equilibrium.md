# 3. Chemical equilibrium and Le Chatelier's principle

A reversible reaction in a closed vessel. Concentrations are in mol/L, time in s. The examples are the formation of ethyl acetate ($K = 4$ in dioxane), H₂ + I₂ ⇌ 2 HI at 400 °C ($K = 50$) and N₂O₄ ⇌ 2 NO₂ ($\Delta H = 57.20$ kJ/mol); these numbers are from OpenStax *Chemistry 2e*. The rate constants are chosen to have the right ratio, and $K = 4.6 \times 10^{-3}$ mol/L of N₂O₄ at 298.15 K is an assumed value, since S09 is about its change with temperature. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S07 — At equilibrium the products and reactants have a fixed ratio

**Statement.** For $a\,\mathrm{A} + b\,\mathrm{B} \rightleftharpoons c\,\mathrm{C} + d\,\mathrm{D}$ with the rate $v = k_f[\mathrm A]^a[\mathrm B]^b - k_r[\mathrm C]^c[\mathrm D]^d$ the mixture runs, from any start, to the composition with

$$Q \equiv \frac{[\mathrm C]^c[\mathrm D]^d}{[\mathrm A]^a[\mathrm B]^b} = K = \frac{k_f}{k_r} .$$

The reaction goes forward while $Q < K$ and backward while $Q > K$. A small deviation from equilibrium dies out as $e^{-t/\tau}$ with $1/\tau = -\mathrm{d}v/\mathrm{d}\xi$ along the extent $\xi$; for H₂ + I₂ ⇌ 2 HI, $1/\tau = k_f([\mathrm{H_2}] + [\mathrm{I_2}]) + 4k_r[\mathrm{HI}]$.

![Ester concentration from four starts](figures/equilibrium-starts.svg)

*Figure: the ester against time from four mixtures with the same number of atoms. All end at 2/3 mol/L.*

**Assumptions and where they break.** Ideal solution or gas (otherwise activities replace concentrations), constant temperature and volume, and rates with the exponents of the overall equation. The last holds for an elementary step; the equilibrium itself does not depend on it, because at equilibrium every step is balanced.

**Derivation.** With $c_i = c_{i0} + \nu_i\xi$ the state has one coordinate. $v$ falls strictly with $\xi$, so it has one zero in the range of positive concentrations, and $v = 0$ is $Q = k_f/k_r$ (Guldberg and Waage 1879; Atkins and de Paula). Linearising $\dot\xi = v(\xi)$ there gives $\tau$ (Eigen 1954).

**Code.** `reaction_rate`, `reaction_step` and `reaction_run` in `src/equilibrium.c` integrate $\dot\xi = v$ until the two directions balance. `equilibrium_shift` finds the same composition from $Q = K$ alone and `reaction_relaxation` is $1/\tau$.

**Tests.** `test_equilibrium_does_not_depend_on_the_start`: four starts reach 1/3 and 2/3 mol/L and $Q = 4$, and the mixture of the source reaches 0.183 and 0.367 mol/L (printed: 0.18 and 0.37), all within a relative $1 \times 10^{-10}$, four orders above what rounding leaves when the rates agree to $10^{-14}$. `test_equilibrium_relaxation_rate`: a deviation of $10^{-5}$ mol/L decays at $1/\tau$ within $1 \times 10^{-4}$, the size of the deviation relative to the concentrations.

## S08 — A disturbed equilibrium shifts so as to weaken the disturbance

**Statement.** Adding a substance at equilibrium makes $Q \ne K$, and the reaction uses up part of what was added, never all of it. Taking a substance away makes the reaction replace part of it. Compressing the mixture shifts it to the side with fewer molecules; with equal numbers on both sides nothing happens.

![Iodide equilibrium after two disturbances](figures/equilibrium-disturbance.svg)

*Figure: H₂ + I₂ ⇌ 2 HI. At $t = 5$ s hydrogen is added, at $t = 20$ s hydrogen iodide is taken away; the dots at the end of each stage are the compositions solved from $Q = K$.*

![Reaction quotient after the disturbances](figures/equilibrium-quotient.svg)

*Figure: the reaction quotient of the same run. Each disturbance throws it off 50 and the reaction brings it back.*

**Assumptions and where they break.** As in S07, at constant volume. At constant pressure adding a reactant dilutes the others, and in some mixtures (nitrogen-rich ammonia synthesis) the shift goes the other way; then only $Q$ against $K$ decides.

**Derivation.** $Q$ rises strictly with $\xi$. Adding a reactant lowers $Q$, so $\xi$ must grow; if the added amount were all used up, that reactant would be back at its old concentration with less of the other reactant and more product, $Q > K$, so the reaction stops earlier. Scaling all concentrations by $s$ multiplies $Q$ by $s^{\sum\nu_i}$ (Le Chatelier 1884).

**Code.** `equilibrium_shift` and `reaction_quotient` in `src/equilibrium.c`.

**Tests.** `test_equilibrium_shifts_against_the_disturbance`: four disturbances of H₂ + I₂ ⇌ 2 HI; direction, and extent within a relative $1 \times 10^{-9}$ of the root of $(h + 2x)^2 = 50(a - x)(b - x)$; between 0 and all of the disturbance remains. `test_equilibrium_shifts_with_the_volume`: N₂O₄ ⇌ 2 NO₂ at half the volume within $1 \times 10^{-10}$ of the quadratic formula; no net rate for HI.

## S09 — Temperature changes the constant itself

**Statement.** Van 't Hoff's equation,

$$\frac{\mathrm{d}\ln K}{\mathrm{d}(1/T)} = -\frac{\Delta H}{R}, \qquad K(T_2) = K(T_1)\exp\Bigl[-\frac{\Delta H}{R}\Bigl(\frac1{T_2} - \frac1{T_1}\Bigr)\Bigr] .$$

Heating favours the direction that takes up heat. With Arrhenius rates in both directions $\Delta H = E_{a,f} - E_{a,r}$.

![Dissociation of dinitrogen tetroxide](figures/equilibrium-temperature.svg)

*Figure: fraction of N₂O₄ split into NO₂ at two total amounts against temperature, from runs of the kinetics (dots) and from $K(T)$ (lines).*

**Assumptions and where they break.** $\Delta H$ is constant over the range, which needs equal heat capacities on both sides.

**Derivation.** $\ln K = -\Delta G/RT$ with the Gibbs–Helmholtz equation (van 't Hoff 1884). From kinetics, dividing the two laws of S05 gives $K = (A_f/A_r)\,e^{-(E_{a,f} - E_{a,r})/RT}$.

**Code.** `van_t_hoff` in `src/equilibrium.c`.

**Tests.** `test_equilibrium_constant_follows_van_t_hoff`: at six temperatures from 260 to 360 K the reaction runs with Arrhenius rates; $Q$ at the end agrees with the equation, and the slope of $\ln Q$ against $1/T$ with $-\Delta H/R$, within a relative $1 \times 10^{-9}$.

## References

- C. M. Guldberg and P. Waage, "Ueber die chemische Affinität", *Journal für praktische Chemie* 19 (1879) 69–114.
- H. Le Chatelier, "Sur un énoncé général des lois des équilibres chimiques", *Comptes rendus* 99 (1884) 786–789.
- J. H. van 't Hoff, *Études de dynamique chimique*, Muller, Amsterdam, 1884.
- M. Eigen, "Methods for investigation of ionic reactions in aqueous solutions with half-times as short as 10⁻⁹ sec", *Discussions of the Faraday Society* 17 (1954) 194–205.
- P. Atkins and J. de Paula, *Physical Chemistry*, Oxford University Press: the chapters on chemical equilibrium and chemical kinetics.
- Constants of the examples: P. Flowers et al., *Chemistry 2e*, OpenStax 2019, sections [13.3](https://openstax.org/books/chemistry-2e/pages/13-3-shifting-equilibria-le-chateliers-principle) and [13.4](https://openstax.org/books/chemistry-2e/pages/13-4-equilibrium-calculations).
