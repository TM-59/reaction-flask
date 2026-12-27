# 4. Acid–base titration curves

An acid is neutralised drop by drop with a strong base and the pH is followed. Concentrations are in mol/L and activities are taken equal to them. The example is 25.00 mL of 0.100 M acetic acid, $K_a = 1.8 \times 10^{-5}$ ($\mathrm{p}K_a = 4.745$), with 0.100 M NaOH at 25 °C, $K_w = 1.0 \times 10^{-14}$. Every measured number quoted here is taken from [figures/values.md](figures/values.md), which `make theory-figs` regenerates.

## S10 — The charges in the solution cancel

**Statement.** After the volume $V_b$ of base has been added to $V_a$ of acid, $[\mathrm H^+]$ is the one positive root of

$$[\mathrm{Na^+}] + [\mathrm H^+] = \frac{K_w}{[\mathrm H^+]} + \frac{K_a}{K_a + [\mathrm H^+]}\,C, \qquad [\mathrm{Na^+}] = \frac{c_bV_b}{V_a + V_b}, \quad C = \frac{c_aV_a}{V_a + V_b} .$$

A strong acid is the limit $K_a \to \infty$.

![Titration curves](figures/titration-curves.svg)

*Figure: pH against the volume of base for a strong acid and for acetic acid (lines) with the published table (dots).*

**Assumptions and where they break.** Mixing is instant and volumes add. At ionic strengths of 0.05 mol/L the activity coefficients of the ions are about 0.8, which shifts a real $\mathrm{p}K_a$ by about 0.1.

**Derivation.** The right-hand side holds OH⁻ from the ion product of water and A⁻ from the mass-action law $K_a = [\mathrm H^+][\mathrm A^-]/[\mathrm{HA}]$ with $[\mathrm{HA}] + [\mathrm A^-] = C$. The left side minus the right side rises strictly with $[\mathrm H^+]$ from $-\infty$ to $+\infty$ (Harris, chapter "Acid–base titrations").

**Code.** `titration_charge` in `src/titration.c` is the difference of the two sides and `titration_ph` bisects for its zero in pH.

**Tests.** `test_titration_matches_the_published_table`: all 19 rows for both acids within 0.01, one unit of the last printed digit (the source uses the usual approximations, so half a unit cannot be asked for). `test_titration_balances_the_charges`: the cubic equation in $[\mathrm H^+]$ holds within $1 \times 10^{-12}$ of the sum of its terms.

## S11 — Half-way to equivalence the pH is the pKa

**Statement.** Henderson–Hasselbalch,

$$\mathrm{pH} = \mathrm{p}K_a + \log_{10}\frac{[\mathrm A^-]}{[\mathrm{HA}]} .$$

When half of the acid is neutralised the two concentrations are nearly equal and $\mathrm{pH} \approx \mathrm{p}K_a$. The exact shift is $\log_{10}\bigl[(C/2 + \delta)/(C/2 - \delta)\bigr]$ with $\delta = [\mathrm H^+] - [\mathrm{OH^-}]$.

![Shift of the half-equivalence pH](figures/titration-half.svg)

*Figure: $\mathrm{pH} - \mathrm{p}K_a$ at half equivalence against the concentration of acid and base for three strengths. The dashed line marks 0.1 M.*

**Assumptions and where they break.** The shift stays below 0.01 while $|\delta| < 0.0058\,C$. An acid too strong for its concentration ($K_a \gtrsim 0.006\,C$) dissociates further by itself, and one too weak ($K_w/K_a \gtrsim 0.006\,C$) takes protons back from water.

**Derivation.** The formula is the logarithm of the mass-action law. Charge balance gives $[\mathrm A^-] = [\mathrm{Na^+}] + \delta$ and $[\mathrm{Na^+}] = C/2$ at half equivalence.

**Code.** `henderson_hasselbalch` and `titration_equivalence` in `src/titration.c`.

**Tests.** `test_titration_half_equivalence_is_pka`: four acids with $K_a$ from $10^{-4}$ to $10^{-8}$ at 0.1 M; pH within 0.01 of $\mathrm{p}K_a$, and the shift within $1 \times 10^{-10}$ of the exact expression. `test_titration_half_equivalence_fails_when_dilute`: at 0.001 M acetic acid is off by more than 0.01.

## S12 — The jump at equivalence and the buffer plateau

**Statement.** The curve is steepest at the equivalence point, which is why an indicator that changes colour there shows it. It is flattest around $\mathrm{pH} = \mathrm{p}K_a$, where the buffer capacity

$$\beta = \frac{\mathrm d c_b}{\mathrm d\,\mathrm{pH}} = \ln 10\,\Bigl(\frac{C K_a[\mathrm H^+]}{(K_a + [\mathrm H^+])^2} + [\mathrm H^+] + \frac{K_w}{[\mathrm H^+]}\Bigr)$$

has a maximum of about $\tfrac{\ln 10}{4}C$.

![Slope of the titration curves](figures/titration-slope.svg)

*Figure: slope of the two curves near the equivalence point, on a logarithmic axis. Both peak at 25 mL.*

![Buffer capacity of acetic acid](figures/titration-buffer.svg)

*Figure: buffer capacity of 0.1 M acetic acid against pH, with a maximum at the pKa.*

**Assumptions and where they break.** The jump is clear while $K_aC \gg K_w$. For $K_aC < 10^{-9}$ or so the curve of a weak acid has no steep part.

**Derivation.** Differentiating the charge balance of S10 with respect to pH gives $\beta$ (Van Slyke 1922). Its first term is largest at $[\mathrm H^+] = K_a$. Beyond that $\beta$ is smallest where $C[\mathrm H^+]/K_a = K_w/[\mathrm H^+]$, and $[\mathrm H^+] = \sqrt{K_aK_w/C}$ is the pH of a solution of the pure salt, the equivalence point.

**Code.** `titration_steepest` and `buffer_capacity` in `src/titration.c`.

**Tests.** `test_titration_is_steepest_at_equivalence`: the steepest point lies within 0.1 % of 25 mL for both acids (dilution and the neglected terms move it by a relative amount of order $\sqrt{K_w/K_aC}$ or less, $10^{-4}$); $\beta$ agrees with the slope of a curve computed at constant volume within $1 \times 10^{-4}$; its maximum lies within 0.01 of the $\mathrm{p}K_a$ and within 0.2 % of $\tfrac{\ln 10}4C$, to which the hydrogen ions add $K_a/(C/4) = 0.07$ %.

## References

- D. C. Harris, *Quantitative Chemical Analysis*, W. H. Freeman: the chapter on acid–base titrations.
- D. D. Van Slyke, "On the measurement of buffer values and on the relationship of buffer value to the dissociation constant of the buffer and the concentration and reaction of the buffer solution", *Journal of Biological Chemistry* 52 (1922) 525–570.
- The table and $K_a$: P. Flowers et al., *Chemistry 2e*, OpenStax 2019, [section 14.7](https://openstax.org/books/chemistry-2e/pages/14-7-acid-base-titrations), table 14.2.
