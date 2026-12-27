/* Figures and measured values of docs/theory/02-arrhenius.md. */
#include "../src/arrhenius.h"
#include "../src/kinetics.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

/* 2 HI -> H2 + I2, L/(mol s): OpenStax Chemistry 2e, section 12.5 */
enum { ROWS = 5 };
static const double T_HI[ROWS] = {555, 575, 645, 700, 781};
static const double K_HI[ROWS] = {3.52e-7, 1.22e-6, 8.59e-5, 1.16e-3, 3.95e-2};

/* S05: the Arrhenius plot of the data, the fit and simulated experiments between the data. */
static int plot(void)
{
    enum { SIM = 4 };
    const double t[SIM] = {600, 620, 670, 740};
    double x[ROWS], y[ROWS], sx[SIM], sy[SIM], lx[2] = {1.25, 1.85}, ly[2], a, ea;
    if (arrhenius_fit(T_HI, K_HI, ROWS, &a, &ea) != 0) {
        return -1;
    }
    for (int i = 0; i < ROWS; i++) {
        x[i] = 1000 / T_HI[i];
        y[i] = log(K_HI[i]);
    }
    for (int i = 0; i < SIM; i++) {
        double k = arrhenius_measured_rate(a, ea, t[i], 2, 0.5);
        sx[i] = 1000 / t[i];
        sy[i] = log(k);
        fprintf(values, "| arrhenius plot | T = %.0f K | k read off the decay %.6e, law %.6e L/(mol s) |\n",
                t[i], k, arrhenius_rate(a, ea, t[i]));
    }
    for (int i = 0; i < 2; i++) {
        ly[i] = log(a) - ea / GAS_CONSTANT * lx[i] / 1000;
    }
    fprintf(values, "| arrhenius plot | fit to the HI data | Ea = %.2f kJ/mol, A = %.3e L/(mol s) |\n",
            ea / 1000, a);
    Series s[3] = {{"least-squares line", lx, ly, 2, "#555555", SVG_LINE},
                   {"measured, HI", x, y, ROWS, "#d62728", SVG_DOTS},
                   {"read off simulated decays", sx, sy, SIM, "#1f77b4", SVG_DOTS}};
    Chart c = {"Arrhenius plot of 2 HI = H2 + I2", "1000 K / T", "ln k, k in L/(mol s)",
               1.25, 1.85, -18, 0, NULL, 0, 6};
    return svg_plot(fig_path("arrhenius-plot.svg"), &c, s, 3);
}

/* S05: the decays at three temperatures. */
static int decay(void)
{
    enum { K = 3, STEPS = 500 };
    const double t[K] = {680, 700, 720};
    const char *names[K] = {"680 K", "700 K", "720 K"};
    const char *colors[K] = {"#1f77b4", "#ff9f4a", "#d62728"};
    static double x[STEPS + 1], y[K][STEPS + 1];
    double a, ea;
    Series s[K];
    if (arrhenius_fit(T_HI, K_HI, ROWS, &a, &ea) != 0) {
        return -1;
    }
    for (int k = 0; k < K; k++) {
        double rate = arrhenius_rate(a, ea, t[k]);
        if (kinetics_integrate(rate, 2, 0.5, 10, STEPS, y[k]) != 0) {
            return -1;
        }
        fprintf(values, "| arrhenius decay | T = %.0f K | k %.4e L/(mol s), first half-life %.0f s |\n",
                t[k], rate, kinetics_half_life(rate, 2, 0.5));
        s[k] = (Series){names[k], x, y[k], STEPS + 1, colors[k], SVG_LINE};
    }
    for (int i = 0; i <= STEPS; i++) {
        x[i] = i / 6.0;
    }
    Chart c = {"Decay of HI at three temperatures", "t (min)", "HI (mol/L)", 0, 80, 0, 0.5, NULL, 0, 5};
    return svg_plot(fig_path("arrhenius-decay.svg"), &c, s, K);
}

/* S06: energies of the collisions, E exp(-E / RT) / (RT)^2. */
static int energies(void)
{
    enum { K = 3, M = 200 };
    const double t[K] = {300, 600, 900};
    const char *names[K] = {"300 K", "600 K", "900 K"};
    const char *colors[K] = {"#1f77b4", "#ff9f4a", "#d62728"};
    static double x[M + 1], y[K][M + 1];
    Series s[K];
    for (int k = 0; k < K; k++) {
        double rt = GAS_CONSTANT * t[k] / 1000, w = 20 / rt;
        for (int i = 0; i <= M; i++) {
            x[i] = 40.0 * i / M;
            y[k][i] = x[i] * exp(-x[i] / rt) / (rt * rt);
        }
        fprintf(values, "| arrhenius energies | T = %.0f K | collisions above 20 kJ/mol: %.3f %% |\n",
                t[k], 100 * (1 + w) * exp(-w));
        s[k] = (Series){names[k], x, y[k], M + 1, colors[k], SVG_LINE};
    }
    Chart c = {"Energies of colliding molecules", "energy of relative motion (kJ/mol)",
               "share of collisions per kJ/mol", 0, 40, 0, 0.16, "threshold", 20, 4};
    return svg_plot(fig_path("arrhenius-energies.svg"), &c, s, K);
}

/* S06: ln k from the integral and in closed form. */
static int collision(void)
{
    enum { K = 7, M = 100 };
    static double lx[M + 1], ly[M + 1];
    const Collision c = {3.5e-10, 0.12791 / 2 / AVOGADRO, 20e3};
    const double pi = 3.14159265358979324;
    double x[K], y[K];
    for (int i = 0; i <= M; i++) {
        double t = 1000 / (1 + 2.5 * i / M);
        lx[i] = 1000 / t;
        ly[i] = log(pi * c.d * c.d * sqrt(8 * BOLTZMANN * t / (pi * c.mu)) * AVOGADRO * 1000) -
                c.e0 / (GAS_CONSTANT * t);
    }
    for (int k = 0; k < K; k++) {
        double t = 300 + 100 * k;
        x[k] = 1000 / t;
        y[k] = log(collision_rate(&c, t));
        fprintf(values, "| arrhenius collision | T = %.0f K | k %.6e L/(mol s), Ea %.3f kJ/mol (E0 + RT/2 "
                        "%.3f) |\n", t, collision_rate(&c, t),
                arrhenius_energy(collision_rate(&c, t - 1), t - 1, collision_rate(&c, t + 1), t + 1) / 1000,
                (c.e0 + GAS_CONSTANT * t / 2) / 1000);
    }
    Series s[2] = {{"closed form", lx, ly, M + 1, "#555555", SVG_LINE},
                   {"integral over energies", x, y, K, "#d62728", SVG_DOTS}};
    Chart chart = {"Rate constant of colliding spheres, E0 = 20 kJ/mol", "1000 K / T",
                   "ln k, k in L/(mol s)", 1, 3.5, 16, 26, NULL, 0, 5};
    return svg_plot(fig_path("arrhenius-collision.svg"), &chart, s, 2);
}

int figs_arrhenius(void)
{
    return plot() | decay() | energies() | collision();
}
