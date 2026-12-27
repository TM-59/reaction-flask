/* Figures and measured values of docs/theory/03-equilibrium.md. */
#include "../src/arrhenius.h"
#include "../src/equilibrium.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

/* S07: the ester from four mixtures with the same number of atoms. */
static int starts(void)
{
    enum { K = 4, M = 400 };
    const Reaction ester = {4, {-1, -1, 1, 1}, 0.02, 0.005};
    const double from[K] = {0, 0.4, 0.8, 1};
    const char *names[K] = {"from acid and alcohol", "from 0.4 mol/L of ester", "from 0.8 mol/L",
                            "from ester and water"};
    const char *colors[K] = {"#1f77b4", "#6baed6", "#ff9f4a", "#d62728"};
    static double x[M + 1], y[K][M + 1];
    Series s[K];
    for (int k = 0; k < K; k++) {
        double c[4] = {1 - from[k], 1 - from[k], from[k], from[k]};
        for (int i = 0; i <= M; i++) {
            x[i] = 0.5 * i;
            y[k][i] = c[2];
            reaction_step(&ester, c, 0.5);
        }
        double t = reaction_run(&ester, c);
        fprintf(values, "| equilibrium starts | ester at the start %.1f mol/L | end %.12f mol/L, Q = %.12f "
                        "(reached within %.0f s) |\n", from[k], c[2], reaction_quotient(&ester, c),
                x[M] + 0.5 + t);
        s[k] = (Series){names[k], x, y[k], M + 1, colors[k], SVG_LINE};
    }
    Chart c = {"Acid + alcohol = ester + water, K = 4", "t (s)", "ester (mol/L)", 0, 200, 0, 1,
               NULL, 0, 5};
    return svg_plot(fig_path("equilibrium-starts.svg"), &c, s, K);
}

/* S08: hydrogen added at 5 s and hydrogen iodide taken away at 20 s. */
static int disturbance(void)
{
    enum { M = 900, STAGES = 3 };
    static double x[M + 1], y[3][M + 1], q[M + 1];
    const Reaction fast = {3, {-1, -1, 2}, 5, 0.1};
    double c[3] = {0.1, 0.1, 0.1 * sqrt(50)}, e[3], dx[STAGES], dy[3][STAGES];
    int stage = 0;
    for (int i = 0; i <= M; i++) {
        x[i] = 35.0 * i / M;
        if ((stage == 0 && x[i] >= 5) || (stage == 1 && x[i] >= 20)) {
            if (stage == 0) {
                c[0] += 0.2;
            } else {
                c[2] -= 0.5;
            }
            stage++;
        }
        if (i == 0 || (stage > 0 && x[i] - 35.0 / M < 5 + 15 * (stage - 1))) {
            for (int j = 0; j < 3; j++) {
                e[j] = c[j];
            }
            double extent = equilibrium_shift(&fast, 50, e);
            dx[stage] = stage == 0 ? 2.5 : stage == 1 ? 19 : 34;
            for (int j = 0; j < 3; j++) {
                dy[j][stage] = e[j];
            }
            fprintf(values, "| equilibrium disturbance | stage %d | Q starts at %.3f, extent %+.6f mol/L, "
                            "then H2 %.6f, I2 %.6f, HI %.6f |\n", stage, reaction_quotient(&fast, c),
                    extent, e[0], e[1], e[2]);
        }
        for (int j = 0; j < 3; j++) {
            y[j][i] = c[j];
        }
        q[i] = reaction_quotient(&fast, c);
        reaction_step(&fast, c, 35.0 / M);
    }
    Series s[6] = {{"H2", x, y[0], M + 1, "#1f77b4", SVG_LINE},
                   {"I2", x, y[1], M + 1, "#9467bd", SVG_LINE},
                   {"HI", x, y[2], M + 1, "#d62728", SVG_LINE},
                   {"composition with Q = K", dx, dy[0], STAGES, "#333333", SVG_DOTS},
                   {NULL, dx, dy[1], STAGES, "#333333", SVG_DOTS},
                   {NULL, dx, dy[2], STAGES, "#333333", SVG_DOTS}};
    Chart chart = {"H2 + I2 = 2 HI: hydrogen added, then iodide removed", "t (s)",
                   "concentration (mol/L)", 0, 35, 0, 1.4, NULL, 0, 7};
    Series sq[1] = {{"reaction quotient Q", x, q, M + 1, "#d62728", SVG_LINE}};
    Chart cq = {"The quotient returns to K = 50", "t (s)", "Q", 0, 35, 0, 70, NULL, 0, 7};
    return svg_plot(fig_path("equilibrium-disturbance.svg"), &chart, s, 6) |
           svg_plot(fig_path("equilibrium-quotient.svg"), &cq, sq, 1);
}

/* S09: the split fraction of N2O4 against temperature at two total amounts. */
static int temperature(void)
{
    enum { K = 2, M = 100, D = 7 };
    const double total[K] = {0.005, 0.05}, dh = 57.20e3, k0 = 4.6e-3, ea = 20e3;
    const char *names[2 * K] = {"0.005 mol/L, from K(T)", "0.05 mol/L, from K(T)", "0.005 mol/L, run",
                                "0.05 mol/L, run"};
    const char *colors[K] = {"#1f77b4", "#d62728"};
    static double lx[M + 1], ly[K][M + 1], dx[D], dy[K][D];
    Series s[2 * K];
    for (int k = 0; k < K; k++) {
        for (int i = 0; i <= M; i++) {
            double c[2] = {total[k], 0};
            lx[i] = 230 + 1.5 * i;
            Reaction r = {2, {-1, 2}, 1, 1};
            ly[k][i] = equilibrium_shift(&r, van_t_hoff(k0, 298.15, dh, lx[i]), c) / total[k];
        }
        for (int i = 0; i < D; i++) {
            double t = 250 + 20 * i, d = (1 / t - 1 / 298.15) / GAS_CONSTANT, c[2] = {total[k], 0};
            Reaction r = {2, {-1, 2}, k0 * 1e3 * exp(-(ea + dh) * d), 1e3 * exp(-ea * d)};
            if (reaction_run(&r, c) < 0) {
                return -1;
            }
            dx[i] = t;
            dy[k][i] = 1 - c[0] / total[k];
            fprintf(values, "| equilibrium temperature | %.3f mol/L, T = %.0f K | K = %.6e mol/L (van 't "
                            "Hoff %.6e), split %.4f |\n", total[k], t, reaction_quotient(&r, c),
                    van_t_hoff(k0, 298.15, dh, t), dy[k][i]);
        }
        s[k] = (Series){names[k], lx, ly[k], M + 1, colors[k], SVG_LINE};
        s[K + k] = (Series){names[K + k], dx, dy[k], D, colors[k], SVG_DOTS};
    }
    Chart c = {"N2O4 = 2 NO2 splits when heated", "T (K)", "fraction of N2O4 split", 230, 380, 0, 1,
               NULL, 0, 5};
    return svg_plot(fig_path("equilibrium-temperature.svg"), &c, s, 2 * K);
}

int figs_equilibrium(void)
{
    return starts() | disturbance() | temperature();
}
