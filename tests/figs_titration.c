/* Figures and measured values of docs/theory/04-titration.md. */
#include "../src/svg.h"
#include "../src/titration.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

static const Titration ACETIC = {0.100, 25, 1.8e-5, 0.100};
static const Titration STRONG = {0.100, 25, INFINITY, 0.100};

/* S10: both curves with every other row of the published table. */
static int curves(void)
{
    enum { M = 1000, D = 11 };
    static double x[M + 1], y[2][M + 1];
    const double dx[D] = {0, 5, 10, 15, 20, 24, 25, 26, 30, 40, 50};
    const double strong[D] = {1.00, 1.18, 1.37, 1.60, 1.95, 2.69, 7.00, 11.29, 11.96, 12.36, 12.52};
    const double weak[D] = {2.87, 4.14, 4.57, 4.92, 5.35, 6.13, 8.72, 11.29, 11.96, 12.36, 12.52};
    for (int i = 0; i <= M; i++) {
        x[i] = 0.05 * i;
        y[0][i] = titration_ph(&STRONG, x[i]);
        y[1][i] = titration_ph(&ACETIC, x[i]);
    }
    for (int i = 0; i < D; i++) {
        fprintf(values, "| titration curves | %.1f mL | strong %.4f (table %.2f), acetic %.4f (table %.2f) |\n",
                dx[i], titration_ph(&STRONG, dx[i]), strong[i], titration_ph(&ACETIC, dx[i]), weak[i]);
    }
    Series s[4] = {{"strong acid", x, y[0], M + 1, "#1f77b4", SVG_LINE},
                   {"acetic acid", x, y[1], M + 1, "#d62728", SVG_LINE},
                   {"OpenStax, table 14.2", dx, strong, D, "#333333", SVG_DOTS},
                   {NULL, dx, weak, D, "#333333", SVG_DOTS}};
    Chart c = {"25 mL of 0.1 M acid with 0.1 M NaOH", "NaOH added (mL)", "pH", 0, 50, 0, 15,
               "equivalence", 25, 0};
    return svg_plot(fig_path("titration-curves.svg"), &c, s, 4);
}

/* S11: the shift at half equivalence against the concentration. */
static int half(void)
{
    enum { K = 3, M = 100 };
    const double ka[K] = {1e-4, 1.8e-5, 1e-6};
    const char *names[K] = {"pKa = 4.00", "pKa = 4.74", "pKa = 6.00"};
    const char *colors[K] = {"#ff9f4a", "#d62728", "#1f77b4"};
    static double x[M + 1], y[K][M + 1];
    Series s[K];
    for (int k = 0; k < K; k++) {
        for (int i = 0; i <= M; i++) {
            x[i] = -4 + 4.0 * i / M;
            double c = pow(10, x[i]);
            Titration t = {c, 25, ka[k], c};
            y[k][i] = titration_ph(&t, 12.5) + log10(ka[k]);
            if (i % 25 == 0) {
                fprintf(values, "| titration half | Ka = %.1e, %.4f mol/L | pH - pKa = %+.6f |\n", ka[k], c,
                        y[k][i]);
            }
        }
        s[k] = (Series){names[k], x, y[k], M + 1, colors[k], SVG_LINE};
    }
    Chart c = {"pH at half equivalence minus pKa", "log10 of the concentration (mol/L)", "pH - pKa",
               -4, 0, 0, 0.6, "0.1 M", -1, 4};
    return svg_plot(fig_path("titration-half.svg"), &c, s, K);
}

/* S12: the slope of the curves by central differences of the computed pH. */
static int slope(void)
{
    enum { M = 400 };
    static double x[M + 1], y[2][M + 1];
    const Titration *t[2] = {&STRONG, &ACETIC};
    for (int i = 0; i <= M; i++) {
        double u = 2.0 * i / M - 1, h = 1e-6;
        x[i] = 25 + 0.5 * u * u * u; /* denser near the jump */
        for (int k = 0; k < 2; k++) {
            y[k][i] = log10((titration_ph(t[k], x[i] + h) - titration_ph(t[k], x[i] - h)) / (2 * h));
        }
    }
    for (int k = 0; k < 2; k++) {
        double at = titration_steepest(t[k]);
        fprintf(values, "| titration slope | %s | steepest at %.8f mL, pH %.4f, 1e%.2f per mL |\n",
                k ? "acetic acid" : "strong acid", at, titration_ph(t[k], at), y[k][M / 2]);
    }
    Series s[2] = {{"strong acid", x, y[0], M + 1, "#1f77b4", SVG_LINE},
                   {"acetic acid", x, y[1], M + 1, "#d62728", SVG_LINE}};
    Chart c = {"Slope near the equivalence point", "NaOH added (mL)", "log10 of d(pH)/dV (1/mL)",
               24.5, 25.5, 0, 5, NULL, 0, 5};
    return svg_plot(fig_path("titration-slope.svg"), &c, s, 2);
}

/* S12: the buffer capacity against the pH. */
static int buffer(void)
{
    enum { M = 300 };
    static double x[M + 1], y[M + 1];
    int top = 0;
    for (int i = 0; i <= M; i++) {
        x[i] = 2 + 0.03 * i;
        y[i] = buffer_capacity(0.1, 1.8e-5, x[i]);
        top = x[i] > 3.5 && x[i] < 6 && y[i] > y[top] ? i : top;
        if (x[i] <= 3.5) {
            top = i;
        }
    }
    double peak = y[top];
    fprintf(values, "| titration buffer | 0.1 M acetic acid | largest near pH %.2f: %.6f mol/L (ln 10 C / 4 = "
                    "%.6f) |\n", x[top], peak, log(10) * 0.1 / 4);
    Series s[1] = {{"0.1 M acetic acid", x, y, M + 1, "#d62728", SVG_LINE}};
    Chart c = {"Buffer capacity", "pH", "base per litre and pH unit (mol/L)", 2, 11, 0, 0.09, "pKa",
               -log10(1.8e-5), 9};
    return svg_plot(fig_path("titration-buffer.svg"), &c, s, 1);
}

int figs_titration(void)
{
    return curves() | half() | slope() | buffer();
}
