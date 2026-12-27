/* Figures and measured values of docs/theory/05-brusselator.md. */
#include "../src/brusselator.h"
#include "../src/ode.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

/* S13: the same start below and above the onset. */
static int time_series(void)
{
    enum { M = 1000 };
    static double x[M + 1], y[2][M + 1];
    const double b[2] = {1.8, 2.2};
    for (int k = 0; k < 2; k++) {
        Brusselator p = {1, b[k]};
        double s[3] = {1.2, b[k], 0};
        for (int i = 0; i <= M; i++) {
            x[i] = 0.05 * i;
            y[k][i] = s[0];
            for (int j = 0; j < 5; j++) {
                ode_rk4(brusselator_derivative, &p, 3, s, 0.01);
            }
        }
    }
    Series s[2] = {{"b = 1.8, dies out", x, y[0], M + 1, "#1f77b4", SVG_LINE},
                   {"b = 2.2, grows", x, y[1], M + 1, "#d62728", SVG_LINE}};
    Chart c = {"Brusselator with a = 1", "t", "x", 0, 50, 0, 2.5, NULL, 0, 5};
    return svg_plot(fig_path("brusselator-time.svg"), &c, s, 2);
}

/* S14: growth rates against b. */
static int growth(void)
{
    enum { K = 3, D = 9 };
    const double a[K] = {0.5, 1, 1.5};
    const char *lines[K] = {"a = 0.5", "a = 1", "a = 1.5"};
    const char *colors[K] = {"#1f77b4", "#d62728", "#2ca02c"};
    double x[K][D], y[K][D], lx[K][2], ly[K][2];
    Series s[2 * K];
    for (int k = 0; k < K; k++) {
        double bc = brusselator_hopf(a[k]);
        for (int i = 0; i < D; i++) {
            Brusselator p = {a[k], bc + 0.1 * (i - 4)};
            x[k][i] = p.b;
            y[k][i] = brusselator_measured_growth(&p).growth;
        }
        for (int i = 0; i < 2; i++) {
            lx[k][i] = bc - 0.5 + i;
            ly[k][i] = 0.5 * (lx[k][i] - bc);
        }
        fprintf(values, "| brusselator growth | a = %.1f | onset found at b = %.9f (1 + a^2 = %.2f) |\n", a[k],
                brusselator_onset(a[k]), bc);
        s[k] = (Series){lines[k], lx[k], ly[k], 2, colors[k], SVG_LINE};
        s[K + k] = (Series){NULL, x[k], y[k], D, colors[k], SVG_DOTS};
    }
    Chart c = {"Growth rate of small oscillations", "b", "growth rate", 0.5, 4, -0.3, 0.4, NULL, 0, 7};
    return svg_plot(fig_path("brusselator-growth.svg"), &c, s, 2 * K);
}

/* S15: the amplitude above the onset. */
static int amplitude(void)
{
    enum { M = 200, D = 11 };
    const double above[D] = {0.001, 0.005, 0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5};
    static double lx[M + 1], ly[M + 1];
    double x[D], y[D];
    for (int i = 0; i <= M; i++) {
        Brusselator p = {1, 1.9 + 0.7 * i / M};
        lx[i] = p.b;
        ly[i] = brusselator_onset_amplitude(&p);
    }
    for (int i = 0; i < D; i++) {
        Brusselator p = {1, 2 + above[i]};
        BrusselatorCycle c;
        if (brusselator_cycle(&p, &c) != 0) {
            return -1;
        }
        x[i] = p.b;
        y[i] = c.amplitude;
        fprintf(values, "| brusselator amplitude | a = 1, b = %.3f | amplitude %.6f (formula %.6f), period "
                        "%.6f, mean of x %.10f |\n", p.b, c.amplitude, brusselator_onset_amplitude(&p),
                c.period, c.mean);
    }
    Series s[2] = {{"2a sqrt((b - bc) / (2 + a^2))", lx, ly, M + 1, "#555555", SVG_LINE},
                   {"limit cycle", x, y, D, "#d62728", SVG_DOTS}};
    Chart c = {"Amplitude above the onset, a = 1", "b", "amplitude of x", 1.9, 2.6, 0, 1.4, "bc", 2, 7};
    return svg_plot(fig_path("brusselator-amplitude.svg"), &c, s, 2);
}

/* S15: limit cycles in the plane of x and y. */
static int cycles(void)
{
    enum { K = 3, M = 1000 };
    const double b[K] = {2.1, 2.5, 3};
    const char *names[K] = {"b = 2.1", "b = 2.5", "b = 3"};
    const char *colors[K] = {"#1f77b4", "#ff9f4a", "#d62728"};
    static double x[K][M + 1], y[K][M + 1], fx[K], fy[K];
    Series s[K + 1];
    for (int k = 0; k < K; k++) {
        Brusselator p = {1, b[k]};
        BrusselatorCycle c;
        double w[3] = {1.5, b[k], 0};
        if (brusselator_cycle(&p, &c) != 0) {
            return -1;
        }
        for (int i = 0; i < 30000; i++) {
            ode_rk4(brusselator_derivative, &p, 3, w, 0.01);
        }
        for (int i = 0; i <= M; i++) {
            x[k][i] = w[0];
            y[k][i] = w[1];
            ode_rk4(brusselator_derivative, &p, 3, w, c.period / M);
        }
        fx[k] = 1;
        fy[k] = b[k];
        s[k] = (Series){names[k], x[k], y[k], M + 1, colors[k], SVG_LINE};
    }
    s[K] = (Series){"steady states", fx, fy, K, "#333333", SVG_DOTS};
    Chart c = {"Limit cycles, a = 1", "x", "y", 0, 5, 0, 5, NULL, 0, 5};
    return svg_plot(fig_path("brusselator-cycle.svg"), &c, s, K + 1);
}

int figs_brusselator(void)
{
    return time_series() | growth() | amplitude() | cycles();
}
