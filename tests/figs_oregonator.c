/* Figures and measured values of docs/theory/06-oregonator.md. */
#include "../src/oregonator.h"
#include "../src/ode.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>

static const Oregonator BZ = {9.90e-3, 1.98e-5, 7.62e-5, 1};

/* S16: growth rate against f. */
static int window(void)
{
    enum { M = 220, D = 9 };
    const double f[D] = {0.47, 0.49, 0.5, 0.505, 0.51, 2.35, 2.4, 2.45, 2.5};
    static double lx[M + 1], ly[M + 1];
    double x[D], y[D], ends[2];
    for (int i = 0; i <= M; i++) {
        Oregonator p = BZ;
        p.f = lx[i] = 0.4 + 0.01 * i;
        ly[i] = oregonator_eigenvalue(&p).growth;
    }
    for (int i = 0; i < D; i++) {
        Oregonator p = BZ;
        p.f = x[i] = f[i];
        y[i] = oregonator_measured_growth(&p);
        fprintf(values, "| oregonator window | f = %.3f | growth rate %.5f (trace %.5f) |\n", f[i], y[i],
                oregonator_eigenvalue(&p).growth);
    }
    for (int k = 0; k < 2; k++) {
        double lo = k ? 1.5 : 0.4, hi = k ? 3 : 0.8;
        for (int it = 0; it < 60; it++) {
            Oregonator p = BZ;
            p.f = 0.5 * (lo + hi);
            if ((oregonator_eigenvalue(&p).growth > 0) == (k == 0)) {
                hi = p.f;
            } else {
                lo = p.f;
            }
        }
        ends[k] = lo;
    }
    fprintf(values, "| oregonator window | oscillates | from f = %.6f to %.6f |\n", ends[0], ends[1]);
    double zx[2] = {0.4, 2.6}, zy[2] = {0, 0};
    Series s[3] = {{"eigenvalue, real part", lx, ly, M + 1, "#555555", SVG_LINE},
                   {"read off runs", x, y, D, "#d62728", SVG_DOTS},
                   {NULL, zx, zy, 2, "#888888", SVG_LINE}};
    Chart c = {"Growth of small deviations", "stoichiometric factor f", "growth rate (1 / unit of time)",
               0.4, 2.6, -10, 45, NULL, 0, 11};
    return svg_plot(fig_path("oregonator-window.svg"), &c, s, 3);
}

/* S17: the full model by fourth-order Runge-Kutta steps short enough for bromide, which checks the
 * stiff integrator on the way. */
static int time_series(void)
{
    enum { M = 3000 };
    static double t[M + 1], y[3][M + 1];
    OregonatorCycle c;
    if (oregonator_cycle(&BZ, 3, 1e-9, &c) != 0) {
        return -1;
    }
    double w[3] = {0.9, 0.01, 0.01}, dt = 2e-5, now = 0, marks[2] = {0, 0};
    int stored = 0, n = 0;
    for (long i = 0; stored <= M; i++) {
        if (now >= 16.0 * stored / M) {
            t[stored] = now * 50;
            for (int k = 0; k < 3; k++) {
                y[k][stored] = log10(w[k]);
            }
            stored++;
        }
        double before = w[0];
        ode_rk4(oregonator_full, &BZ, 3, w, dt);
        if (before < 0.3 && w[0] >= 0.3 && n < 2) {
            marks[n++] = now + dt * (0.3 - before) / (w[0] - before);
        }
        now += dt;
    }
    Oregonator two = BZ;
    OregonatorCycle r;
    if (oregonator_cycle(&two, 2, 1e-9, &r) != 0) {
        return -1;
    }
    fprintf(values, "| oregonator time | period of the full model | %.6f = %.1f s (Runge-Kutta %.6f); reduced "
                    "model %.6f |\n", c.period, c.period * 50, marks[1] - marks[0], r.period);
    Series s[3] = {{"x, bromous acid", t, y[0], M + 1, "#d62728", SVG_LINE},
                   {"y, bromide", t, y[1], M + 1, "#2ca02c", SVG_LINE},
                   {"z, oxidised catalyst", t, y[2], M + 1, "#1f77b4", SVG_LINE}};
    Chart chart = {"Oregonator, 0.06 M bromate and 0.02 M malonic acid", "t (s)", "log10 of x, y, z", 0,
                   800, -5, 5, NULL, 0, 5};
    return svg_plot(fig_path("oregonator-time.svg"), &chart, s, 3);
}

/* S17: T - T0 against eps. */
static int period(void)
{
    enum { D = 13 };
    double t0 = oregonator_relaxation_period(BZ.q, 1), c = oregonator_fold_coefficient(BZ.q, 1);
    double x[D], y[D], lx[2] = {-8, -2}, ly[2];
    fprintf(values, "| oregonator period | q = 7.62e-5, f = 1 | T0 = %.6f, c = %.5f |\n", t0, c);
    for (int i = 0; i < D; i++) {
        Oregonator p = {pow(10, -8 + 0.5 * i), 0, BZ.q, 1};
        OregonatorCycle o;
        if (oregonator_cycle(&p, 2, 1e-10, &o) != 0) {
            return -1;
        }
        x[i] = log10(p.eps);
        y[i] = log10(o.period - t0);
        fprintf(values, "| oregonator period | eps = %.2e | T = %.8f, (T - T0) / (c eps^(2/3)) = %.5f |\n",
                p.eps, o.period, (o.period - t0) / (c * pow(p.eps, 2.0 / 3)));
    }
    for (int i = 0; i < 2; i++) {
        ly[i] = log10(c) + 2 * lx[i] / 3;
    }
    Series s[2] = {{"c eps^(2/3)", lx, ly, 2, "#555555", SVG_LINE},
                   {"runs of the reduced model", x, y, D, "#d62728", SVG_DOTS}};
    Chart chart = {"Period beyond the relaxation limit", "log10 of eps", "log10 of T - T0", -8, -2, -5,
                   1, NULL, 0, 6};
    return svg_plot(fig_path("oregonator-period.svg"), &chart, s, 2);
}

/* S18: front speed against the catalyst level. */
static int speed(void)
{
    enum { M = 120, D = 7 };
    const double z[D] = {0.004, 0.006, 0.01, 0.02, 0.03, 0.04, 0.05};
    static double lx[M], ly[M];
    double x[D], y[D];
    int n = 0;
    for (int i = 0; i < M; i++) {
        double at = 0.0039 + 0.0005 * i, c = oregonator_front_speed(0.002, 3, at);
        if (!isnan(c)) {
            lx[n] = at;
            ly[n++] = c;
        }
    }
    Oregonator p = {0.01, 0, 0.002, 3};
    for (int i = 0; i < D; i++) {
        x[i] = z[i];
        y[i] = oregonator_wave_speed(&p, z[i], 0);
        fprintf(values, "| oregonator speed | z = %.3f | front %.5f, equation %.5f sqrt(D / eps) |\n", z[i],
                y[i], oregonator_front_speed(p.q, p.f, z[i]));
    }
    double rest = oregonator_steady(&p);
    const double eps[4] = {0.01, 0.004, 0.002, 0.001};
    for (int i = 0; i < 4; i++) {
        p.eps = eps[i];
        fprintf(values, "| oregonator speed | recovering medium, eps = %.3f | %.5f (rest %.5f) |\n", eps[i],
                oregonator_wave_speed(&p, rest, 1), oregonator_front_speed(p.q, p.f, rest));
    }
    Series s[2] = {{"travelling-wave equation", lx, ly, n, "#555555", SVG_LINE},
                   {"simulated front", x, y, D, "#d62728", SVG_DOTS}};
    Chart c = {"Speed of an oxidation front", "oxidised catalyst z ahead of the front",
               "speed / sqrt(D / eps)", 0, 0.06, 0, 2.1, NULL, 0, 6};
    return svg_plot(fig_path("oregonator-speed.svg"), &c, s, 2);
}

/* S18: one pulse in the resting medium. */
static int wave(void)
{
    enum { N = 6000 };
    static double x[N], z[N], r[N], shown[N];
    Oregonator p = {0.01, 0, 0.002, 3};
    double rest = oregonator_steady(&p);
    for (int i = 0; i < N; i++) {
        r[i] = 0.2 * i * sqrt(p.eps);
        x[i] = i < 25 ? 0.9 : rest;
        z[i] = rest;
    }
    for (long i = 0; i < 700000; i++) {
        oregonator_medium_step(&p, x, z, N, 0.2, 0.001, 1);
    }
    for (int i = 0; i < N; i++) {
        shown[i] = 4 * z[i];
    }
    Series s[2] = {{"x", r, x, N, "#d62728", SVG_LINE}, {"4 z", r, shown, N, "#1f77b4", SVG_LINE}};
    Chart c = {"Wave in the resting medium, eps = 0.01", "distance (sqrt(D) x unit of time^(1/2))",
               "x and 4 z", 0, 120, 0, 1.2, NULL, 0, 6};
    return svg_plot(fig_path("oregonator-wave.svg"), &c, s, 2);
}

int figs_oregonator(void)
{
    return window() | time_series() | period() | speed() | wave();
}
