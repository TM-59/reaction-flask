/* Regenerates the figures of docs/theory and the measured values quoted there:
 *   ./theory_figs docs/theory/figures
 * The figures of the later pages are in tests/figs_*.c. Every curve is computed by src/; nothing is
 * drawn by hand. */
#include "../src/kinetics.h"
#include "../src/svg.h"
#include "figs.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

enum { STEPS = 2000, EVERY = 200, DOTS = STEPS / EVERY + 1, STRIDE = 10, LINE = STEPS / STRIDE + 1 };

static const double K = 0.3, DT = 0.01;
static char dir[512];
FILE *values;

const char *fig_path(const char *name)
{
    static char buf[600];
    snprintf(buf, sizeof buf, "%s/%s", dir, name);
    return buf;
}

static double law(int order, double a0, double t)
{
    return order == 1 ? kinetics_first_order(K, a0, t) : kinetics_second_order(K, a0, t);
}

/* S01: log10 of the relative error at t = 20 s against log10 dt, with slope-4 guide lines. */
static int convergence(void)
{
    enum { N = 7 };
    const double steps[N] = {1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625};
    static double ex[2][N], ey[2][N], gx[2][2], gy[2][2];
    static double a[1281];
    Series s[4];
    const char *colors[2] = {"#1f77b4", "#d62728"};
    const char *dots[2] = {"first order", "second order"};
    const char *lines[2] = {"slope 4, first order", "slope 4, second order"};
    for (int o = 0; o < 2; o++) {
        int order = o + 1;
        for (int i = 0; i < N; i++) {
            int n = (int)lround(20 / steps[i]);
            if (kinetics_integrate(K, order, 1.0, steps[i], n, a) != 0) {
                return -1;
            }
            double want = law(order, 1.0, 20);
            ex[o][i] = log10(steps[i]);
            ey[o][i] = log10(fabs(a[n] - want) / want);
            fprintf(values, "| convergence | order %d, dt = %.6f s | relative error at 20 s %.3e |\n",
                    order, steps[i], fabs(a[n] - want) / want);
        }
        gx[o][0] = ex[o][0];
        gx[o][1] = ex[o][N - 1];
        gy[o][1] = ey[o][N - 1];
        gy[o][0] = gy[o][1] + 4 * (gx[o][0] - gx[o][1]);
        s[o] = (Series){dots[o], ex[o], ey[o], N, colors[o], SVG_DOTS};
        s[2 + o] = (Series){lines[o], gx[o], gy[o], 2, colors[o], SVG_LINE};
    }
    Chart c = {"Runge-Kutta error at t = 20 s", "log10 dt (s)", "log10 relative error",
               0, 0, 0, 0, NULL, 0, 0};
    return svg_plot(fig_path("convergence.svg"), &c, s, 4);
}

/* S02 and S03: a(t) of both orders, laws as lines and the numerical solution as dots. */
static int concentration(void)
{
    static double a[2][STEPS + 1], lx[LINE], ly[2][LINE], dx[DOTS], dy[2][DOTS];
    Series s[4];
    for (int o = 0; o < 2; o++) {
        if (kinetics_integrate(K, o + 1, 1.0, DT, STEPS, a[o]) != 0) {
            return -1;
        }
        for (int i = 0; i < LINE; i++) {
            lx[i] = i * STRIDE * DT;
            ly[o][i] = law(o + 1, 1.0, lx[i]);
        }
        for (int j = 0; j < DOTS; j++) {
            dx[j] = j * EVERY * DT;
            dy[o][j] = a[o][j * EVERY];
            fprintf(values, "| concentration | order %d, t = %4.1f s | numerical %.10f, law %.10f |\n",
                    o + 1, dx[j], dy[o][j], law(o + 1, 1.0, dx[j]));
        }
    }
    s[0] = (Series){"first order, a0 exp(-kt)", lx, ly[0], LINE, "#1f77b4", SVG_LINE};
    s[1] = (Series){"first order, numerical", dx, dy[0], DOTS, "#1f77b4", SVG_DOTS};
    s[2] = (Series){"second order, a0/(1 + k a0 t)", lx, ly[1], LINE, "#d62728", SVG_LINE};
    s[3] = (Series){"second order, numerical", dx, dy[1], DOTS, "#d62728", SVG_DOTS};
    Chart c = {"Concentration, k = 0.3, a0 = 1 mol/L", "t (s)", "a (mol/L)", 0, 20, 0, 1.2,
               NULL, 0, 4};
    return svg_plot(fig_path("concentration.svg"), &c, s, 4);
}

/* S02 or S03: the straight-line plot, ln(a/a0) for order 1 and 1/a for order 2. */
static int linearised(int order)
{
    static double a[STEPS + 1], t[STEPS + 1], y[STEPS + 1], lx[2], ly[2], dx[DOTS], dy[DOTS];
    if (kinetics_integrate(K, order, 1.0, DT, STEPS, a) != 0) {
        return -1;
    }
    for (int i = 0; i <= STEPS; i++) {
        t[i] = i * DT;
        y[i] = order == 1 ? log(a[i]) : 1 / a[i];
    }
    for (int j = 0; j < DOTS; j++) {
        dx[j] = t[j * EVERY];
        dy[j] = y[j * EVERY];
    }
    double slope = kinetics_slope(t, y, STEPS + 1);
    fprintf(values, "| %s | order %d, least-squares slope | %.12f (theory %+.12f) |\n",
            order == 1 ? "ln a" : "1/a", order, slope, order == 1 ? -K : K);
    lx[0] = 0;
    lx[1] = 20;
    ly[0] = order == 1 ? 0 : 1;
    ly[1] = ly[0] + (order == 1 ? -K : K) * 20;
    Series s[2] = {
        {order == 1 ? "ln a0 - kt" : "1/a0 + kt", lx, ly, 2, "#555555", SVG_LINE},
        {"numerical", dx, dy, DOTS, order == 1 ? "#1f77b4" : "#d62728", SVG_DOTS},
    };
    Chart c1 = {"First order: ln(a/a0) is a straight line of slope -k", "t (s)", "ln(a/a0)",
                0, 20, 0, 0, NULL, 0, 4};
    Chart c2 = {"Second order: 1/a is a straight line of slope k", "t (s)", "1/a (L/mol)",
                0, 20, 0, 0, NULL, 0, 4};
    return svg_plot(fig_path(order == 1 ? "first-order-log.svg" : "second-order-inverse.svg"),
                    order == 1 ? &c1 : &c2, s, 2);
}

/* S04: half-lives against a0, formulas as lines and measured values as dots. */
static int half_life(void)
{
    enum { L = 100, D = 8 };
    static double lx[L], l1[L], l2[L], dx[D], d1[D], d2[D];
    for (int i = 0; i < L; i++) {
        lx[i] = 0.25 + i * (4.0 - 0.25) / (L - 1);
        l1[i] = kinetics_half_life(K, 1, lx[i]);
        l2[i] = kinetics_half_life(K, 2, lx[i]);
    }
    for (int j = 0; j < D; j++) {
        dx[j] = 0.5 * (j + 1);
        d1[j] = kinetics_time_to_reach(K, 1, dx[j], DT, dx[j] / 2, 1e4);
        d2[j] = kinetics_time_to_reach(K, 2, dx[j], DT, dx[j] / 2, 1e4);
        fprintf(values,
                "| half-life | a0 = %.1f mol/L | first order %.10f (ln 2/k %.10f), second order "
                "%.10f (1/(k a0) %.10f) |\n",
                dx[j], d1[j], kinetics_half_life(K, 1, dx[j]), d2[j],
                kinetics_half_life(K, 2, dx[j]));
    }
    Series s[4] = {
        {"first order, ln 2 / k", lx, l1, L, "#1f77b4", SVG_LINE},
        {"first order, measured", dx, d1, D, "#1f77b4", SVG_DOTS},
        {"second order, 1 / (k a0)", lx, l2, L, "#d62728", SVG_LINE},
        {"second order, measured", dx, d2, D, "#d62728", SVG_DOTS},
    };
    Chart c = {"Half-life against initial concentration, k = 0.3", "a0 (mol/L)",
               "half-life (s)", 0, 4, 0, 14, NULL, 0, 7};
    return svg_plot(fig_path("half-life.svg"), &c, s, 4);
}

int main(int argc, char **argv)
{
    if (argc != 2 || strlen(argv[1]) >= sizeof dir) {
        fprintf(stderr, "usage: %s <output directory>\n", argv[0]);
        return 2;
    }
    strcpy(dir, argv[1]);
    values = fopen(fig_path("values.md"), "w");
    if (!values) {
        perror("values.md");
        return 1;
    }
    fprintf(values, "# Measured values\n\nWritten by `make theory-figs` (tests/theory_figs.c); "
                    "do not edit by hand.\n\nk = %.1f, dt = %.2f s unless stated.\n\n"
                    "| Figure | Point | Value |\n|---|---|---|\n",
            K, DT);
    int bad = convergence() | concentration() | linearised(1) | linearised(2) | half_life() |
              figs_arrhenius() | figs_equilibrium() | figs_titration() | figs_brusselator() |
              figs_oregonator();
    if (fclose(values) != 0 || bad) {
        fprintf(stderr, "theory_figs: could not write every figure\n");
        return 1;
    }
    return 0;
}
