/* Chemical equilibrium against theory: docs/theory/03-equilibrium.md (S07-S09). The expected
 * compositions are solved here by the quadratic formula, independently of src/equilibrium.c. */
#include "../src/arrhenius.h"
#include "../src/equilibrium.h"
#include "../src/kinetics.h"
#include "check.h"

#include <math.h>

/* CH3COOH + C2H5OH = CH3COOC2H5 + H2O in dioxane, K = 4 (OpenStax Chemistry 2e, section 13.4) */
static const Reaction ESTER = {4, {-1, -1, 1, 1}, 0.02, 0.005};
/* H2 + I2 = 2 HI at 400 C, K = 50 (OpenStax Chemistry 2e, section 13.3) */
static const Reaction IODIDE = {3, {-1, -1, 2}, 0.5, 0.01};

/* S07: whatever the start, the rates balance at Q = kf / kr. */
static void test_equilibrium_does_not_depend_on_the_start(void)
{
    const double start[4][4] = {{1, 1, 0, 0}, {0, 0, 1, 1}, {0.2, 0.2, 0.8, 0.8}, {0.9, 0.9, 0.1, 0.1}};
    for (int i = 0; i < 4; i++) {
        double c[4];
        for (int j = 0; j < 4; j++) {
            c[j] = start[i][j];
        }
        CHECK(reaction_run(&ESTER, c) > 0);
        CHECK_REL(c[0], 1.0 / 3, 1e-10);
        CHECK_REL(c[2], 2.0 / 3, 1e-10);
        CHECK_REL(reaction_quotient(&ESTER, c), 4, 1e-10);
    }
    /* the source: 0.18 M of acid and alcohol, 0.37 M of ester and water */
    double c[4] = {0.15, 0.15, 0.40, 0.40}, e[4] = {0.15, 0.15, 0.40, 0.40};
    CHECK(reaction_run(&ESTER, c) > 0);
    CHECK_REL(c[0], 0.15 + 0.1 / 3, 1e-10);
    CHECK_REL(c[3], 0.40 - 0.1 / 3, 1e-10);
    CHECK_REL(equilibrium_shift(&ESTER, 4, e), -0.1 / 3, 1e-10);
}

/* S07: close to equilibrium the deviation decays as exp(-t / tau). */
static void test_equilibrium_relaxation_rate(void)
{
    enum { N = 200 };
    double c[3] = {0.1, 0.1, 0.1 * sqrt(50)}, t[N + 1], y[N + 1];
    double rate = 0.5 * (c[0] + c[1]) + 4 * 0.01 * c[2], eq = c[0];
    CHECK_REL(reaction_relaxation(&IODIDE, c), rate, 1e-12);
    c[0] += 1e-5;
    c[1] += 1e-5;
    c[2] -= 2e-5;
    for (int i = 0; i <= N; i++) {
        t[i] = 0.02 * i / rate;
        y[i] = log(fabs(c[0] - eq));
        reaction_step(&IODIDE, c, 0.02 / rate);
    }
    CHECK_REL(-kinetics_slope(t, y, N + 1), rate, 1e-4);
}

/* H2 + I2 = 2 HI from a, b, h: the extent x with (h + 2x)^2 = 50 (a - x)(b - x). */
static double iodide_extent(double a, double b, double h)
{
    double p = 50 - 4, q = -(50 * (a + b) + 4 * h), r = 50 * a * b - h * h;
    return 2 * r / (-q + sqrt(q * q - 4 * p * r));
}

/* S08: add or take away a substance at equilibrium and let the mixture react again. */
static void test_equilibrium_shifts_against_the_disturbance(void)
{
    double h0 = 0.1 * sqrt(50);
    const double add[4][3] = {{0.1, 0, 0}, {0, 0.05, 0}, {0, 0, 0.5}, {0, 0, -0.5}};
    const int towards_products[4] = {1, 1, 0, 1};
    for (int i = 0; i < 4; i++) {
        double c[3] = {0.1 + add[i][0], 0.1 + add[i][1], h0 + add[i][2]};
        double before[3] = {c[0], c[1], c[2]}, x = iodide_extent(c[0], c[1], c[2]);
        CHECK((reaction_quotient(&IODIDE, c) < 50) == towards_products[i]);
        CHECK(reaction_run(&IODIDE, c) > 0);
        CHECK_REL(before[0] - c[0], x, 1e-9);
        CHECK_REL(c[2] - before[2], 2 * x, 1e-9);
        CHECK((x > 0) == towards_products[i]);
        CHECK_REL(reaction_quotient(&IODIDE, c), 50, 1e-10);
        CHECK_REL(equilibrium_shift(&IODIDE, 50, before), x, 1e-9);
        /* the disturbance is weakened but not undone */
        double left = i == 0 ? c[0] - 0.1 : i == 1 ? c[1] - 0.1 : c[2] - h0;
        double given = add[i][0] + add[i][1] + add[i][2];
        CHECK(left / given > 0 && left / given < 1);
    }
}

/* S08: compression favours the side with fewer molecules. */
static void test_equilibrium_shifts_with_the_volume(void)
{
    /* N2O4 = 2 NO2 with K = 0.0125 mol/L: a = 0.05, x = 0.025 */
    Reaction r = {2, {-1, 2}, 0.125, 10};
    double c[2] = {0.05, 0.025}, k = 0.0125;
    CHECK_REL(reaction_quotient(&r, c), k, 1e-12);
    c[0] *= 2;
    c[1] *= 2;
    CHECK(reaction_run(&r, c) > 0);
    /* (2a - x) 2 ... : y^2 = K (T - y / 2) with T = 2 (0.05 + 0.0125) */
    double y = (-k / 2 + sqrt(k * k / 4 + 4 * k * 0.125)) / 2;
    CHECK_REL(c[1], y, 1e-10);
    CHECK(c[1] < 0.05 && c[1] > 0.025);
    /* the same number of molecules on both sides: nothing happens */
    double h[3] = {0.2, 0.2, 0.2 * sqrt(50)};
    CHECK(fabs(reaction_rate(&IODIDE, h)) < 1e-15);
}

/* S09: with Arrhenius rates in both directions K follows van 't Hoff's equation. */
static void test_equilibrium_constant_follows_van_t_hoff(void)
{
    /* N2O4 = 2 NO2, dH = 57.20 kJ/mol; K and the rates are set at 298.15 K */
    enum { N = 6 };
    const double dh = 57.20e3, k0 = 4.6e-3, ea = 20e3;
    double x[N], y[N];
    for (int i = 0; i < N; i++) {
        double t = 260 + 20 * i, d = (1 / t - 1 / 298.15) / 8.31446261815324;
        Reaction r = {2, {-1, 2}, k0 * 1e3 * exp(-(ea + dh) * d), 1e3 * exp(-ea * d)};
        double c[2] = {0.05, 0};
        CHECK(reaction_run(&r, c) > 0);
        x[i] = 1 / t;
        y[i] = log(reaction_quotient(&r, c));
        CHECK_REL(exp(y[i]), van_t_hoff(k0, 298.15, dh, t), 1e-9);
    }
    CHECK_REL(kinetics_slope(x, y, N), -dh / 8.31446261815324, 1e-9);
}

int main(void)
{
    RUN(test_equilibrium_does_not_depend_on_the_start);
    RUN(test_equilibrium_relaxation_rate);
    RUN(test_equilibrium_shifts_against_the_disturbance);
    RUN(test_equilibrium_shifts_with_the_volume);
    RUN(test_equilibrium_constant_follows_van_t_hoff);
    CHECK_DONE();
}
