/* The Oregonator against theory: docs/theory/06-oregonator.md (S16-S18). */
#include "../src/oregonator.h"
#include "../src/stiff.h"
#include "check.h"

#include <math.h>

/* The BZ mixture of the Scholarpedia article: 0.06 M bromate, 0.02 M malonic acid, 0.8 M H+ */
static const Oregonator BZ = {9.90e-3, 1.98e-5, 7.62e-5, 1};

/* y1' = -1000 (y1 - y2^2) - 2 y1, y2' = y1 - y2 (1 + y2) has the solution (e^-2t, e^-t) */
static void kaps(const void *p, const double *y, double *dy)
{
    (void)p;
    dy[0] = -1002 * y[0] + 1000 * y[1] * y[1];
    dy[1] = y[0] - y[1] * (1 + y[1]);
}

static void kaps_jacobian(const void *p, const double *y, double *jac)
{
    (void)p;
    jac[0] = -1002;
    jac[1] = 2000 * y[1];
    jac[2] = 1;
    jac[3] = -1 - 2 * y[1];
}

/* S16: the integrator on a stiff problem with a known solution. */
static void test_stiff_integrator(void)
{
    double error[2];
    for (int k = 0; k < 2; k++) {
        StiffSystem s = {kaps, kaps_jacobian, NULL, 2, 1e-6, 0};
        double y[2] = {1, 1}, w[2];
        int steps = 50 << k;
        for (int i = 0; i < steps; i++) {
            stiff_try(&s, y, 1.0 / steps, w);
            y[0] = w[0];
            y[1] = w[1];
        }
        error[k] = fabs(y[1] - exp(-1));
    }
    CHECK_REL(log2(error[0] / error[1]), 3, 0.1);
    StiffSystem s = {kaps, kaps_jacobian, NULL, 2, 1e-9, 0};
    double y[2] = {1, 1}, t = 0, dt = 1e-4;
    while (t < 1) {
        t += stiff_step(&s, y, &dt);
    }
    CHECK_REL(y[0], exp(-2 * t), 1e-7);
    CHECK_REL(y[1], exp(-t), 1e-7);
}

/* S16: the steady state of the full model. */
static void test_oregonator_steady_state(void)
{
    const double f[3] = {0.6, 1, 3};
    for (int i = 0; i < 3; i++) {
        Oregonator p = BZ;
        p.f = f[i];
        double x = oregonator_steady(&p), y[3] = {x, p.f * x / (p.q + x), x}, dy[3], dw[2], w[2] = {x, x};
        oregonator_full(&p, y, dy);
        oregonator_reduced(&p, w, dw);
        CHECK(x > 0 && x < 1);
        CHECK_LE(fabs(p.eps * dy[0]) + fabs(p.eps2 * dy[1]) + fabs(dy[2]) + fabs(p.eps * dw[0]), 1e-14);
    }
}

/* The trace of the reduced model times eps, zero at the ends of the oscillating range. */
static double trace(double q, double f, double eps)
{
    double b = 1 - f - q, x = 0.5 * (b + sqrt(b * b + 4 * q * (1 + f)));
    return 1 - 2 * x - 2 * q * f * x / ((x + q) * (x + q)) - eps;
}

/* S16: small deviations grow between two values of f and die out outside. */
static void test_oregonator_oscillates_between_two_values_of_f(void)
{
    const double from[2][2] = {{0.4, 0.8}, {1.5, 3}};
    for (int i = 0; i < 2; i++) {
        double lo = from[i][0], hi = from[i][1];
        for (int it = 0; it < 60; it++) {
            double mid = 0.5 * (lo + hi);
            if ((trace(BZ.q, mid, BZ.eps) > 0) == (i == 0)) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        for (int k = -1; k <= 1; k += 2) {
            Oregonator p = BZ;
            p.f = lo * (1 + 0.002 * k);
            double growth = 0.5 * trace(p.q, p.f, p.eps) / p.eps;
            CHECK((growth > 0) == ((k > 0) == (i == 0)));
            CHECK_REL(oregonator_eigenvalue(&p).growth, growth, 1e-9);
            CHECK_REL(oregonator_measured_growth(&p), growth, 0.01);
        }
    }
}

/* S17: period = T0 + c eps^(2/3) + ... in the reduced model. */
static void test_oregonator_period_scaling(void)
{
    enum { N = 3 };
    const double eps[N] = {1e-5, 1e-6, 1e-7};
    double t0 = oregonator_relaxation_period(BZ.q, 1), c = oregonator_fold_coefficient(BZ.q, 1);
    double m[N][N + 1], excess[N];
    for (int i = 0; i < N; i++) {
        Oregonator p = {eps[i], 0, BZ.q, 1};
        OregonatorCycle o;
        CHECK(oregonator_cycle(&p, 2, 1e-10, &o) == 0);
        excess[i] = (o.period - t0) / pow(eps[i], 2.0 / 3);
        m[i][0] = 1;
        m[i][1] = cbrt(eps[i]) * log(1 / eps[i]);
        m[i][2] = cbrt(eps[i]);
        m[i][3] = excess[i];
    }
    CHECK(fabs(excess[2] / c - 1) < fabs(excess[1] / c - 1));
    CHECK(fabs(excess[1] / c - 1) < fabs(excess[0] / c - 1));
    /* remove the next two terms, eps ln(1/eps) and eps, by elimination */
    for (int i = N - 1; i > 0; i--) {
        for (int r = 0; r < i; r++) {
            double w = m[r][i] / m[i][i];
            for (int j = 0; j <= N; j++) {
                m[r][j] -= w * m[i][j];
            }
        }
    }
    CHECK_REL(m[0][3] / m[0][0], c, 0.05);
}

/* S17: the full model comes to the reduced one linearly in eps2. */
static void test_oregonator_reduction(void)
{
    Oregonator p = BZ;
    OregonatorCycle two, a, b;
    CHECK(oregonator_cycle(&p, 2, 1e-9, &two) == 0);
    p.eps2 = 2e-7;
    CHECK(oregonator_cycle(&p, 3, 1e-9, &a) == 0);
    p.eps2 = 1e-7;
    CHECK(oregonator_cycle(&p, 3, 1e-9, &b) == 0);
    CHECK_REL((a.period - two.period) / (b.period - two.period), 2, 0.05);
}

/* S18: the simulated front against the travelling-wave equation, with the catalyst held fixed. */
static void test_oregonator_front_speed(void)
{
    const double z[3] = {0.004, 0.01, 0.03};
    Oregonator p = {0.01, 0, 0.002, 3};
    double last = 2;
    for (int i = 0; i < 3; i++) {
        double c = oregonator_front_speed(p.q, p.f, z[i]);
        CHECK(c > 0 && c < last);
        CHECK_REL(oregonator_wave_speed(&p, z[i], 0), c, 0.005);
        last = c;
    }
    /* no jumps between those levels either: the speed falls evenly with z */
    double before = oregonator_front_speed(p.q, p.f, 0.004), step = 0;
    for (int i = 1; i < 100; i++) {
        double c = oregonator_front_speed(p.q, p.f, 0.004 + 0.0005 * i);
        CHECK(c < before && (i == 1 || before - c < 1.01 * step));
        step = before - c;
        before = c;
    }
}

/* S18: waves in the resting, excitable medium come to the same speed for eps -> 0. */
static void test_oregonator_wave_speed(void)
{
    Oregonator p = {0.002, 0, 0.002, 3};
    double rest = oregonator_steady(&p), c = oregonator_front_speed(p.q, p.f, rest);
    CHECK_REL(rest, 0.004, 0.02);
    CHECK(oregonator_eigenvalue(&p).growth < 0);
    double two = oregonator_wave_speed(&p, rest, 1);
    p.eps = 0.001;
    double one = oregonator_wave_speed(&p, rest, 1);
    CHECK(two < one && one < c);
    CHECK_REL(2 * one - two, c, 0.01);
}

int main(void)
{
    RUN(test_stiff_integrator);
    RUN(test_oregonator_steady_state);
    RUN(test_oregonator_oscillates_between_two_values_of_f);
    RUN(test_oregonator_period_scaling);
    RUN(test_oregonator_reduction);
    RUN(test_oregonator_front_speed);
    RUN(test_oregonator_wave_speed);
    CHECK_DONE();
}
