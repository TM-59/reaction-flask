/* The Brusselator against theory: docs/theory/05-brusselator.md (S13-S15). */
#include "../src/brusselator.h"
#include "../src/ode.h"
#include "check.h"

#include <math.h>

/* S13: growth rate and frequency of small oscillations against the eigenvalues. */
static void test_brusselator_small_oscillations(void)
{
    const double a[3] = {0.5, 1, 2};
    for (int i = 0; i < 3; i++) {
        for (int k = -1; k <= 1; k += 2) {
            Brusselator p = {a[i], 1 + a[i] * a[i] + 0.1 * k};
            double growth = 0.05 * k, omega = sqrt(a[i] * a[i] - growth * growth);
            BrusselatorGrowth e = brusselator_eigenvalue(&p), m = brusselator_measured_growth(&p);
            CHECK_REL(e.growth, growth, 1e-12);
            CHECK_REL(e.omega, omega, 1e-12);
            CHECK_REL(m.growth, growth, 1e-5);
            CHECK_REL(m.omega, omega, 1e-6);
            double y[3] = {p.a, p.b / p.a, 0}, dy[3];
            brusselator_derivative(&p, y, dy);
            CHECK(fabs(dy[0]) + fabs(dy[1]) < 1e-14);
        }
    }
}

/* S14: the onset found on simulated runs is at b = 1 + a^2. */
static void test_brusselator_onset_is_at_the_hopf_point(void)
{
    const double a[4] = {0.5, 1, 2, 3};
    for (int i = 0; i < 4; i++) {
        CHECK_REL(brusselator_onset(a[i]), 1 + a[i] * a[i], 1e-6);
        CHECK_REL(brusselator_hopf(a[i]), 1 + a[i] * a[i], 1e-15);
    }
}

/* S14: below the onset even a large disturbance dies out, so the onset has no hysteresis. */
static void test_brusselator_is_quiet_below_the_onset(void)
{
    Brusselator p = {1, 1.95};
    double y[3] = {2.5, 1, 0};
    for (int i = 0; i < 80000; i++) {
        ode_rk4(brusselator_derivative, &p, 3, y, 0.01);
    }
    CHECK_LE(fabs(y[0] - 1), 1e-6);
    CHECK_REL(y[1], 1.95, 1e-6);
}

/* S15: the amplitude starts from zero as the square root of the distance from the onset. */
static void test_brusselator_amplitude_grows_as_a_square_root(void)
{
    const double a[3] = {0.5, 1, 2};
    for (int i = 0; i < 3; i++) {
        BrusselatorCycle near, far;
        Brusselator p = {a[i], 1 + a[i] * a[i] + 0.001}, q = {a[i], 1 + a[i] * a[i] + 0.004};
        CHECK(brusselator_cycle(&p, &near) == 0);
        CHECK(brusselator_cycle(&q, &far) == 0);
        CHECK_REL(near.amplitude, 2 * a[i] * sqrt(0.001 / (2 + a[i] * a[i])), 0.005);
        CHECK_REL(brusselator_onset_amplitude(&p), 2 * a[i] * sqrt(0.001 / (2 + a[i] * a[i])), 1e-9);
        CHECK_REL(far.amplitude / near.amplitude, 2, 0.02);
        CHECK_REL(near.period, 2 * acos(-1) / a[i], 0.005);
    }
}

/* S15: the mean of x over a cycle is a, however strong the oscillation. */
static void test_brusselator_mean_is_the_feed(void)
{
    const double b[3] = {2.1, 3, 5};
    for (int i = 0; i < 3; i++) {
        Brusselator p = {1, b[i]};
        BrusselatorCycle c;
        CHECK(brusselator_cycle(&p, &c) == 0);
        CHECK_REL(c.mean, 1, 1e-8);
        CHECK(c.amplitude > 0.1);
    }
}

int main(void)
{
    RUN(test_brusselator_small_oscillations);
    RUN(test_brusselator_onset_is_at_the_hopf_point);
    RUN(test_brusselator_is_quiet_below_the_onset);
    RUN(test_brusselator_amplitude_grows_as_a_square_root);
    RUN(test_brusselator_mean_is_the_feed);
    CHECK_DONE();
}
