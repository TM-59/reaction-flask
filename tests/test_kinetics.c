/* The rate laws against theory: docs/theory/01-rate-laws.md (S01-S04). The exact laws are written
 * out here again, independently of src/kinetics.c, so a wrong formula there cannot pass. */
#include "../src/kinetics.h"
#include "check.h"

#include <math.h>

enum { STEPS = 2000 }; /* 20 s at dt = 0.01 s */

static const double K = 0.3, DT = 0.01;

static double exact(int order, double a0, double t)
{
    return order == 1 ? a0 * exp(-K * t) : a0 / (1 + K * a0 * t);
}

/* Relative error at t = 20 s of an integration with step dt. */
static double error_at_20(int order, double dt)
{
    static double a[4001];
    int steps = (int)lround(20 / dt);
    if (steps > 4000 || kinetics_integrate(K, order, 1.0, dt, steps, a) != 0) {
        return NAN;
    }
    return fabs(a[steps] - exact(order, 1.0, 20)) / exact(order, 1.0, 20);
}

/* S01: halving the step divides the error by 2^4. */
static void test_rk4_error_falls_as_dt_to_the_fourth(void)
{
    for (int order = 1; order <= 2; order++) {
        double observed = log2(error_at_20(order, 0.2) / error_at_20(order, 0.1));
        CHECK_REL(observed, 4.0, 0.025);
    }
}

/* Largest relative difference from the exact law over 0 <= t <= 20 s, and the slope of the
 * linearised quantity (ln a for order 1, 1/a for order 2) against t. */
static void compare(int order, double *worst, double *slope)
{
    static double a[STEPS + 1], t[STEPS + 1], y[STEPS + 1];
    *worst = INFINITY;
    *slope = NAN;
    if (kinetics_integrate(K, order, 1.0, DT, STEPS, a) != 0) {
        return;
    }
    *worst = 0;
    for (int i = 0; i <= STEPS; i++) {
        t[i] = i * DT;
        double want = exact(order, 1.0, t[i]);
        double law = order == 1 ? kinetics_first_order(K, 1.0, t[i])
                                : kinetics_second_order(K, 1.0, t[i]);
        *worst = fmax(*worst, fabs(a[i] - want) / want);
        *worst = fmax(*worst, fabs(law - want) / want);
        y[i] = order == 1 ? log(a[i]) : 1 / a[i];
    }
    *slope = kinetics_slope(t, y, STEPS + 1);
}

/* S02 */
static void test_first_order_matches_integrated_law(void)
{
    double worst, slope;
    compare(1, &worst, &slope);
    CHECK_LE(worst, 1e-8);
    CHECK_REL(slope, -K, 1e-8);
}

/* S03 */
static void test_second_order_matches_integrated_law(void)
{
    double worst, slope;
    compare(2, &worst, &slope);
    CHECK_LE(worst, 1e-8);
    CHECK_REL(slope, K, 1e-8);
}

/* Time of the first halving (a0 -> a0/2) and of the second (a0/2 -> a0/4) on the numerical solution. */
static void halvings(int order, double a0, double *first, double *second)
{
    double t2 = kinetics_time_to_reach(K, order, a0, DT, a0 / 2, 1e4);
    double t4 = kinetics_time_to_reach(K, order, a0, DT, a0 / 4, 1e4);
    *first = t2;
    *second = t4 - t2;
}

/* S04, first order: ln 2 / k from every starting concentration. */
static void test_first_order_half_life_does_not_depend_on_a0(void)
{
    const double a0[3] = {0.1, 1, 10};
    double want = log(2) / K;
    for (int i = 0; i < 3; i++) {
        double first, second;
        halvings(1, a0[i], &first, &second);
        CHECK_REL(first, want, 1e-8);
        CHECK_REL(second, want, 1e-8);
        CHECK_REL(kinetics_half_life(K, 1, a0[i]), want, 1e-12);
    }
}

/* S04, second order: 1 / (k a0), and the next half-life twice as long. */
static void test_second_order_half_life_is_one_over_k_a0(void)
{
    const double a0[3] = {0.5, 1, 2};
    for (int i = 0; i < 3; i++) {
        double first, second, want = 1 / (K * a0[i]);
        halvings(2, a0[i], &first, &second);
        CHECK_REL(first, want, 1e-8);
        CHECK_REL(second, 2 * want, 1e-8);
        CHECK_REL(kinetics_half_life(K, 2, a0[i]), want, 1e-12);
    }
}

int main(void)
{
    RUN(test_rk4_error_falls_as_dt_to_the_fourth);
    RUN(test_first_order_matches_integrated_law);
    RUN(test_second_order_matches_integrated_law);
    RUN(test_first_order_half_life_does_not_depend_on_a0);
    RUN(test_second_order_half_life_is_one_over_k_a0);
    CHECK_DONE();
}
