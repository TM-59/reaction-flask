/* Rate laws of one reactant. Theory: docs/theory/01-rate-laws.md. */
#include "kinetics.h"

#include <math.h>

/* S01: the rate k a^n. */
double kinetics_rate(double k, int order, double a)
{
    return order == 1 ? k * a : k * a * a;
}

/* S01: one classical Runge-Kutta step of da/dt = -k a^n. */
double kinetics_step(double k, int order, double a, double dt)
{
    double k1 = -kinetics_rate(k, order, a);
    double k2 = -kinetics_rate(k, order, a + 0.5 * dt * k1);
    double k3 = -kinetics_rate(k, order, a + 0.5 * dt * k2);
    double k4 = -kinetics_rate(k, order, a + dt * k3);
    return a + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
}

int kinetics_integrate(double k, int order, double a0, double dt, int steps, double *a)
{
    if ((order != 1 && order != 2) || !(k > 0) || !(a0 > 0) || !(dt > 0) || steps < 0 || !a) {
        return -1;
    }
    a[0] = a0;
    for (int i = 0; i < steps; i++) {
        a[i + 1] = kinetics_step(k, order, a[i], dt);
    }
    return 0;
}

/* S02 */
double kinetics_first_order(double k, double a0, double t)
{
    return a0 * exp(-k * t);
}

/* S03 */
double kinetics_second_order(double k, double a0, double t)
{
    return a0 / (1 + k * a0 * t);
}

/* S04 */
double kinetics_half_life(double k, int order, double a0)
{
    if (order == 1) {
        return log(2) / k;
    }
    if (order == 2) {
        return 1 / (k * a0);
    }
    return -1;
}

/* The cubic Hermite interpolant on one step at fraction s in [0, 1], from the values a0, a1 and the
 * derivatives d0, d1 at both ends of a step of length h. */
static double hermite(double a0, double a1, double d0, double d1, double h, double s)
{
    double s2 = s * s, s3 = s2 * s;
    return (2 * s3 - 3 * s2 + 1) * a0 + (s3 - 2 * s2 + s) * h * d0 + (-2 * s3 + 3 * s2) * a1 +
           (s3 - s2) * h * d1;
}

/* S04: the time at which the numerical solution falls to level. */
double kinetics_time_to_reach(double k, int order, double a0, double dt, double level, double tmax)
{
    if ((order != 1 && order != 2) || !(k > 0) || !(dt > 0) || !(level > 0) || !(level < a0)) {
        return -1;
    }
    double a = a0;
    for (long i = 0; i * dt < tmax; i++) {
        double next = kinetics_step(k, order, a, dt);
        if (next <= level) {
            /* The concentration falls monotonically, so bisection on the interpolant converges. */
            double d0 = -kinetics_rate(k, order, a), d1 = -kinetics_rate(k, order, next);
            double lo = 0, hi = 1;
            for (int it = 0; it < 60; it++) {
                double mid = 0.5 * (lo + hi);
                if (hermite(a, next, d0, d1, dt, mid) > level) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            return (i + 0.5 * (lo + hi)) * dt;
        }
        a = next;
    }
    return -1;
}

double kinetics_slope(const double *x, const double *y, int n)
{
    if (n < 2) {
        return NAN;
    }
    double mx = 0, my = 0;
    for (int i = 0; i < n; i++) {
        mx += x[i];
        my += y[i];
    }
    mx /= n;
    my /= n;
    double sxy = 0, sxx = 0;
    for (int i = 0; i < n; i++) {
        sxy += (x[i] - mx) * (y[i] - my);
        sxx += (x[i] - mx) * (x[i] - mx);
    }
    return sxy / sxx;
}
