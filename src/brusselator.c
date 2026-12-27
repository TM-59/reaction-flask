/* The Brusselator. Theory: docs/theory/05-brusselator.md. */
#include "brusselator.h"

#include "kinetics.h"
#include "ode.h"

#include <math.h>

static const double PI = 3.14159265358979324;

/* S13 */
void brusselator_derivative(const void *p, const double *y, double *dy)
{
    const Brusselator *m = p;
    double made = y[0] * y[0] * y[1];
    dy[0] = m->a + made - (m->b + 1) * y[0];
    dy[1] = m->b * y[0] - made;
    dy[2] = y[0];
}

/* S14 */
double brusselator_hopf(double a)
{
    return 1 + a * a;
}

BrusselatorGrowth brusselator_eigenvalue(const Brusselator *p)
{
    double growth = 0.5 * (p->b - 1 - p->a * p->a), d = p->a * p->a - growth * growth;
    if (d < 0) {
        return (BrusselatorGrowth){growth + sqrt(-d), 0};
    }
    return (BrusselatorGrowth){growth, sqrt(d)};
}

/* Advance y to the next extremum of x with steps of dt: a maximum for sign = 1, a minimum for
 * sign = -1. The time inside the last step is found by bisection on shorter steps from the state
 * before it. Returns the time taken, or -1 when there is none within limit. */
static double next_extremum(const Brusselator *p, double *y, double dt, int sign, double limit)
{
    double t = 0, d[3], w[3];
    int rising = 0;
    while (t < limit) {
        for (int i = 0; i < 3; i++) {
            w[i] = y[i];
        }
        ode_rk4(brusselator_derivative, p, 3, w, dt);
        brusselator_derivative(p, w, d);
        if (rising && sign * d[0] <= 0) {
            double lo = 0, hi = dt;
            for (int it = 0; it < 50; it++) {
                double mid = 0.5 * (lo + hi);
                for (int i = 0; i < 3; i++) {
                    w[i] = y[i];
                }
                ode_rk4(brusselator_derivative, p, 3, w, mid);
                brusselator_derivative(p, w, d);
                if (sign * d[0] > 0) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            for (int i = 0; i < 3; i++) {
                y[i] = w[i];
            }
            return t + 0.5 * (lo + hi);
        }
        rising = sign * d[0] > 0;
        for (int i = 0; i < 3; i++) {
            y[i] = w[i];
        }
        t += dt;
    }
    return -1;
}

/* S13 */
BrusselatorGrowth brusselator_measured_growth(const Brusselator *p)
{
    enum { PEAKS = 12 };
    double y[3] = {p->a + 1e-8, p->b / p->a, 0}, t[PEAKS], h[PEAKS], now = 0;
    double period = 2 * PI / p->a;
    int n = 0;
    while (n < PEAKS) {
        double dt = next_extremum(p, y, period / 500, 1, 20 * period);
        if (dt < 0) {
            return (BrusselatorGrowth){NAN, 0};
        }
        now += dt;
        double height = y[0] - p->a;
        if (n >= 3 && !(height > 1e-11 && height < 1e-4)) {
            break; /* lost in rounding, or no longer small */
        }
        t[n] = now;
        h[n++] = log(height);
    }
    return (BrusselatorGrowth){kinetics_slope(t, h, n), 2 * PI * (n - 1) / (t[n - 1] - t[0])};
}

/* S14 */
double brusselator_onset(double a)
{
    /* the search stays where the steady state is a focus, |b - 1 - a^2| < 2 a */
    double lo = fmax(1, 1 + a * a - a), hi = 1 + a * a + a;
    for (int i = 0; i < 40; i++) {
        double mid = 0.5 * (lo + hi);
        Brusselator p = {a, mid};
        if (brusselator_measured_growth(&p).growth > 0) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return 0.5 * (lo + hi);
}

/* S15 */
double brusselator_onset_amplitude(const Brusselator *p)
{
    double above = p->b - brusselator_hopf(p->a);
    return above > 0 ? 2 * p->a * sqrt(above / (2 + p->a * p->a)) : 0;
}

int brusselator_cycle(const Brusselator *p, BrusselatorCycle *out)
{
    enum { CYCLES = 100000 };
    double y[3] = {1.5 * p->a, p->b / p->a, 0}, period = 2 * PI / p->a, last = -INFINITY;
    if (p->b <= brusselator_hopf(p->a)) {
        return -1;
    }
    /* Every cycle is cut at its minimum as well as at its maximum, also before it has converged:
     * the steps restart at each extremum, and the cycle closes only if they fall the same way. */
    for (int i = 0; i < CYCLES; i++) {
        double down = next_extremum(p, y, period / 1000, -1, 100 * period), low = y[0];
        double up = next_extremum(p, y, period / 1000, 1, 100 * period);
        if (down < 0 || up < 0) {
            return -1;
        }
        if (fabs(y[0] - last) < 1e-12) {
            *out = (BrusselatorCycle){down + up, 0.5 * (y[0] - low), y[2] / (down + up)};
            return 0;
        }
        last = y[0];
        y[2] = 0;
    }
    return -1;
}
