/* The Arrhenius law. Theory: docs/theory/02-arrhenius.md. */
#include "arrhenius.h"

#include "kinetics.h"

#include <math.h>

static const double PI = 3.14159265358979324;

/* S05 */
double arrhenius_rate(double a, double ea, double t)
{
    return a * exp(-ea / (GAS_CONSTANT * t));
}

double arrhenius_energy(double k1, double t1, double k2, double t2)
{
    return GAS_CONSTANT * log(k2 / k1) / (1 / t1 - 1 / t2);
}

int arrhenius_fit(const double *t, const double *k, int n, double *a, double *ea)
{
    enum { MAX = 64 };
    double x[MAX], y[MAX], mx = 0, my = 0;
    if (n < 2 || n > MAX) {
        return -1;
    }
    for (int i = 0; i < n; i++) {
        if (!(t[i] > 0) || !(k[i] > 0)) {
            return -1;
        }
        x[i] = 1 / t[i];
        y[i] = log(k[i]);
        mx += x[i] / n;
        my += y[i] / n;
    }
    double slope = kinetics_slope(x, y, n);
    *ea = -GAS_CONSTANT * slope;
    *a = exp(my - slope * mx);
    return 0;
}

/* S05: three half-lives of the decay of S01, then the straight-line plot of S02 or S03. */
double arrhenius_measured_rate(double a, double ea, double t, int order, double a0)
{
    enum { STEPS = 400 };
    double c[STEPS + 1], x[STEPS + 1], y[STEPS + 1], k = arrhenius_rate(a, ea, t);
    if ((order != 1 && order != 2) || !(k > 0) || !(a0 > 0)) {
        return -1;
    }
    double dt = 3 * kinetics_half_life(k, order, a0) / STEPS;
    if (kinetics_integrate(k, order, a0, dt, STEPS, c) != 0) {
        return -1;
    }
    for (int i = 0; i <= STEPS; i++) {
        x[i] = i * dt;
        y[i] = order == 1 ? -log(c[i]) : 1 / c[i];
    }
    return kinetics_slope(x, y, STEPS + 1);
}

/* S06 */
double collision_cross_section(const Collision *c, double e)
{
    return e > c->e0 ? PI * c->d * c->d * (1 - c->e0 / e) : 0;
}

/* S06: Simpson's rule over E / kT from the threshold to 40 above it. */
double collision_rate(const Collision *c, double t)
{
    enum { N = 4000 };
    double rt = GAS_CONSTANT * t, h = 40.0 / N, sum = 0;
    for (int i = 0; i <= N; i++) {
        double w = i * h, e = c->e0 + w * rt;
        int weight = i == 0 || i == N ? 1 : i % 2 ? 4 : 2;
        /* exp(-e0 / RT) is taken out of the sum so that no term underflows */
        sum += weight * collision_cross_section(c, e) * (e / rt) * exp(-w);
    }
    double mean = sqrt(8 * BOLTZMANN * t / (PI * c->mu)) * sum * h / 3 * exp(-c->e0 / rt);
    return mean * AVOGADRO * 1000; /* m^3 per molecule to litres per mole */
}
