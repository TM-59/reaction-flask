/* A reversible reaction. Theory: docs/theory/03-equilibrium.md. */
#include "equilibrium.h"

#include "arrhenius.h"

#include <math.h>

/* The product of c[i]^|nu[i]| over one side: sign -1 for the reactants, +1 for the products. */
static double side(const Reaction *r, const double *c, int sign)
{
    double p = 1;
    for (int i = 0; i < r->n; i++) {
        for (int k = 0; k < sign * r->nu[i]; k++) {
            p *= c[i];
        }
    }
    return p;
}

/* The derivative of side() along the extent of reaction. */
static double side_slope(const Reaction *r, const double *c, int sign)
{
    double sum = 0;
    for (int i = 0; i < r->n; i++) {
        int m = sign * r->nu[i];
        if (m <= 0) {
            continue;
        }
        double p = m;
        for (int k = 1; k < m; k++) {
            p *= c[i];
        }
        for (int j = 0; j < r->n; j++) {
            for (int k = 0; j != i && k < sign * r->nu[j]; k++) {
                p *= c[j];
            }
        }
        sum += p * r->nu[i];
    }
    return sum;
}

/* S07 */
double reaction_rate(const Reaction *r, const double *c)
{
    return r->kf * side(r, c, -1) - r->kr * side(r, c, 1);
}

double reaction_quotient(const Reaction *r, const double *c)
{
    return side(r, c, 1) / side(r, c, -1);
}

double reaction_relaxation(const Reaction *r, const double *c)
{
    return r->kr * side_slope(r, c, 1) - r->kf * side_slope(r, c, -1);
}

static double rate_at(const Reaction *r, const double *c, double extent)
{
    double w[SPECIES_MAX];
    for (int i = 0; i < r->n; i++) {
        w[i] = c[i] + r->nu[i] * extent;
    }
    return reaction_rate(r, w);
}

void reaction_step(const Reaction *r, double *c, double dt)
{
    double k1 = rate_at(r, c, 0), k2 = rate_at(r, c, 0.5 * dt * k1);
    double k3 = rate_at(r, c, 0.5 * dt * k2), k4 = rate_at(r, c, dt * k3);
    double extent = dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
    for (int i = 0; i < r->n; i++) {
        c[i] += r->nu[i] * extent;
    }
}

double reaction_run(const Reaction *r, double *c)
{
    double t = 0, last = INFINITY;
    for (int i = 0; i < 100000; i++) {
        double balance = r->kf * side(r, c, -1) + r->kr * side(r, c, 1);
        double net = fabs(reaction_rate(r, c)) / balance;
        /* the second case is rounding: the steps no longer bring the rates together */
        if (net <= 1e-14 || (net <= 1e-12 && net >= last)) {
            return t;
        }
        last = net;
        /* A tenth of the relaxation time, less where that time changes within the step, as it does
         * when a substance is missing at the start. */
        double w[SPECIES_MAX], now = reaction_relaxation(r, c), dt = 0.2 / now;
        int smooth;
        do {
            dt /= 2;
            for (int j = 0; j < r->n; j++) {
                w[j] = c[j];
            }
            reaction_step(r, w, dt);
            double then = reaction_relaxation(r, w);
            smooth = then < 2 * now && then > now / 2;
            for (int j = 0; j < r->n; j++) {
                smooth = smooth && w[j] >= 0;
            }
        } while (!smooth && dt > 0);
        for (int j = 0; j < r->n; j++) {
            c[j] = w[j];
        }
        t += dt;
    }
    return -1;
}

/* S08: products - k reactants rises with the extent, from the end without products to the end
 * without reactants. */
double equilibrium_shift(const Reaction *r, double k, double *c)
{
    double lo = -INFINITY, hi = INFINITY;
    for (int i = 0; i < r->n; i++) {
        if (r->nu[i] > 0) {
            lo = fmax(lo, -c[i] / r->nu[i]);
        } else if (r->nu[i] < 0) {
            hi = fmin(hi, -c[i] / r->nu[i]);
        }
    }
    if (!(lo < hi) || isinf(lo) || isinf(hi) || !(k > 0)) {
        return NAN;
    }
    for (int it = 0; it < 200; it++) {
        double mid = 0.5 * (lo + hi), w[SPECIES_MAX];
        for (int i = 0; i < r->n; i++) {
            w[i] = c[i] + r->nu[i] * mid;
        }
        if (side(r, w, 1) < k * side(r, w, -1)) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    double extent = 0.5 * (lo + hi);
    for (int i = 0; i < r->n; i++) {
        c[i] += r->nu[i] * extent;
    }
    return extent;
}

/* S09 */
double van_t_hoff(double k1, double t1, double dh, double t2)
{
    return k1 * exp(-dh / GAS_CONSTANT * (1 / t2 - 1 / t1));
}
