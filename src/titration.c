/* Titration of an acid with a strong base. Theory: docs/theory/04-titration.md. */
#include "titration.h"

#include <math.h>

static const double LN10 = 2.30258509299404568;

/* The fraction of the acid that has given off its proton. */
static double ionised(double ka, double h)
{
    return isinf(ka) ? 1 : ka / (ka + h);
}

/* S10 */
double titration_charge(const Titration *t, double vb, double h)
{
    double v = t->va + vb;
    return t->cb * vb / v + h - WATER_ION_PRODUCT / h - ionised(t->ka, h) * t->ca * t->va / v;
}

double titration_ph(const Titration *t, double vb)
{
    double lo = -3, hi = 17;
    for (int i = 0; i < 100; i++) {
        double mid = 0.5 * (lo + hi);
        if (titration_charge(t, vb, pow(10, -mid)) > 0) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}

/* S11 */
double titration_equivalence(const Titration *t)
{
    return t->ca * t->va / t->cb;
}

double henderson_hasselbalch(double ka, double base, double acid)
{
    return -log10(ka) + log10(base / acid);
}

/* S12 */
double buffer_capacity(double c, double ka, double ph)
{
    double h = pow(10, -ph), a = ionised(ka, h);
    return LN10 * (c * a * (1 - a) + h + WATER_ION_PRODUCT / h);
}

/* The volume of base that brings the mixture to this pH: the charge balance is linear in it. */
static double volume_at(const Titration *t, double ph)
{
    double h = pow(10, -ph), extra = h - WATER_ION_PRODUCT / h;
    return t->va * (ionised(t->ka, h) * t->ca - extra) / (t->cb + extra);
}

/* d(pH)/d(vb) from the derivatives of the charge balance; 0 outside the titration. */
static double slope_at(const Titration *t, double ph)
{
    double h = pow(10, -ph), vb = volume_at(t, ph), v = t->va + vb;
    if (!(vb > 0) || t->cb + h - WATER_ION_PRODUCT / h <= 0) {
        return 0;
    }
    double by_volume = (t->cb + ionised(t->ka, h) * t->ca) * t->va / (v * v);
    return by_volume / buffer_capacity(t->ca * t->va / v, t->ka, ph);
}

/* The jump of a strong acid is only about 1e-6 of the volume wide, so the search runs over the pH:
 * a scan, then golden sections around the best point. */
double titration_steepest(const Titration *t)
{
    const double g = 0.61803398874989485, step = 0.05;
    double best = 0;
    for (double ph = 0; ph <= 14; ph += step) {
        if (slope_at(t, ph) > slope_at(t, best)) {
            best = ph;
        }
    }
    double lo = best - step, hi = best + step;
    for (int i = 0; i < 60; i++) {
        double a = hi - g * (hi - lo), b = lo + g * (hi - lo);
        if (slope_at(t, a) > slope_at(t, b)) {
            hi = b;
        } else {
            lo = a;
        }
    }
    return volume_at(t, 0.5 * (lo + hi));
}
