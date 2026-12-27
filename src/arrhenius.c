/* The Arrhenius law. Theory: docs/theory/02-arrhenius.md. */
#include "arrhenius.h"

double arrhenius_rate(double a, double ea, double t)
{
    (void)a, (void)ea, (void)t;
    return 0;
}

double arrhenius_energy(double k1, double t1, double k2, double t2)
{
    (void)k1, (void)t1, (void)k2, (void)t2;
    return 0;
}

int arrhenius_fit(const double *t, const double *k, int n, double *a, double *ea)
{
    (void)t, (void)k, (void)n;
    *a = *ea = 0;
    return 0;
}

double arrhenius_measured_rate(double a, double ea, double t, int order, double a0)
{
    (void)a, (void)ea, (void)t, (void)order, (void)a0;
    return 0;
}

double collision_cross_section(const Collision *c, double e)
{
    (void)c, (void)e;
    return 0;
}

double collision_rate(const Collision *c, double t)
{
    (void)c, (void)t;
    return 0;
}
