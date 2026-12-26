/* Rate laws of one reactant. Theory: docs/theory/01-rate-laws.md. */
#include "kinetics.h"

double kinetics_rate(double k, int order, double a)
{
    (void)k;
    (void)order;
    (void)a;
    return 0;
}

double kinetics_step(double k, int order, double a, double dt)
{
    (void)k;
    (void)order;
    (void)dt;
    return a;
}

int kinetics_integrate(double k, int order, double a0, double dt, int steps, double *a)
{
    (void)k;
    (void)order;
    (void)a0;
    (void)dt;
    (void)steps;
    (void)a;
    return -1;
}

double kinetics_first_order(double k, double a0, double t)
{
    (void)k;
    (void)t;
    return a0;
}

double kinetics_second_order(double k, double a0, double t)
{
    (void)k;
    (void)t;
    return a0;
}

double kinetics_half_life(double k, int order, double a0)
{
    (void)k;
    (void)order;
    (void)a0;
    return -1;
}

double kinetics_time_to_reach(double k, int order, double a0, double dt, double level, double tmax)
{
    (void)k;
    (void)order;
    (void)a0;
    (void)dt;
    (void)level;
    (void)tmax;
    return -1;
}

double kinetics_slope(const double *x, const double *y, int n)
{
    (void)x;
    (void)y;
    (void)n;
    return 0;
}
