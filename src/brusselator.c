/* The Brusselator. Theory: docs/theory/05-brusselator.md. */
#include "brusselator.h"

void brusselator_derivative(const void *p, const double *y, double *dy)
{
    (void)p, (void)y;
    dy[0] = dy[1] = dy[2] = 0;
}

double brusselator_hopf(double a)
{
    (void)a;
    return 0;
}

BrusselatorGrowth brusselator_eigenvalue(const Brusselator *p)
{
    (void)p;
    return (BrusselatorGrowth){0, 0};
}

BrusselatorGrowth brusselator_measured_growth(const Brusselator *p)
{
    (void)p;
    return (BrusselatorGrowth){0, 0};
}

double brusselator_onset(double a)
{
    (void)a;
    return 0;
}

int brusselator_cycle(const Brusselator *p, BrusselatorCycle *out)
{
    (void)p;
    *out = (BrusselatorCycle){0, 0, 0};
    return -1;
}

double brusselator_onset_amplitude(const Brusselator *p)
{
    (void)p;
    return 0;
}
