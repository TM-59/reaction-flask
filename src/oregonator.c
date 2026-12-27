/* The Oregonator. Theory: docs/theory/06-oregonator.md. */
#include "oregonator.h"

void oregonator_full(const void *p, const double *y, double *dy)
{
    (void)p, (void)y;
    dy[0] = dy[1] = dy[2] = 1;
}

void oregonator_reduced(const void *p, const double *y, double *dy)
{
    (void)p, (void)y;
    dy[0] = dy[1] = 1;
}

double oregonator_steady(const Oregonator *p)
{
    (void)p;
    return 0;
}

OregonatorGrowth oregonator_eigenvalue(const Oregonator *p)
{
    (void)p;
    return (OregonatorGrowth){0, 0};
}

double oregonator_measured_growth(const Oregonator *p)
{
    (void)p;
    return 0;
}

int oregonator_cycle(const Oregonator *p, int variables, double tol, OregonatorCycle *out)
{
    (void)p, (void)variables, (void)tol;
    *out = (OregonatorCycle){0, 0, 0, 0};
    return -1;
}

double oregonator_relaxation_period(double q, double f)
{
    (void)q, (void)f;
    return 0;
}

double oregonator_fold_coefficient(double q, double f)
{
    (void)q, (void)f;
    return 0;
}

double oregonator_front_speed(double q, double f, double z)
{
    (void)q, (void)f, (void)z;
    return 0;
}

void oregonator_medium_step(const Oregonator *p, double *x, double *z, int n, double dx, double dt,
                            int recover)
{
    (void)p, (void)x, (void)z, (void)n, (void)dx, (void)dt, (void)recover;
}

double oregonator_wave_speed(const Oregonator *p, double z0, int recover)
{
    (void)p, (void)z0, (void)recover;
    return 0;
}
