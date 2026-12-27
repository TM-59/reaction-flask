/* A reversible reaction. Theory: docs/theory/03-equilibrium.md. */
#include "equilibrium.h"

double reaction_rate(const Reaction *r, const double *c)
{
    (void)r, (void)c;
    return 0;
}

double reaction_quotient(const Reaction *r, const double *c)
{
    (void)r, (void)c;
    return 0;
}

double reaction_relaxation(const Reaction *r, const double *c)
{
    (void)r, (void)c;
    return 0;
}

void reaction_step(const Reaction *r, double *c, double dt)
{
    (void)r, (void)c, (void)dt;
}

double reaction_run(const Reaction *r, double *c)
{
    (void)r, (void)c;
    return -1;
}

double equilibrium_shift(const Reaction *r, double k, double *c)
{
    (void)r, (void)k, (void)c;
    return 0;
}

double van_t_hoff(double k1, double t1, double dh, double t2)
{
    (void)k1, (void)t1, (void)dh, (void)t2;
    return 0;
}
