/* Titration of an acid with a strong base. Theory: docs/theory/04-titration.md. */
#include "titration.h"

double titration_charge(const Titration *t, double vb, double h)
{
    (void)t, (void)vb, (void)h;
    return 0;
}

double titration_ph(const Titration *t, double vb)
{
    (void)t, (void)vb;
    return 0;
}

double titration_equivalence(const Titration *t)
{
    (void)t;
    return 0;
}

double titration_steepest(const Titration *t)
{
    (void)t;
    return 0;
}

double henderson_hasselbalch(double ka, double base, double acid)
{
    (void)ka, (void)base, (void)acid;
    return 0;
}

double buffer_capacity(double c, double ka, double ph)
{
    (void)c, (void)ka, (void)ph;
    return 0;
}
