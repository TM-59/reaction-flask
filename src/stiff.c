/* RODAS3. */
#include "stiff.h"

double stiff_try(const StiffSystem *s, const double *y, double dt, double *out)
{
    (void)s, (void)y, (void)dt, (void)out;
    return 0;
}

double stiff_step(const StiffSystem *s, double *y, double *dt)
{
    (void)s, (void)y;
    return *dt;
}
