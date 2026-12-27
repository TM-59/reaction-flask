/* An integrator for stiff systems y' = f(y): the Rosenbrock method RODAS3 with step control. */
#ifndef STIFF_H
#define STIFF_H

#include "ode.h"

enum { STIFF_MAX = 3 };

/* The Jacobian df_i/dy_j in jac[i * n + j]. */
typedef void (*StiffJacobian)(const void *p, const double *y, double *jac);

typedef struct {
    OdeRhs f;
    StiffJacobian jacobian;
    const void *p;
    int n;       /* at most STIFF_MAX equations */
    double tol;  /* error allowed per step, relative to |y| + floor */
    double floor;
} StiffSystem;

/* One step of exactly dt from y to out. Returns the estimated error over the allowed one. */
double stiff_try(const StiffSystem *s, const double *y, double dt, double *out);

/* Advance y by one step as long as the tolerance allows, starting from the proposal *dt, which is
 * replaced by the proposal for the next step. Returns the length of the step taken. */
double stiff_step(const StiffSystem *s, double *y, double *dt);

#endif
