/* Rate laws of one reactant A: -da/dt = k a^n for the orders n = 1 and n = 2.
 * Concentrations in mol/L, time in s. Theory: docs/theory/01-rate-laws.md. */
#ifndef KINETICS_H
#define KINETICS_H

/* The rate k a^order (mol/(L s)); order is 1 or 2. */
double kinetics_rate(double k, int order, double a);

/* One classical Runge-Kutta step of length dt from concentration a; returns the new concentration. */
double kinetics_step(double k, int order, double a, double dt);

/* Fill a[0..steps] with the concentration at t = i dt, starting from a[0] = a0.
 * Returns 0, or -1 when an argument is out of range. */
int kinetics_integrate(double k, int order, double a0, double dt, int steps, double *a);

/* Integrated first-order law a0 exp(-k t). */
double kinetics_first_order(double k, double a0, double t);

/* Integrated second-order law a0 / (1 + k a0 t). */
double kinetics_second_order(double k, double a0, double t);

/* Half-life from a0: ln 2 / k for order 1, 1 / (k a0) for order 2; -1 for another order. */
double kinetics_half_life(double k, int order, double a0);

/* Integrate from a0 with step dt until the concentration falls to level (0 < level < a0) and return
 * that time, placed inside the last step by cubic Hermite interpolation; -1 if not reached by tmax. */
double kinetics_time_to_reach(double k, int order, double a0, double dt, double level, double tmax);

/* Least-squares slope of y against x over n >= 2 points. */
double kinetics_slope(const double *x, const double *y, int n);

#endif
