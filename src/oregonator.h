/* The Oregonator, a model of the Belousov-Zhabotinsky reaction, in Tyson's dimensionless form:
 *   eps x' = q y - x y + x (1 - x),  eps2 y' = -q y - x y + f z,  z' = x - z.
 * x is HBrO2, y bromide, z the oxidised catalyst. For eps2 -> 0 bromide follows at once,
 * y = f z / (q + x), which leaves two equations. Theory: docs/theory/06-oregonator.md. */
#ifndef OREGONATOR_H
#define OREGONATOR_H

typedef struct {
    double eps, eps2, q, f;
} Oregonator;

typedef struct {
    double period, xmax, zmin, zmax;
} OregonatorCycle;

typedef struct {
    double growth, omega;
} OregonatorGrowth;

/* The right-hand sides: (x, y, z) of the full model and (x, z) of the reduced one. */
void oregonator_full(const void *p, const double *y, double *dy);
void oregonator_reduced(const void *p, const double *y, double *dy);

/* The steady state x = z of both forms. */
double oregonator_steady(const Oregonator *p);

/* Real part and imaginary part of the eigenvalues of the reduced model at the steady state. */
OregonatorGrowth oregonator_eigenvalue(const Oregonator *p);

/* The growth rate of a small deviation, read off successive maxima of x in a run of the reduced
 * model. NaN when the deviation does not oscillate. */
double oregonator_measured_growth(const Oregonator *p);

/* Run the full (variables = 3) or the reduced model (variables = 2) onto its limit cycle and
 * measure it with the error tol per step. Returns 0, or -1 when there is no cycle. */
int oregonator_cycle(const Oregonator *p, int variables, double tol, OregonatorCycle *out);

/* The limit eps -> 0 of the reduced model's period: the time spent on the two slow branches. */
double oregonator_relaxation_period(double q, double f);

/* The coefficient c in period = relaxation period + c eps^(2/3), from the delay at both folds. */
double oregonator_fold_coefficient(double q, double f);

/* The speed, in units of sqrt(D / eps), of a front that turns a medium with the catalyst z from its
 * reduced to its oxidised state: the travelling-wave equation solved by shooting. NaN when no
 * such front moves forward. */
double oregonator_front_speed(double q, double f, double z);

/* One explicit step of the reduced model with diffusion of x along n points, in units where
 * D = 1 and time is divided by eps; z changes only when recover is not 0. No flux at the ends. */
void oregonator_medium_step(const Oregonator *p, double *x, double *z, int n, double dx, double dt,
                            int recover);

/* The speed of a wave started at the left end of a resting medium with the catalyst z0, in the unit
 * of oregonator_front_speed, timed between two marks. */
double oregonator_wave_speed(const Oregonator *p, double z0, int recover);

#endif
