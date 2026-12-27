/* The Brusselator, a model of an oscillating reaction: x' = a + x^2 y - (b + 1) x and
 * y' = b x - x^2 y in dimensionless form. Theory: docs/theory/05-brusselator.md. */
#ifndef BRUSSELATOR_H
#define BRUSSELATOR_H

typedef struct {
    double a, b;
} Brusselator;

/* What is read off a run: the growth rate of the oscillation, its angular frequency, or the period,
 * half the peak-to-peak height and the mean of x on the limit cycle. */
typedef struct {
    double growth, omega;
} BrusselatorGrowth;

typedef struct {
    double period, amplitude, mean;
} BrusselatorCycle;

/* (x, y, integral of x) and its time derivative; p points to a Brusselator. */
void brusselator_derivative(const void *p, const double *y, double *dy);

/* The value of b at which the steady state (a, b/a) loses its stability. */
double brusselator_hopf(double a);

/* Linear theory of the steady state: the complex eigenvalue growth +- i omega; omega is 0 when both
 * eigenvalues are real, and growth is then the larger one. */
BrusselatorGrowth brusselator_eigenvalue(const Brusselator *p);

/* The same two numbers from a run that starts 1e-8 beside the steady state: the slope of the
 * logarithm of up to 12 successive maxima, as long as they lie between 1e-11 and 1e-4, and the
 * time between them. */
BrusselatorGrowth brusselator_measured_growth(const Brusselator *p);

/* The b at which the measured growth changes its sign, by bisection over the range
 * around it in which small deviations oscillate. */
double brusselator_onset(double a);

/* Run onto the limit cycle and measure it. Returns 0, or -1 when no cycle is reached. */
int brusselator_cycle(const Brusselator *p, BrusselatorCycle *out);

/* The amplitude just above the onset, 2 a sqrt((b - 1 - a^2) / (2 + a^2)). */
double brusselator_onset_amplitude(const Brusselator *p);

#endif
