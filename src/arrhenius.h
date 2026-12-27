/* The temperature dependence of a rate constant: the Arrhenius law, the way it is measured, and
 * its origin in the energies of colliding molecules. Energies in J/mol, temperatures in K.
 * Theory: docs/theory/02-arrhenius.md. */
#ifndef ARRHENIUS_H
#define ARRHENIUS_H

/* Exact in the SI of 2019: J/(mol K), J/K and 1/mol. */
#define GAS_CONSTANT 8.31446261815324
#define BOLTZMANN 1.380649e-23
#define AVOGADRO 6.02214076e23

/* The Arrhenius law A exp(-ea / RT), in the unit of the frequency factor a. */
double arrhenius_rate(double a, double ea, double t);

/* The activation energy from the rate constants k1 at t1 and k2 at t2. */
double arrhenius_energy(double k1, double t1, double k2, double t2);

/* The least-squares line through ln k against 1/T for n >= 2 pairs; a and ea receive the frequency
 * factor and the activation energy. Returns 0, or -1 when an argument is out of range. */
int arrhenius_fit(const double *t, const double *k, int n, double *a, double *ea);

/* A rate constant as an experiment finds it: let one reactant of the given order (1 or 2) react
 * from a0 at temperature t for three half-lives, then return the slope of ln a or 1/a against
 * time. -1 when an argument is out of range. */
double arrhenius_measured_rate(double a, double ea, double t, int order, double a0);

/* Hard spheres of reduced mass mu (kg) that react when they touch at the distance d (m) with at
 * least the energy e0 (J/mol) along the line of centres. */
typedef struct {
    double d, mu, e0;
} Collision;

/* The reactive cross-section (m^2) at the relative kinetic energy e (J/mol). */
double collision_cross_section(const Collision *c, double e);

/* The rate constant (L/(mol s)) at temperature t: the cross-section times the relative speed,
 * averaged over the Maxwell-Boltzmann energies by numerical integration. */
double collision_rate(const Collision *c, double t);

#endif
