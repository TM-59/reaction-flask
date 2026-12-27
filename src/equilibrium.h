/* A reversible reaction with mass-action rates in a closed vessel, its equilibrium and the shifts
 * after a disturbance. Concentrations in mol/L, time in s. Theory: docs/theory/03-equilibrium.md. */
#ifndef EQUILIBRIUM_H
#define EQUILIBRIUM_H

enum { SPECIES_MAX = 4 };

/* nu[i] is the stoichiometric number of species i: negative for a reactant, positive for a
 * product. kf and kr are the rate constants of the forward and the reverse reaction. */
typedef struct {
    int n;
    int nu[SPECIES_MAX];
    double kf, kr;
} Reaction;

/* Net rate kf prod(reactants) - kr prod(products), each to the power of its coefficient. */
double reaction_rate(const Reaction *r, const double *c);

/* The reaction quotient Q: the product of c[i]^nu[i]. */
double reaction_quotient(const Reaction *r, const double *c);

/* The rate at which a small deviation from the equilibrium c dies out (1/s). */
double reaction_relaxation(const Reaction *r, const double *c);

/* Advance c by dt with one Runge-Kutta step along the extent of reaction. */
void reaction_step(const Reaction *r, double *c, double dt);

/* Let c react until forward and reverse rates agree within a relative 1e-14, or within 1e-12 and no
 * longer approach each other.
 * Returns the time taken, or -1 when that does not happen. */
double reaction_run(const Reaction *r, double *c);

/* Move c along the reaction to the composition with Q = k, by bisection, without any kinetics.
 * Returns the extent (mol/L, positive towards the products), or NaN when there is none. */
double equilibrium_shift(const Reaction *r, double k, double *c);

/* The equilibrium constant at t2 from k1 at t1 for a reaction enthalpy dh (J/mol) that does not
 * depend on temperature. */
double van_t_hoff(double k1, double t1, double dh, double t2);

#endif
