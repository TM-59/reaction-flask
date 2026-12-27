/* Titration of an acid with a strong base at 25 C: the pH of the mixture from the balance of the
 * charges. Concentrations in mol/L, volumes in any one unit. Theory: docs/theory/04-titration.md. */
#ifndef TITRATION_H
#define TITRATION_H

/* The ion product of water at 25 C (mol^2/L^2). */
#define WATER_ION_PRODUCT 1.0e-14

typedef struct {
    double ca;   /* concentration of the acid before the titration */
    double va;   /* its volume */
    double ka;   /* acid dissociation constant; INFINITY for a strong acid */
    double cb;   /* concentration of the strong base added */
} Titration;

/* Positive minus negative charge per litre at the hydrogen ion concentration h after the volume vb
 * of base; it rises with h and is zero in the real solution. */
double titration_charge(const Titration *t, double vb, double h);

/* The pH after the volume vb of base. */
double titration_ph(const Titration *t, double vb);

/* The volume of base that contains as much base as there was acid. */
double titration_equivalence(const Titration *t);

/* The volume of base at which the pH rises fastest, searched on the curve. */
double titration_steepest(const Titration *t);

/* Henderson-Hasselbalch: pKa + log10(base / acid). */
double henderson_hasselbalch(double ka, double base, double acid);

/* Base needed per litre and unit of pH, d(cb)/d(pH), for a weak acid of total concentration c. */
double buffer_capacity(double c, double ka, double ph);

#endif
