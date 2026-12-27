/* Shared by the figure generators (tests/theory_figs.c and tests/figs_*.c). */
#ifndef FIGS_H
#define FIGS_H

#include <stdio.h>

/* docs/theory/figures/values.md, open while the figures are written. */
extern FILE *values;

/* The path of a file in the figure directory; valid until the next call. */
const char *fig_path(const char *name);

/* One generator per model; each returns 0 on success. */
int figs_arrhenius(void);
int figs_equilibrium(void);
int figs_titration(void);
int figs_brusselator(void);
int figs_oregonator(void);

#endif
