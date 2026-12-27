/* Titration curves against theory: docs/theory/04-titration.md (S10-S12). */
#include "../src/titration.h"
#include "check.h"

#include <math.h>

/* 25.00 mL of 0.100 M acid with 0.100 M NaOH: OpenStax Chemistry 2e, table 14.2 */
static const Titration ACETIC = {0.100, 25, 1.8e-5, 0.100};
static const Titration STRONG = {0.100, 25, INFINITY, 0.100};

/* S10: every row of the published table. */
static void test_titration_matches_the_published_table(void)
{
    enum { ROWS = 19 };
    const double table[ROWS][3] = {
        {0.0, 1.00, 2.87},    {5.0, 1.18, 4.14},    {10.0, 1.37, 4.57},   {15.0, 1.60, 4.92},
        {20.0, 1.95, 5.35},   {22.0, 2.20, 5.61},   {24.0, 2.69, 6.13},   {24.5, 3.00, 6.44},
        {24.9, 3.70, 7.14},   {25.0, 7.00, 8.72},   {25.1, 10.30, 10.30}, {25.5, 11.00, 11.00},
        {26.0, 11.29, 11.29}, {28.0, 11.75, 11.75}, {30.0, 11.96, 11.96}, {35.0, 12.22, 12.22},
        {40.0, 12.36, 12.36}, {45.0, 12.46, 12.46}, {50.0, 12.52, 12.52}};
    double strong = 0, weak = 0;
    for (int i = 0; i < ROWS; i++) {
        strong = fmax(strong, fabs(titration_ph(&STRONG, table[i][0]) - table[i][1]));
        weak = fmax(weak, fabs(titration_ph(&ACETIC, table[i][0]) - table[i][2]));
    }
    CHECK_LE(strong, 0.01);
    CHECK_LE(weak, 0.01);
}

/* S10: the charges cancel, and h solves the cubic obtained by clearing the denominators. */
static void test_titration_balances_the_charges(void)
{
    double worst = 0;
    for (double vb = 0; vb <= 50; vb += 0.5) {
        double h = pow(10, -titration_ph(&ACETIC, vb)), v = 25 + vb;
        double a = 0.1 * 25 / v, na = 0.1 * vb / v, ka = 1.8e-5, kw = 1e-14;
        /* h^3 + (ka + na) h^2 + (ka na - ka a - kw) h - ka kw = 0 */
        double terms = h * h * h + (ka + na) * h * h + ka * na * h + ka * a * h + kw * h + ka * kw;
        double sum = ((h + ka + na) * h + ka * na - ka * a - kw) * h - ka * kw;
        worst = fmax(worst, fabs(sum) / terms);
    }
    CHECK_LE(worst, 1e-12);
    CHECK(titration_charge(&ACETIC, 10, 1e-3) > 0 && titration_charge(&ACETIC, 10, 1e-9) < 0);
}

/* S11: half-way to equivalence pH = pKa, for acids of different strength. */
static void test_titration_half_equivalence_is_pka(void)
{
    const double ka[4] = {1e-4, 1.8e-5, 1e-6, 1e-8};
    for (int i = 0; i < 4; i++) {
        Titration t = {0.100, 25, ka[i], 0.100};
        double ph = titration_ph(&t, titration_equivalence(&t) / 2);
        double h = pow(10, -ph), half = 0.1 * 12.5 / 37.5, extra = h - 1e-14 / h;
        CHECK_LE(fabs(ph + log10(ka[i])), 0.01);
        /* the exact shift, from the ions that the water and the acid add */
        CHECK_LE(fabs(ph + log10(ka[i]) - log10((half + extra) / (half - extra))), 1e-10);
        CHECK_REL(henderson_hasselbalch(ka[i], half + extra, half - extra), ph, 1e-10);
    }
}

/* S11: the rule fails when the acid is too dilute for its strength. */
static void test_titration_half_equivalence_fails_when_dilute(void)
{
    Titration t = {1e-3, 25, 1.8e-5, 1e-3};
    double shift = titration_ph(&t, titration_equivalence(&t) / 2) + log10(1.8e-5);
    CHECK(shift > 0.01);
}

/* S12: the steepest point is the equivalence point; the plateau is the largest buffer capacity. */
static void test_titration_is_steepest_at_equivalence(void)
{
    CHECK_REL(titration_equivalence(&ACETIC), 25, 1e-14);
    CHECK_REL(titration_steepest(&STRONG), 25, 1e-3);
    CHECK_REL(titration_steepest(&ACETIC), 25, 1e-3);
    /* the capacity against the slope of the curve at constant volume, a very strong base */
    Titration t = {0.1, 25, 1.8e-5, 1e6};
    double dv = 25 * 1e-4 / 1e6;
    for (int i = 1; i < 10; i += 2) {
        double vb = titration_equivalence(&t) * i / 10, ph = titration_ph(&t, vb);
        double slope = 2 * 1e-4 / (titration_ph(&t, vb + dv) - titration_ph(&t, vb - dv));
        CHECK_REL(buffer_capacity(0.1, 1.8e-5, ph), slope, 1e-4);
    }
    double top = 0, at = 0;
    for (double ph = 3.5; ph < 6; ph += 0.001) {
        if (buffer_capacity(0.1, 1.8e-5, ph) > top) {
            top = buffer_capacity(0.1, 1.8e-5, ph);
            at = ph;
        }
    }
    CHECK_LE(fabs(at + log10(1.8e-5)), 0.01);
    CHECK_REL(top, log(10) * 0.1 / 4, 0.002);
}

int main(void)
{
    RUN(test_titration_matches_the_published_table);
    RUN(test_titration_balances_the_charges);
    RUN(test_titration_half_equivalence_is_pka);
    RUN(test_titration_half_equivalence_fails_when_dilute);
    RUN(test_titration_is_steepest_at_equivalence);
    CHECK_DONE();
}
