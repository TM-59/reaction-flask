/* The Arrhenius law against theory: docs/theory/02-arrhenius.md (S05, S06). */
#include "../src/arrhenius.h"
#include "../src/kinetics.h"
#include "check.h"

#include <math.h>

/* 2 HI -> H2 + I2, L/(mol s): OpenStax Chemistry 2e, section 12.5 */
enum { ROWS = 5 };
static const double T_HI[ROWS] = {555, 575, 645, 700, 781};
static const double K_HI[ROWS] = {3.52e-7, 1.22e-6, 8.59e-5, 1.16e-3, 3.95e-2};

static const double EA = 180e3, A = 4e10;

/* S05: rate constants read off simulated decays lie on a line of slope -Ea/R. */
static void test_arrhenius_plot_is_a_line_of_slope_minus_ea_over_r(void)
{
    for (int order = 1; order <= 2; order++) {
        double x[ROWS], y[ROWS], worst = 0;
        for (int i = 0; i < ROWS; i++) {
            x[i] = 1 / T_HI[i];
            y[i] = log(arrhenius_measured_rate(A, EA, T_HI[i], order, 0.5));
        }
        double slope = kinetics_slope(x, y, ROWS);
        CHECK_REL(slope, -EA / 8.31446261815324, 1e-8);
        for (int i = 0; i < ROWS; i++) {
            worst = fmax(worst, fabs(y[i] - (log(A) - EA / 8.31446261815324 * x[i])));
        }
        CHECK_LE(worst, 1e-8);
    }
}

/* S05: the fit and the two-point formula return what the rate constants were made from. */
static void test_arrhenius_parameters_are_recovered(void)
{
    double k[ROWS], a, ea;
    for (int i = 0; i < ROWS; i++) {
        k[i] = A * exp(-EA / (8.31446261815324 * T_HI[i]));
        CHECK_REL(arrhenius_rate(A, EA, T_HI[i]), k[i], 1e-12);
    }
    CHECK(arrhenius_fit(T_HI, k, ROWS, &a, &ea) == 0);
    CHECK_REL(ea, EA, 1e-10);
    CHECK_REL(a, A, 1e-9);
    CHECK_REL(arrhenius_energy(k[0], T_HI[0], k[4], T_HI[4]), EA, 1e-10);
    CHECK(arrhenius_fit(T_HI, k, 1, &a, &ea) == -1);
}

/* S05: the measured decomposition of hydrogen iodide. The source takes the slope through its first
 * and last rows; it prints 180 kJ/mol because it rounds 1/T, the slope and the energy to two or
 * three digits on the way. Its calculation without the rounding is written out here. */
static void test_arrhenius_hydrogen_iodide(void)
{
    double a, ea;
    CHECK(arrhenius_fit(T_HI, K_HI, ROWS, &a, &ea) == 0);
    double source = 8.314 * log(3.95e-2 / 3.52e-7) / (1 / 555.0 - 1 / 781.0); /* 185.4 kJ/mol */
    CHECK_REL(ea, source, 0.028);
}

/* S06: the integral over the collision energies against its closed form. */
static void test_collision_rate_is_an_exponential(void)
{
    /* two molecules of HI: M = 0.12791 kg/mol each, d = 3.5 Angstrom */
    Collision c = {3.5e-10, 0.12791 / 2 / 6.02214076e23, 180e3};
    for (double t = 300; t < 901; t += 150) {
        double z = 3.14159265358979324 * c.d * c.d *
                   sqrt(8 * 1.380649e-23 * t / (3.14159265358979324 * c.mu)) * 6.02214076e26;
        CHECK_REL(collision_rate(&c, t), z * exp(-c.e0 / (8.31446261815324 * t)), 1e-8);
    }
    CHECK(collision_cross_section(&c, 179e3) == 0);
    CHECK_REL(collision_cross_section(&c, 360e3), 3.14159265358979324 * c.d * c.d / 2, 1e-12);
}

/* S06: the measured activation energy is the threshold plus RT/2. */
static void test_collision_activation_energy(void)
{
    Collision c = {3.5e-10, 0.12791 / 2 / 6.02214076e23, 20e3};
    for (double t = 300; t < 901; t += 300) {
        double ea = arrhenius_energy(collision_rate(&c, t - 1), t - 1, collision_rate(&c, t + 1), t + 1);
        CHECK_REL(ea, c.e0 + 8.31446261815324 * t / 2, 1e-5);
    }
}

int main(void)
{
    RUN(test_arrhenius_plot_is_a_line_of_slope_minus_ea_over_r);
    RUN(test_arrhenius_parameters_are_recovered);
    RUN(test_arrhenius_hydrogen_iodide);
    RUN(test_collision_rate_is_an_exponential);
    RUN(test_collision_activation_energy);
    CHECK_DONE();
}
