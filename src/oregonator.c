/* The Oregonator. Theory: docs/theory/06-oregonator.md. */
#include "oregonator.h"

#include "kinetics.h"
#include "stiff.h"

#include <math.h>

static const double PI = 3.14159265358979324;

/* eps x' of the reduced model, and its derivative with respect to x. */
static double fast(double q, double f, double x, double z)
{
    return x * (1 - x) - f * z * (x - q) / (x + q);
}

static double fast_slope(double q, double f, double x, double z)
{
    return 1 - 2 * x - 2 * q * f * z / ((x + q) * (x + q));
}

/* S16 */
void oregonator_full(const void *p, const double *y, double *dy)
{
    const Oregonator *m = p;
    dy[0] = (m->q * y[1] - y[0] * y[1] + y[0] * (1 - y[0])) / m->eps;
    dy[1] = (-m->q * y[1] - y[0] * y[1] + m->f * y[2]) / m->eps2;
    dy[2] = y[0] - y[2];
}

static void full_jacobian(const void *p, const double *y, double *jac)
{
    const Oregonator *m = p;
    jac[0] = (1 - 2 * y[0] - y[1]) / m->eps;
    jac[1] = (m->q - y[0]) / m->eps;
    jac[2] = 0;
    jac[3] = -y[1] / m->eps2;
    jac[4] = -(m->q + y[0]) / m->eps2;
    jac[5] = m->f / m->eps2;
    jac[6] = 1;
    jac[7] = 0;
    jac[8] = -1;
}

void oregonator_reduced(const void *p, const double *y, double *dy)
{
    const Oregonator *m = p;
    dy[0] = fast(m->q, m->f, y[0], y[1]) / m->eps;
    dy[1] = y[0] - y[1];
}

static void reduced_jacobian(const void *p, const double *y, double *jac)
{
    const Oregonator *m = p;
    jac[0] = fast_slope(m->q, m->f, y[0], y[1]) / m->eps;
    jac[1] = -m->f * (y[0] - m->q) / (y[0] + m->q) / m->eps;
    jac[2] = 1;
    jac[3] = -1;
}

double oregonator_steady(const Oregonator *p)
{
    double b = 1 - p->f - p->q, root = sqrt(b * b + 4 * p->q * (1 + p->f));
    /* the second form avoids the cancellation when b < 0 */
    return b > 0 ? 0.5 * (b + root) : 2 * p->q * (1 + p->f) / (root - b);
}

OregonatorGrowth oregonator_eigenvalue(const Oregonator *p)
{
    double x = oregonator_steady(p), w[2] = {x, x}, j[4];
    reduced_jacobian(p, w, j);
    double half = 0.5 * (j[0] + j[3]), d = j[0] * j[3] - j[1] * j[2] - half * half;
    return d < 0 ? (OregonatorGrowth){half + sqrt(-d), 0} : (OregonatorGrowth){half, sqrt(d)};
}

double oregonator_measured_growth(const Oregonator *p)
{
    enum { PEAKS = 12 };
    StiffSystem s = {oregonator_reduced, reduced_jacobian, p, 2, 1e-11, 0};
    double x0 = oregonator_steady(p), y[2] = {x0 * (1 + 1e-5), x0}, d[2], t[PEAKS], h[PEAKS];
    double now = 0, omega = oregonator_eigenvalue(p).omega;
    if (!(omega > 0)) {
        return NAN;
    }
    int n = 0, rising = 0;
    double limit = 4 * PI * PEAKS / omega, dt = 0.001 / omega;
    while (n < PEAKS && now < limit) {
        double from[2] = {y[0], y[1]}, taken = stiff_step(&s, y, &dt);
        dt = fmin(dt, 0.05 / omega);
        oregonator_reduced(p, y, d);
        if (rising && d[0] <= 0) {
            double lo = 0, hi = taken, w[2];
            for (int it = 0; it < 50; it++) {
                double mid = 0.5 * (lo + hi);
                stiff_try(&s, from, mid, w);
                oregonator_reduced(p, w, d);
                if (d[0] > 0) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            double height = w[0] / x0 - 1;
            if (n >= 3 && !(height > 1e-8 && height < 1e-3)) {
                break;
            }
            t[n] = now + 0.5 * (lo + hi);
            h[n++] = log(height);
            d[0] = -1;
        }
        rising = d[0] > 0;
        now += taken;
    }
    return kinetics_slope(t, h, n);
}

/* S17 */
int oregonator_cycle(const Oregonator *p, int variables, double tol, OregonatorCycle *out)
{
    enum { MARKS = 6, STEPS = 20000000 };
    const double level = 0.3; /* x passes it upwards once per cycle, in the fast oxidation */
    StiffSystem s = {variables == 3 ? oregonator_full : oregonator_reduced,
                     variables == 3 ? full_jacobian : reduced_jacobian, p, variables, tol, 1e-12};
    double y[3] = {0.9, 0.01, 0}, dt = 1e-3 * p->eps, now = 0, mark = 0, last = 0;
    int z = variables - 1, marks = 0;
    if (variables == 3) {
        y[1] = p->f * 0.01 / (p->q + 0.9);
        y[2] = 0.01;
    }
    for (long i = 0; i < STEPS && now < 1000; i++) {
        double from[3] = {y[0], y[1], y[2]}, taken = stiff_step(&s, y, &dt);
        if (from[0] < level && y[0] >= level) {
            double lo = 0, hi = taken, w[3];
            for (int it = 0; it < 50; it++) {
                double mid = 0.5 * (lo + hi);
                stiff_try(&s, from, mid, w);
                if (w[0] < level) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            double period = now + 0.5 * (lo + hi) - mark;
            if (++marks >= 3 && fabs(period - last) < 1e-6 * period) {
                out->period = period;
                return 0;
            }
            if (marks >= MARKS) {
                return -1;
            }
            mark += period;
            last = period;
            *out = (OregonatorCycle){0, y[0], y[z], y[z]};
        }
        out->xmax = fmax(out->xmax, y[0]);
        out->zmin = fmin(out->zmin, y[z]);
        out->zmax = fmax(out->zmax, y[z]);
        now += taken;
    }
    return -1;
}

/* The slow curve F(x, z) = 0 solved for z, and its slope. */
static double curve(double q, double f, double x)
{
    return x * (1 - x) * (x + q) / (f * (x - q));
}

static double curve_slope(double q, double f, double x)
{
    return curve(q, f, x) * (1 / x - 1 / (1 - x) + 1 / (x + q) - 1 / (x - q));
}

typedef struct {
    double low, high;           /* x at the folds: z smallest and z largest */
    double landing, landing_up; /* x on the other branch at the z of high and of low */
} Folds;

/* The x between a and b at which g(x) = level; sign is that of the slope of g there. */
static double root(double (*g)(double, double, double), double q, double f, double a, double b,
                   double level, int sign)
{
    for (int i = 0; i < 200; i++) {
        double mid = 0.5 * (a + b);
        if (sign * (g(q, f, mid) - level) < 0) {
            a = mid;
        } else {
            b = mid;
        }
    }
    return 0.5 * (a + b);
}

static Folds folds(double q, double f)
{
    Folds r;
    double middle = sqrt(q), start = q * (1 + 1e-12);
    r.low = root(curve_slope, q, f, start, middle, 0, 1);
    r.high = root(curve_slope, q, f, middle, 1 - 1e-12, 0, -1);
    r.landing = root(curve, q, f, start, r.low, curve(q, f, r.high), -1);
    r.landing_up = root(curve, q, f, r.high, 1, curve(q, f, r.low), -1);
    return r;
}

/* The time to creep along the slow curve from x = a to b. The substitution s = ln(x - q) spreads
 * the part of the reduced branch next to q. */
static double creep(double q, double f, double a, double b)
{
    enum { N = 40000 };
    double sa = log(a - q), h = (log(b - q) - sa) / N, sum = 0;
    for (int i = 0; i <= N; i++) {
        double x = q + exp(sa + i * h);
        double g = curve_slope(q, f, x) / (x - curve(q, f, x)) * (x - q);
        sum += (i == 0 || i == N ? 1 : i % 2 ? 4 : 2) * g;
    }
    return sum * h / 3;
}

double oregonator_relaxation_period(double q, double f)
{
    Folds r = folds(q, f);
    return creep(q, f, r.landing, r.low) + creep(q, f, r.landing_up, r.high);
}

/* The delay at the fold x over eps^(2/3), with the way back on the branch reached at land. */
static double fold_delay(double q, double f, double x, double land)
{
    const double airy = 2.33810741045976704; /* first zero of Ai(-s) */
    double z = curve(q, f, x), g = x - z;
    double by_z = -f * (x - q) / (x + q);
    double bend = -2 + 4 * q * f * z / ((x + q) * (x + q) * (x + q));
    return airy / cbrt(0.5 * by_z * g * bend) * (1 + fabs(g / (land - z)));
}

double oregonator_fold_coefficient(double q, double f)
{
    Folds r = folds(q, f);
    return fold_delay(q, f, r.low, r.landing_up) + fold_delay(q, f, r.high, r.landing);
}

/* S18: follow w = -dX/dxi as a function of X from the state ahead of the front. Returns 1 when it
 * is still positive at the state behind (c too large) and 0 when it reaches zero before. */
static int overshoots(double q, double f, double z, double ahead, double behind, double c)
{
    double s = fast_slope(q, f, ahead, z), d = 1e-6 * ahead;
    double w = 0.5 * (c + sqrt(c * c - 4 * s)) * d;
    /* w vanishes linearly at both ends, so the steps shrink with the distance to either of them */
    while (behind - ahead - d > 1e-9) {
        double x = ahead + d, h = 0.002 * fmin(d, behind - x);
        const double at[4] = {0, 0.5, 0.5, 1}, weight[4] = {1, 2, 2, 1};
        double k = 0, sum = 0;
        for (int i = 0; i < 4; i++) {
            double stage = w + at[i] * h * k;
            if (!(stage > 0)) {
                return 0; /* past zero F / w changes sign and would throw w back up */
            }
            k = c - fast(q, f, x + at[i] * h, z) / stage;
            sum += weight[i] * k;
        }
        w += h / 6 * sum;
        d += h;
    }
    return 1;
}

double oregonator_front_speed(double q, double f, double z)
{
    Folds r = folds(q, f);
    if (!(z > curve(q, f, r.low)) || !(z < curve(q, f, r.high))) {
        return NAN;
    }
    double ahead = root(curve, q, f, q * (1 + 1e-12), r.low, z, -1);
    double behind = root(curve, q, f, r.high, 1, z, -1), lo = 0, hi = 2;
    if (overshoots(q, f, z, ahead, behind, 0)) {
        return NAN;
    }
    for (int i = 0; i < 40; i++) {
        double mid = 0.5 * (lo + hi);
        if (overshoots(q, f, z, ahead, behind, mid)) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    return 0.5 * (lo + hi);
}

void oregonator_medium_step(const Oregonator *p, double *x, double *z, int n, double dx, double dt,
                            int recover)
{
    double left = x[0];
    for (int i = 0; i < n; i++) {
        double here = x[i], right = i + 1 < n ? x[i + 1] : here;
        x[i] = here + dt * (fast(p->q, p->f, here, z[i]) + (left - 2 * here + right) / (dx * dx));
        if (recover) {
            z[i] += dt * p->eps * (here - z[i]);
        }
        left = here;
    }
}

double oregonator_wave_speed(const Oregonator *p, double z0, int recover)
{
    enum { N = 600, FIRST = 250, SECOND = 500 };
    const double dx = 0.2, dt = 0.001, level = 0.3;
    double x[N], z[N], passed = -1;
    Folds r = folds(p->q, p->f);
    double rest = root(curve, p->q, p->f, p->q * (1 + 1e-12), r.low, z0, -1);
    for (int i = 0; i < N; i++) {
        x[i] = i < 25 ? 0.9 : rest;
        z[i] = z0;
    }
    int mark = FIRST;
    for (long i = 0; i < 1000000; i++) {
        double before = x[mark];
        oregonator_medium_step(p, x, z, N, dx, dt, recover);
        if (before < level && x[mark] >= level) {
            double t = dt * (i + (level - before) / (x[mark] - before));
            if (mark == SECOND) {
                return (SECOND - FIRST) * dx / (t - passed);
            }
            passed = t;
            mark = SECOND;
        }
    }
    return NAN;
}
