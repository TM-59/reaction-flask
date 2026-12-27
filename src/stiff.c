/* RODAS3 (Sandu et al. 1997): four stages, order 3, stiffly accurate, with an embedded solution of
 * order 2. Each stage solves (1 / (dt / 2) - J) k = f(...) + ... with the same matrix. */
#include "stiff.h"

#include <math.h>

/* Gaussian elimination with partial pivoting; a and b are overwritten, b with the solution. */
static void solve(int n, double *a, double *b)
{
    for (int c = 0; c < n; c++) {
        int top = c;
        for (int r = c + 1; r < n; r++) {
            top = fabs(a[r * n + c]) > fabs(a[top * n + c]) ? r : top;
        }
        for (int j = 0; j < n; j++) {
            double t = a[c * n + j];
            a[c * n + j] = a[top * n + j];
            a[top * n + j] = t;
        }
        double t = b[c];
        b[c] = b[top];
        b[top] = t;
        for (int r = c + 1; r < n; r++) {
            double w = a[r * n + c] / a[c * n + c];
            for (int j = c; j < n; j++) {
                a[r * n + j] -= w * a[c * n + j];
            }
            b[r] -= w * b[c];
        }
    }
    for (int r = n - 1; r >= 0; r--) {
        for (int j = r + 1; j < n; j++) {
            b[r] -= a[r * n + j] * b[j];
        }
        b[r] /= a[r * n + r];
    }
}

double stiff_try(const StiffSystem *s, const double *y, double dt, double *out)
{
    /* stage values y + sum a k, right-hand side f + sum c k / dt, result y + sum m k, error k4 */
    static const double a[4][3] = {{0, 0, 0}, {0, 0, 0}, {2, 0, 0}, {2, 0, 1}};
    static const double c[4][3] = {{0, 0, 0}, {4, 0, 0}, {1, -1, 0}, {1, -1, -8.0 / 3}};
    static const double m[4] = {2, 0, 1, 1};
    int n = s->n;
    double jac[STIFF_MAX * STIFF_MAX], k[4][STIFF_MAX], f[STIFF_MAX], w[STIFF_MAX], worst = 0;
    s->jacobian(s->p, y, jac);
    for (int i = 0; i < 4; i++) {
        double matrix[STIFF_MAX * STIFF_MAX];
        if (i != 1) { /* the second stage uses the derivative of the first */
            for (int j = 0; j < n; j++) {
                w[j] = y[j];
                for (int l = 0; l < i; l++) {
                    w[j] += a[i][l] * k[l][j];
                }
            }
            s->f(s->p, w, f);
        }
        for (int j = 0; j < n; j++) {
            k[i][j] = f[j];
            for (int l = 0; l < i; l++) {
                k[i][j] += c[i][l] * k[l][j] / dt;
            }
            for (int l = 0; l < n; l++) {
                matrix[j * n + l] = (j == l ? 2 / dt : 0) - jac[j * n + l];
            }
        }
        solve(n, matrix, k[i]);
    }
    for (int j = 0; j < n; j++) {
        out[j] = y[j];
        for (int i = 0; i < 4; i++) {
            out[j] += m[i] * k[i][j];
        }
        double allowed = s->tol * (fmax(fabs(y[j]), fabs(out[j])) + s->floor);
        worst = fmax(worst, fabs(k[3][j]) / allowed);
    }
    return worst;
}

double stiff_step(const StiffSystem *s, double *y, double *dt)
{
    double out[STIFF_MAX];
    for (;;) {
        double error = stiff_try(s, y, *dt, out), taken = *dt;
        double factor = error > 0 ? 0.9 / cbrt(error) : 5;
        *dt *= fmin(5, fmax(0.2, isnan(factor) ? 0.2 : factor));
        if (error <= 1) {
            for (int j = 0; j < s->n; j++) {
                y[j] = out[j];
            }
            return taken;
        }
    }
}
