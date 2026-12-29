/*
 * safequad: helpers for the first stage of safequad2d() on a region with an
 * infinite limit (R/plane2d.R). The stage applies the trapezoidal rule in both
 * directions after a double-exponential change of variable, and then compares
 * the integrand at the points of a search with the values of the rule. These
 * routines do the parts of the search that are loops over its points.
 */

#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <limits.h>
#include <string.h>

#define MAX_ORDER 16

/* Weights of the polynomial through 'order' evenly spaced values, at the
 * fraction z of the step after value number order / 2 (counted from 1). The
 * value number i is at the node i - order / 2, and its weight is
 * scale[i] * product over j != i of (z - node j), where scale[i] is the
 * reciprocal of the product of (node i - node j). */
static void lagrange_scale(int order, double *scale)
{
    for (int i = 0; i < order; i++) {
        double v = 1.0;
        for (int j = 0; j < order; j++)
            if (j != i) v *= (double) (i - j);
        scale[i] = 1.0 / v;
    }
}

static void lagrange(double z, int order, const double *scale, double *w)
{
    int half = order / 2;
    double before[MAX_ORDER], after = 1.0;
    before[0] = 1.0;
    for (int i = 1; i < order; i++)
        before[i] = before[i - 1] * (z - (double) (i - half));
    for (int i = order - 1; i >= 0; i--) {
        w[i] = scale[i] * before[i] * after;
        after *= z - (double) (i + 1 - half);
    }
}

/* Values of the rule, interpolated at points.
 *   g      n by n matrix of the values of the rule; row i belongs to the rule
 *          variable -tmax + (i - 1) h of x, column j to that of y
 *   tx, ty rule variables of the points; NA for a point outside the region
 *   order  number of values used in each direction
 *   small  if no value among those used exceeds this in size, the result is 0
 * Values of the rule beyond the matrix are 0. */
SEXP C_plane_fit(SEXP g_, SEXP h_, SEXP tmax_, SEXP tx_, SEXP ty_, SEXP order_, SEXP small_)
{
    if (!isReal(g_) || !isMatrix(g_) || !isReal(tx_) || !isReal(ty_))
        error("internal error: wrong argument types in C_plane_fit");
    int n = nrows(g_), order = asInteger(order_);
    R_xlen_t np = XLENGTH(tx_);
    double h = asReal(h_), tmax = asReal(tmax_), small = asReal(small_);
    if (ncols(g_) != n || n < 1 || XLENGTH(ty_) != np || order == NA_INTEGER ||
        order < 2 || order > MAX_ORDER || !(h > 0) || !R_FINITE(tmax))
        error("internal error: wrong arguments in C_plane_fit");
    const double *g = REAL(g_), *tx = REAL(tx_), *ty = REAL(ty_);
    SEXP out_ = PROTECT(allocVector(REALSXP, np));
    double *out = REAL(out_);
    int half = order / 2;
    double top = (double) (n - 1);
    double lx[MAX_ORDER], ly[MAX_ORDER], scale[MAX_ORDER], z[MAX_ORDER * MAX_ORDER];
    lagrange_scale(order, scale);

    for (R_xlen_t p = 0; p < np; p++) {
        out[p] = 0.0;
        if (ISNAN(tx[p]) || ISNAN(ty[p])) continue;
        double ix = (tx[p] + tmax) / h, iy = (ty[p] + tmax) / h;
        if (ISNAN(ix) || ISNAN(iy)) continue;
        if (ix < 0.0) ix = 0.0; else if (ix > top) ix = top;
        if (iy < 0.0) iy = 0.0; else if (iy > top) iy = top;
        int kx = (int) floor(ix), ky = (int) floor(iy);
        double largest = 0.0;
        for (int b = 0; b < order; b++) {
            int j = ky + b + 1 - half;
            for (int a = 0; a < order; a++) {
                int i = kx + a + 1 - half;
                double v = (i >= 0 && i < n && j >= 0 && j < n) ? g[i + (R_xlen_t) n * j] : 0.0;
                z[a + order * b] = v;
                if (fabs(v) > largest) largest = fabs(v);
            }
        }
        if (!(largest > small)) continue;
        lagrange(ix - kx, order, scale, lx);
        lagrange(iy - ky, order, scale, ly);
        double sum = 0.0;
        for (int b = 0; b < order; b++) {
            double row = 0.0;
            for (int a = 0; a < order; a++)
                row += lx[a] * z[a + order * b];
            sum += ly[b] * row;
        }
        out[p] = sum;
    }
    UNPROTECT(1);
    return out_;
}

/* Numbers (from 1) of the points whose size exceeds 'above' times the largest
 * size among their neighbors. 'neighbor' is an integer matrix with one row for
 * each point; 0 means that there is no neighbor. */
SEXP C_plane_high(SEXP size_, SEXP neighbor_, SEXP above_)
{
    if (!isReal(size_) || !isInteger(neighbor_) || !isMatrix(neighbor_))
        error("internal error: wrong argument types in C_plane_high");
    R_xlen_t n = XLENGTH(size_);
    int k = ncols(neighbor_);
    if ((R_xlen_t) nrows(neighbor_) != n || n > INT_MAX)
        error("internal error: wrong arguments in C_plane_high");
    const double *size = REAL(size_);
    const int *nb = INTEGER(neighbor_);
    double above = asReal(above_);
    R_xlen_t count = 0;
    for (int pass = 0; pass < 2; pass++) {
        SEXP out_ = R_NilValue;
        int *out = NULL;
        if (pass == 1) {
            out_ = PROTECT(allocVector(INTSXP, count));
            out = INTEGER(out_);
            count = 0;
        }
        for (R_xlen_t p = 0; p < n; p++) {
            double around = 0.0;
            for (int c = 0; c < k; c++) {
                int i = nb[p + n * c];
                if (i == NA_INTEGER || i < 1 || i > n) continue;
                if (size[i - 1] > around) around = size[i - 1];
            }
            if (size[p] > above * around) {
                if (pass == 1) out[count] = (int) (p + 1);
                count++;
            }
        }
        if (pass == 1) {
            UNPROTECT(1);
            return out_;
        }
    }
    return R_NilValue;   /* not reached */
}

/* Groups of points that are close to each other. Two points are joined if
 * their distance is at most 'factor' times the larger of their two gaps, and
 * a group is all points that are joined directly or through other points.
 * Returns for each point the smallest number (from 1) of a point in its group. */
static int find_root(int *parent, int i)
{
    while (parent[i] != i) {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    return i;
}

SEXP C_plane_groups(SEXP u_, SEXP v_, SEXP gap_, SEXP factor_)
{
    if (!isReal(u_) || !isReal(v_) || !isReal(gap_))
        error("internal error: wrong argument types in C_plane_groups");
    R_xlen_t len = XLENGTH(u_);
    if (XLENGTH(v_) != len || XLENGTH(gap_) != len || len > 100000)
        error("internal error: wrong arguments in C_plane_groups");
    int n = (int) len;
    const double *u = REAL(u_), *v = REAL(v_), *gap = REAL(gap_);
    double factor = asReal(factor_);
    SEXP out_ = PROTECT(allocVector(INTSXP, n));
    int *parent = INTEGER(out_);
    for (int i = 0; i < n; i++) parent[i] = i;
    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            double reach = factor * (gap[i] > gap[j] ? gap[i] : gap[j]);
            double du = u[i] - u[j], dv = v[i] - v[j];
            if (sqrt(du * du + dv * dv) <= reach) {
                int a = find_root(parent, i), b = find_root(parent, j);
                /* the smaller number becomes the root, so that the root of a
                   group is its smallest number */
                if (a < b) parent[b] = a; else if (b < a) parent[a] = b;
            }
        }
    }
    for (int i = 0; i < n; i++) parent[i] = find_root(parent, i);
    for (int i = 0; i < n; i++) parent[i] += 1;
    UNPROTECT(1);
    return out_;
}

/* The uphill climbs of the search, side by side. Each climb is the Nelder-Mead
 * method as in optim() (Nash's variant, with its constants and its rules for
 * ties), which maximizes fn from one starting point and evaluates one point at
 * a time. Here all climbs take each step together, so that fn is called with
 * the points of all climbs at once: about two calls for each step.
 *   fn      R function of two vectors (u, v) that returns the heights, all finite
 *   u, v    starting points
 *   scale   unit of each climb, as 'parscale' of optim()
 *   maxit   a climb ends when it has used more than this number of evaluations
 *   reltol  relative tolerance of the heights, as in optim()
 * Returns a matrix with the columns u and v of the highest point of each climb. */
#define NM_BIG 1.0e+35

typedef struct {
    double P[2][4];      /* three vertices and a work point, in units of scale */
    double F[3];         /* minus the heights at the vertices                  */
    double B[2];         /* point that is being evaluated                      */
    double VL, VH, VR, oldsize, convtol;
    int L, H;            /* numbers (from 1) of the best and worst vertex      */
    int funcount, calcvert, done, expand;
} Climb;

/* calls fn for 'm' points and returns minus the heights in 'out' */
static void climb_eval(SEXP fn, SEXP env, const double *pu, const double *pv, int m,
                       double *out)
{
    if (m == 0) return;
    SEXP a = PROTECT(allocVector(REALSXP, m));
    SEXP b = PROTECT(allocVector(REALSXP, m));
    memcpy(REAL(a), pu, (size_t) m * sizeof(double));
    memcpy(REAL(b), pv, (size_t) m * sizeof(double));
    SEXP call = PROTECT(lang3(fn, a, b));
    SEXP r = PROTECT(eval(call, env));
    if (!isReal(r) || XLENGTH(r) != m)
        error("internal error: wrong result of the height function in C_plane_climb");
    const double *h = REAL(r);
    for (int i = 0; i < m; i++) {
        double f = -h[i];
        out[i] = R_FINITE(f) ? f : NM_BIG;
    }
    UNPROTECT(4);
}

SEXP C_plane_climb(SEXP fn, SEXP env, SEXP u_, SEXP v_, SEXP scale_, SEXP maxit_, SEXP reltol_)
{
    if (!isFunction(fn) || !isEnvironment(env) || !isReal(u_) || !isReal(v_) || !isReal(scale_))
        error("internal error: wrong argument types in C_plane_climb");
    R_xlen_t len = XLENGTH(u_);
    int maxit = asInteger(maxit_);
    double reltol = asReal(reltol_);
    if (XLENGTH(v_) != len || XLENGTH(scale_) != len || len > 100000 ||
        maxit == NA_INTEGER || ISNAN(reltol))
        error("internal error: wrong arguments in C_plane_climb");
    int K = (int) len;
    const double *u = REAL(u_), *v = REAL(v_), *scale = REAL(scale_);
    const double alpha = 1.0, bet = 0.5, gamm = 2.0;
    SEXP out_ = PROTECT(allocMatrix(REALSXP, K, 2));
    double *out = REAL(out_);
    if (K == 0) { UNPROTECT(1); return out_; }
    for (int k = 0; k < K; k++)
        if (!R_FINITE(u[k]) || !R_FINITE(v[k]) || !(scale[k] > 0) || !R_FINITE(scale[k]))
            error("internal error: wrong starting points in C_plane_climb");

    Climb *S = (Climb *) R_alloc((size_t) K, sizeof(Climb));
    /* at most two points of each climb are evaluated in one call */
    double *pu = (double *) R_alloc((size_t) (2 * K), sizeof(double));
    double *pv = (double *) R_alloc((size_t) (2 * K), sizeof(double));
    double *f = (double *) R_alloc((size_t) (2 * K), sizeof(double));
    int m;

    /* the starting points, and from each a first triangle */
    for (int k = 0; k < K; k++) {
        pu[k] = u[k] / scale[k] * scale[k];
        pv[k] = v[k] / scale[k] * scale[k];
    }
    climb_eval(fn, env, pu, pv, K, f);
    for (int k = 0; k < K; k++) {
        Climb *c = &S[k];
        double x0[2] = { u[k] / scale[k], v[k] / scale[k] };
        memset(c, 0, sizeof(Climb));
        c->F[0] = f[k];
        c->funcount = 1;
        c->convtol = reltol * (fabs(f[k]) + reltol);
        double step = 0.0, size = 0.0;
        for (int i = 0; i < 2; i++)
            if (0.1 * fabs(x0[i]) > step) step = 0.1 * fabs(x0[i]);
        if (step == 0.0) step = 0.1;
        for (int i = 0; i < 2; i++) c->P[i][0] = x0[i];
        for (int j = 2; j <= 3; j++) {
            for (int i = 0; i < 2; i++) c->P[i][j - 1] = x0[i];
            double trystep = step;
            while (c->P[j - 2][j - 1] == x0[j - 2]) {
                c->P[j - 2][j - 1] = x0[j - 2] + trystep;
                trystep *= 10;
            }
            size += trystep;
        }
        c->oldsize = size;
        c->calcvert = 1;
        c->L = 1;
        if (maxit <= 0) c->done = 1;
    }

    for (;;) {
        /* vertices that are new, after the start or after a shrink */
        m = 0;
        for (int k = 0; k < K; k++) {
            Climb *c = &S[k];
            if (c->done || !c->calcvert) continue;
            for (int j = 0; j < 3; j++) if (j + 1 != c->L) {
                pu[m] = c->P[0][j] * scale[k]; pv[m] = c->P[1][j] * scale[k]; m++;
            }
        }
        climb_eval(fn, env, pu, pv, m, f);
        m = 0;
        for (int k = 0; k < K; k++) {
            Climb *c = &S[k];
            if (c->done || !c->calcvert) continue;
            for (int j = 0; j < 3; j++) if (j + 1 != c->L) {
                c->F[j] = f[m++];
                c->funcount++;
            }
            c->calcvert = 0;
        }

        /* best and worst vertex, the test of convergence, and the reflected point */
        m = 0;
        int active = 0;
        for (int k = 0; k < K; k++) {
            Climb *c = &S[k];
            if (c->done) continue;
            c->VL = c->F[c->L - 1];
            c->VH = c->VL;
            c->H = c->L;
            for (int j = 1; j <= 3; j++) {
                if (j != c->L) {
                    double fj = c->F[j - 1];
                    if (fj < c->VL) { c->L = j; c->VL = fj; }
                    if (fj > c->VH) { c->H = j; c->VH = fj; }
                }
            }
            if (c->VH <= c->VL + c->convtol) { c->done = 1; continue; }
            for (int i = 0; i < 2; i++) {
                double temp = -c->P[i][c->H - 1];
                for (int j = 0; j < 3; j++) temp += c->P[i][j];
                c->P[i][3] = temp / 2;
                c->B[i] = (1.0 + alpha) * c->P[i][3] - alpha * c->P[i][c->H - 1];
            }
            pu[m] = c->B[0] * scale[k]; pv[m] = c->B[1] * scale[k]; m++;
            active++;
        }
        if (!active) break;
        climb_eval(fn, env, pu, pv, m, f);

        /* the second point of the step: farther out if the reflected point is
           the best so far, and otherwise halfway back */
        m = 0;
        for (int k = 0; k < K; k++) {
            Climb *c = &S[k];
            if (c->done) continue;
            c->VR = f[m];
            c->funcount++;
            if (c->VR < c->VL) {
                c->expand = 1;
                for (int i = 0; i < 2; i++) {
                    double e = gamm * c->B[i] + (1 - gamm) * c->P[i][3];
                    c->P[i][3] = c->B[i];
                    c->B[i] = e;
                }
            } else {
                c->expand = 0;
                if (c->VR < c->VH) {
                    for (int i = 0; i < 2; i++) c->P[i][c->H - 1] = c->B[i];
                    c->F[c->H - 1] = c->VR;
                }
                for (int i = 0; i < 2; i++)
                    c->B[i] = (1 - bet) * c->P[i][c->H - 1] + bet * c->P[i][3];
            }
            pu[m] = c->B[0] * scale[k]; pv[m] = c->B[1] * scale[k]; m++;
        }
        climb_eval(fn, env, pu, pv, m, f);
        m = 0;
        for (int k = 0; k < K; k++) {
            Climb *c = &S[k];
            if (c->done) continue;
            double fb = f[m++];
            c->funcount++;
            if (c->expand) {
                if (fb < c->VR) {
                    for (int i = 0; i < 2; i++) c->P[i][c->H - 1] = c->B[i];
                    c->F[c->H - 1] = fb;
                } else {
                    for (int i = 0; i < 2; i++) c->P[i][c->H - 1] = c->P[i][3];
                    c->F[c->H - 1] = c->VR;
                }
            } else if (fb < c->F[c->H - 1]) {
                for (int i = 0; i < 2; i++) c->P[i][c->H - 1] = c->B[i];
                c->F[c->H - 1] = fb;
            } else if (c->VR >= c->VH) {
                /* shrink towards the best vertex */
                double size = 0.0;
                c->calcvert = 1;
                for (int j = 0; j < 3; j++) if (j + 1 != c->L) {
                    for (int i = 0; i < 2; i++) {
                        c->P[i][j] = bet * (c->P[i][j] - c->P[i][c->L - 1]) + c->P[i][c->L - 1];
                        size += fabs(c->P[i][j] - c->P[i][c->L - 1]);
                    }
                }
                if (size < c->oldsize) c->oldsize = size;
                else c->done = 1;
            }
            if (c->funcount > maxit) c->done = 1;
        }
    }
    for (int k = 0; k < K; k++) {
        out[k] = S[k].P[0][S[k].L - 1] * scale[k];
        out[k + K] = S[k].P[1][S[k].L - 1] * scale[k];
    }
    UNPROTECT(1);
    return out_;
}
