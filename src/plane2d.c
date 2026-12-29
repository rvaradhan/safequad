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
