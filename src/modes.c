/*
 * safequad: search for the modes of an integrand that is given on the log scale,
 * for safequad1d(log.f = TRUE). See R/logscale.R for the purpose. The log of a
 * density slopes towards a peak also where the density itself is 0 in double
 * precision. The result is used only to find the scale and the positions at
 * which the range is split, so that the modes need not be exact.
 *
 * The points are kept sorted. All new points of one step go to the R function
 * in one call.
 */

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Utils.h>
#include <math.h>
#include <float.h>
#include <string.h>

typedef struct {
    SEXP g;                 /* R function (x, nan.ok) that returns log f     */
    SEXP env;
    double lower, upper;
    double *x, *y;          /* the points, increasing, and the values there   */
    int n, cap;
} Search;

/* x ^ y for finite x > 0, with the small whole exponents as products, as R
   computes them */
static double r_pow(double x, double y)
{
    if (y == 2.0) return x * x;
    if (y == 3.0) return x * x * x;
    if (y == 4.0) return x * x * x * x;
    if (x == 1.0 || y == 0.0) return 1.0;
    return pow(x, y);
}

static double *room(int n)
{
    return (double *) R_alloc((size_t) (n > 0 ? n : 1), sizeof(double));
}

/* is v among the points? */
static int known(const Search *S, double v)
{
    int lo = 0, hi = S->n - 1;
    while (lo <= hi) {
        int mid = lo + (hi - lo) / 2;
        if (S->x[mid] == v) return 1;
        if (S->x[mid] < v) lo = mid + 1; else hi = mid - 1;
    }
    return 0;
}

/* number (from 0) of the point v, which is among the points */
static int where(const Search *S, double v)
{
    for (int i = 0; i < S->n; i++) if (S->x[i] == v) return i;
    return -1;
}

/* Adds the points of z that are inside the range and new, with their values.
 * Points at which the value is not a number are left out; this can happen
 * exactly at a singularity. Returns 0 if there is no new point. The function
 * is called with the points in the order of z. */
static int add(Search *S, const double *z, int nz)
{
    if (nz <= 0) return 0;
    double *keep = room(nz), *sorted = room(nz);
    int *index = (int *) R_alloc((size_t) nz, sizeof(int));
    int m = 0;
    for (int i = 0; i < nz; i++)
        if (z[i] > S->lower && z[i] < S->upper && !known(S, z[i])) keep[m++] = z[i];
    if (m == 0) return 0;
    /* equal points: the first one stays */
    for (int i = 0; i < m; i++) { sorted[i] = keep[i]; index[i] = i; }
    rsort_with_index(sorted, index, m);
    char *drop = (char *) R_alloc((size_t) m, sizeof(char));
    memset(drop, 0, (size_t) m);
    for (int i = 0; i < m; ) {
        int j = i, first = index[i];
        while (j + 1 < m && sorted[j + 1] == sorted[i]) { j++; if (index[j] < first) first = index[j]; }
        for (int k = i; k <= j; k++) if (index[k] != first) drop[index[k]] = 1;
        i = j + 1;
    }
    int u = 0;
    for (int i = 0; i < m; i++) if (!drop[i]) keep[u++] = keep[i];
    m = u;

    SEXP arg = PROTECT(allocVector(REALSXP, m));
    memcpy(REAL(arg), keep, (size_t) m * sizeof(double));
    SEXP yes = PROTECT(ScalarLogical(1));
    SEXP call = PROTECT(lang3(S->g, arg, yes));
    SEXP val = PROTECT(eval(call, S->env));
    if (!isReal(val) || XLENGTH(val) != m)
        error("internal error: wrong result of the function in C_find_modes");
    double *v = room(m);
    memcpy(v, REAL(val), (size_t) m * sizeof(double));
    UNPROTECT(4);

    u = 0;
    for (int i = 0; i < m; i++) if (!ISNAN(v[i])) { keep[u] = keep[i]; v[u] = v[i]; u++; }
    m = u;
    if (m == 0) return 0;
    for (int i = 0; i < m; i++) { sorted[i] = keep[i]; index[i] = i; }
    rsort_with_index(sorted, index, m);

    /* merge; the arrays grow by doubling. The work space of this function is small
       and is released by R when the search returns. */
    int total = S->n + m;
    {
        double *nx = sorted, *ny = room(m);
        for (int i = 0; i < m; i++) ny[i] = v[index[i]];
        double *px = S->x, *py = S->y;
        if (total > S->cap) {
            int cap = 2 * total + 64;
            px = room(cap); py = room(cap);
            S->cap = cap;
        }
        /* merge from the back, so that it also works in place */
        int i = S->n - 1, j = m - 1, k = total - 1;
        while (j >= 0) {
            if (i >= 0 && S->x[i] > nx[j]) { px[k] = S->x[i]; py[k] = S->y[i]; i--; }
            else { px[k] = nx[j]; py[k] = ny[j]; j--; }
            k--;
        }
        if (px != S->x) for (; i >= 0; i--) { px[i] = S->x[i]; py[i] = S->y[i]; }
        S->x = px; S->y = py; S->n = total;
    }
    return 1;
}

/* On an infinite range: 'last' and 'previous' are the numbers (from 0) of the
 * outermost point and its neighbor. The contribution of a range of distances
 * is about f times the distance. Where this product does not decrease at the
 * outermost point, more points are added in that direction. */
static int extend(Search *S, int last, int previous, int outward, double origin,
                  double limit_exp, int n_steps)
{
    double d1 = fabs(S->x[last] - origin), d2 = fabs(S->x[previous] - origin);
    double v1 = S->y[last] + log(d1), v2 = S->y[previous] + log(d2);
    if (!R_FINITE(v1) || !R_FINITE(v2) || d1 == 0 || !(v1 >= v2)) return 0;
    double e = log10(d1);
    if ((outward && e >= limit_exp) || (!outward && e <= -limit_exp)) return 0;
    double diff = S->x[last] - origin, sign = diff > 0 ? 1.0 : (diff < 0 ? -1.0 : 0.0);
    double *z = room(n_steps);
    int m = 0;
    for (int k = 1; k <= n_steps; k++) {
        double step = (double) k / 4, t = outward ? e + step : e - step;
        if (outward && !(t <= limit_exp)) t = limit_exp;
        if (!outward && !(t >= -limit_exp)) t = -limit_exp;
        double p = r_pow(10.0, t);
        /* equal values follow each other directly: the first one stays */
        if (m > 0 && p == z[m - 1]) continue;
        z[m++] = p;
    }
    for (int k = 0; k < m; k++) z[k] = origin + sign * z[k];
    return add(S, z, m);
}

/* The local maximum with the largest value that has a dip of at least 'flat'
 * between it and every known mode; -1 if there is none. */
static int next_candidate(const Search *S, const double *mode, int n_mode, double flat)
{
    int n = S->n, nk = 0;
    const double *x = S->x, *y = S->y;
    const void *vmax = vmaxget();
    int *k = (int *) R_alloc((size_t) (n > 0 ? n : 1), sizeof(int));
    for (int i = 0; i < n; i++) {
        double before = i > 0 ? y[i - 1] : R_NegInf, after = i < n - 1 ? y[i + 1] : R_NegInf;
        if (y[i] > before && y[i] >= after && y[i] > R_NegInf) k[nk++] = i;
    }
    /* by decreasing value; equal values in the order of the points */
    for (int a = 1; a < nk; a++) {
        int t = k[a], b = a - 1;
        while (b >= 0 && y[k[b]] < y[t]) { k[b + 1] = k[b]; b--; }
        k[b + 1] = t;
    }
    int found = -1;
    for (int c = 0; c < nk && found < 0; c++) {
        int i = k[c], ok = 1;
        for (int j = 0; j < n_mode && ok; j++) {
            double lo = mode[j] < x[i] ? mode[j] : x[i], hi = mode[j] > x[i] ? mode[j] : x[i];
            double dip = R_PosInf;
            for (int p = 0; p < n; p++) if (x[p] >= lo && x[p] <= hi && y[p] < dip) dip = y[p];
            if (dip > y[i] - flat) ok = 0;
        }
        if (ok) found = i;
    }
    vmaxset(vmax);
    return found;
}

/* Arguments: the R function, its environment, the range, extra starting points,
 * the constants of the starting points (fractions of a finite range, distances
 * near its ends, and distances on an infinite range), and the settings
 * flat, max.modes, max.round, n.inner, ratio, narrow, limit.exp, decades.
 * Returns NULL if the function is not a number at all starting points, and
 * otherwise a list: the largest finite value, the positions of the modes, their
 * values and scales, whether a mode is at the end of the points, and whether
 * the range should be split there. */
SEXP C_find_modes(SEXP g, SEXP env, SEXP lower_, SEXP upper_, SEXP extra_, SEXP unit_,
                  SEXP near_, SEXP far_, SEXP set_)
{
    if (!isFunction(g) || !isEnvironment(env) || !isReal(extra_) || !isReal(unit_) ||
        !isReal(near_) || !isReal(far_) || !isReal(set_) || LENGTH(set_) != 8)
        error("internal error: wrong arguments in C_find_modes");
    Search S;
    memset(&S, 0, sizeof S);
    S.g = g; S.env = env;
    S.lower = asReal(lower_); S.upper = asReal(upper_);
    const double *set = REAL(set_);
    double flat = set[0], ratio = set[4], narrow = set[5], limit_exp = set[6];
    int max_modes = (int) set[1], max_round = (int) set[2], n_inner = (int) set[3],
        decades = (int) set[7];
    if (ISNAN(S.lower) || ISNAN(S.upper) || max_modes < 0 || n_inner < 1 || decades < 1 ||
        !(ratio > 1) || !R_FINITE(limit_exp))
        error("internal error: wrong settings in C_find_modes");
    double lower = S.lower, upper = S.upper, length = upper - lower;
    int finite = R_FINITE(lower) && R_FINITE(upper);
    const double *unit = REAL(unit_), *near = REAL(near_), *far = REAL(far_), *extra = REAL(extra_);
    int n_unit = LENGTH(unit_), n_near = LENGTH(near_), n_far = LENGTH(far_), n_extra = LENGTH(extra_);

    /* the starting points: evenly spaced in a finite range, with more points near
       its ends, and spaced geometrically on an infinite range */
    {
        int cap = n_unit + 2 * n_near + 2 * n_far + 1 + n_extra, m = 0;
        double *z = room(cap);
        if (finite) {
            for (int i = 0; i < n_unit; i++) z[m++] = lower + length * unit[i];
            for (int i = 0; i < n_near; i++) z[m++] = lower + length * near[i];
            for (int i = 0; i < n_near; i++) z[m++] = upper - length * near[i];
        } else if (R_FINITE(lower)) {
            for (int i = 0; i < n_far; i++) z[m++] = lower + far[i];
        } else if (R_FINITE(upper)) {
            for (int i = 0; i < n_far; i++) z[m++] = upper - far[i];
        } else {
            for (int i = 0; i < n_far; i++) z[m++] = -far[i];
            z[m++] = 0;
            for (int i = 0; i < n_far; i++) z[m++] = far[i];
        }
        /* sorted, without equal points and without missing values */
        int u = 0;
        for (int i = 0; i < m; i++) if (!ISNAN(z[i])) z[u++] = z[i];
        m = u;
        R_rsort(z, m);
        u = 0;
        for (int i = 0; i < m; i++) if (u == 0 || z[i] != z[u - 1]) z[u++] = z[i];
        m = u;
        u = 0;
        for (int i = 0; i < m; i++) if (z[i] > lower && z[i] < upper) z[u++] = z[i];
        m = u;
        for (int i = 0; i < n_extra; i++) z[m++] = extra[i];
        if (!add(&S, z, m)) return R_NilValue;
    }

    /* On an infinite range the starting points cover the distances 1e-10 to 1e10
       from the finite end, or from 0. The search continues beyond them where the
       integrand has not decayed, up to the limits of the numbers. The same holds
       towards an end at 0. */
    if (!R_FINITE(length)) {
        double origin = R_FINITE(lower) ? lower : (R_FINITE(upper) ? upper : 0);
        int n_steps = 4 * decades, rounds = 2 * ((int) limit_exp / decades);
        for (int round = 0; round < rounds; round++) {
            int n = S.n, more = 0;
            if (n < 3) break;
            if (R_FINITE(lower)) {
                more = extend(&S, n - 1, n - 2, 1, origin, limit_exp, n_steps);
                if (origin == 0) more = extend(&S, 0, 1, 0, origin, limit_exp, n_steps) || more;
            } else if (R_FINITE(upper)) {
                more = extend(&S, 0, 1, 1, origin, limit_exp, n_steps);
                if (origin == 0) {
                    n = S.n;
                    more = extend(&S, n - 1, n - 2, 0, origin, limit_exp, n_steps) || more;
                }
            } else {
                more = extend(&S, n - 1, n - 2, 1, origin, limit_exp, n_steps);
                more = extend(&S, 0, 1, 1, origin, limit_exp, n_steps) || more;
            }
            if (!more) break;
        }
    }

    int cap_modes = max_modes > 0 ? max_modes : 1, n_mode = 0;
    double *mode = room(cap_modes), *width = room(cap_modes);
    int *edge = (int *) R_alloc((size_t) cap_modes, sizeof(int));
    while (n_mode < max_modes) {
        int i = next_candidate(&S, mode, n_mode, flat);
        if (i < 0) break;
        double a = S.x[i], b = S.x[i];
        /* narrow the interval until the values in it differ little */
        for (int round = 0; round < max_round; round++) {
            a = i > 0 ? S.x[i - 1] : S.x[i];
            b = i < S.n - 1 ? S.x[i + 1] : S.x[i];
            double low = S.y[i];
            if (i > 0 && S.y[i - 1] < low) low = S.y[i - 1];
            if (i < S.n - 1 && S.y[i + 1] < low) low = S.y[i + 1];
            if (S.y[i] == R_PosInf || S.y[i] - low <= flat ||
                b - a <= 16 * DBL_EPSILON * fabs(S.x[i]))
                break;
            double *z = room(2 * n_inner), xi = S.x[i];
            for (int k = 1; k <= n_inner; k++) {
                double s = (double) k / (n_inner + 1);
                z[k - 1] = a + (xi - a) * s;
                z[n_inner + k - 1] = xi + (b - xi) * s;
            }
            if (!add(&S, z, 2 * n_inner)) break;
            int best = -1;
            for (int p = 0; p < S.n; p++)
                if (S.x[p] >= a && S.x[p] <= b && (best < 0 || S.y[p] > S.y[best])) best = p;
            i = best;
        }
        double at = S.x[i], size = b - a;
        if (!(size >= 16 * DBL_EPSILON * fabs(at))) size = 16 * DBL_EPSILON * fabs(at);
        edge[n_mode] = i == 0 || i == S.n - 1;
        mode[n_mode] = at;
        width[n_mode] = size;
        n_mode++;
        /* look for other modes at increasing distances from this one */
        double reach;
        if (R_FINITE(length)) reach = length;
        else {
            reach = size;
            if (fabs(at) > reach) reach = fabs(at);
            if (1 > reach) reach = 1;
            reach *= 1e4;
        }
        double span = reach / size;
        if (!(span >= 1)) span = ISNAN(span) ? span : 1;
        if (span > 1e300) span = 1e300;
        double count = ceil(log(span) / log(ratio));
        if (ISNAN(count) || count < 0 || count > 1e6)
            error("the search for the modes failed: a mode has no width");
        int n_step = (int) count + 1;
        double *z = room(2 * n_step);
        for (int k = 0; k < n_step; k++) {
            double step = size * r_pow(ratio, (double) k);
            z[k] = at - step;
            z[n_step + k] = at + step;
        }
        add(&S, z, 2 * n_step);
    }

    /* Scale of a mode: the distance to the nearest point at which the logarithm is
       lower by 'flat'. At a mode next to an end only one side counts, and the mode
       must be level there: where the logarithm still rises, there is no scale. */
    SEXP ans = PROTECT(allocVector(VECSXP, 6));
    SEXP names = PROTECT(allocVector(STRSXP, 6));
    const char *nm[6] = { "top", "at", "value", "scale", "edge", "split" };
    for (int i = 0; i < 6; i++) SET_STRING_ELT(names, i, mkChar(nm[i]));
    setAttrib(ans, R_NamesSymbol, names);
    double top = R_NegInf;
    int any_finite = 0;
    for (int p = 0; p < S.n; p++) if (S.y[p] < R_PosInf) {
        if (!any_finite || S.y[p] > top) top = S.y[p];
        any_finite = 1;
    }
    SET_VECTOR_ELT(ans, 0, ScalarReal(any_finite ? top : 0));
    SEXP at_ = PROTECT(allocVector(REALSXP, n_mode)), value_ = PROTECT(allocVector(REALSXP, n_mode)),
         scale_ = PROTECT(allocVector(REALSXP, n_mode)), edge_ = PROTECT(allocVector(LGLSXP, n_mode)),
         split_ = PROTECT(allocVector(LGLSXP, n_mode));
    for (int j = 0; j < n_mode; j++) {
        int i = where(&S, mode[j]);
        double value = S.y[i], nearest = R_PosInf;
        int any = 0;
        for (int p = 0; p < S.n; p++) if (R_FINITE(S.y[p]) && S.y[p] <= value - flat) {
            double d = fabs(S.x[p] - mode[j]);
            if (!any || d < nearest) nearest = d;
            any = 1;
        }
        double scale = nearest;
        if (!any || !R_FINITE(value)) scale = NA_REAL;
        else if (edge[j]) {
            int k = i == 0 ? 1 : i - 1;
            if (S.n < 2 || !(fabs(S.y[i] - S.y[k]) < 0.1 * flat)) scale = NA_REAL;
        }
        REAL(at_)[j] = mode[j];
        REAL(value_)[j] = value;
        REAL(scale_)[j] = scale;
        LOGICAL(edge_)[j] = edge[j];
        LOGICAL(split_)[j] = !edge[j] && (!R_FINITE(length) || width[j] < narrow * length);
    }
    SET_VECTOR_ELT(ans, 1, at_);
    SET_VECTOR_ELT(ans, 2, value_);
    SET_VECTOR_ELT(ans, 3, scale_);
    SET_VECTOR_ELT(ans, 4, edge_);
    SET_VECTOR_ELT(ans, 5, split_);
    UNPROTECT(7);
    return ans;
}
