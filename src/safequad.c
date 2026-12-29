/*
 * safequad: safeguarded one-dimensional integration with a cautious error
 * estimate.
 *
 * Method
 *   The range is divided into pieces. Each piece is mapped to the t axis by a
 *   double-exponential (DE) change of variable, after which the trapezoidal
 *   rule converges very fast, also when the integrand has an algebraic or
 *   logarithmic singularity at an end of the piece (Takahasi and Mori, 1974).
 *   The step is halved until the rule converges; earlier values are reused.
 *
 *   - All pending points of all pieces go to the R function in one call.
 *   - Each end of each piece is analyzed separately. The integrand is modeled
 *     there, the model supplies the contribution that lies beyond the sampled
 *     range, and it shows whether that contribution is finite. Two divergent
 *     halves can therefore not cancel.
 *   - Halving the step compares every new value with its interpolated value.
 *     A concentrated discrepancy marks a kink, a jump, an interior singularity
 *     or a narrow peak. That point is located by zooming in, and the piece is
 *     split there, so that the difficulty lies at an end, where DE is strong.
 *   - A scan with extra points looks for peaks that the rule has missed. On a
 *     finite range the scan uses Chebyshev points and is itself a quadrature
 *     rule (Clenshaw-Curtis type). If the integrand is smooth, the scan gives
 *     the integral and the steps above are not needed.
 *   - If f is 0 at (nearly) all points, one large extra search is made.
 *
 * All memory is allocated with R_alloc(), so an error in the integrand or an
 * interrupt cannot leak.
 */

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <math.h>
#include <float.h>
#include <string.h>
#include <stdlib.h>

#define NTIER    3          /* depths tried at 0 and at infinity              */
#define NPROBE   5          /* probe points per end and stage                */
#define KSTART   4          /* first level: step 2^-4                        */
#define NZOOM    34         /* points per round when zooming                 */
#define MAXCAND  16         /* points located at the same time               */
#define MAXROUND 24
#define NSHORT   32
#define NCLOSE   3          /* points very close to a finite end           */
#define CLOSETOL 3e-8       /* part of the integral that is worth a look   */
#define PI_      3.14159265358979323846
#define PI_2_    1.57079632679489661923
#define LN2_     0.69314718055994530942   /* LN2_ is not part of standard C */

#define ST_OK        0
#define ST_LIMIT     1
#define ST_DIVERGENT 2
#define ST_OSCILLATE 3
#define ST_NOISE     4
#define ST_INACCURATE 5
#define ST_UNDECIDED 6
#define TINY     1e-300                  /* below this, 1/value may overflow   */
#define FLOOR    1e-321                  /* rounding of denormalized numbers   */
#define ST_ZERO      7
#define RTMIN    (50 * DBL_EPSILON)      /* smallest relative tolerance used   */

/* Inline versions of small functions that are called very often. Like fmax() and
   fmin(), max2() and min2() ignore a NaN. */
#undef  R_FINITE
#define R_FINITE(x) isfinite(x)
static inline double max2(double a, double b) { return a > b || b != b ? a : b; }
static inline double min2(double a, double b) { return a < b || b != b ? a : b; }
static inline double pow2(int k) { return k < 62 ? (double) (1LL << k) : ldexp(1.0, k); }
static inline double step2(int k) { return 1 / pow2(k); }         /* 2^-k      */

typedef struct {                /* one end of a piece                         */
    int    inf;                 /* 1: at infinity, 0: at the finite point o   */
    double o;                   /* finite end point                           */
    double tcut;                /* |t| beyond which the model is used         */
    double u[NPROBE], h[NPROBE];/* log distance and f * distance at probes    */
    double dl[NPROBE];          /* distance from o at the probes              */
    int    deep;                /* 0: shallow stage, 1: deep stage            */
    int    model;               /* 0 zero, 1 power/log, 2 polynomial, -1 none */
    double sgn, al, c, q;       /* log|h| = al - c u - q log u                */
    double a0, a1, a2;          /* f = a0 + a1 d + a2 d^2                     */
    double miss;                /* relative (1) or absolute (2) misfit        */
    double tail, terr;
    int    diverges, osc;
    double rc;
    int    hard;                /* 1: something was located here              */
    double tiny;                /* neglected contribution                     */
    int    fb;                  /* 1: the shallow polynomial is a fallback    */
    double f0, f1, f2, fmiss, ftcut, fd;
    double *x; int nx, kx, jx;  /* model values beyond index jx at level kx   */
    double cu[NCLOSE], ch[NCLOSE]; int nclose;  /* like u and h, very close   */
} End;

typedef struct {
    int    type;                /* 0 [p,q], 1 [p,Inf), -1 (-Inf,p], 2 line    */
    double p, q;
    End    e[2];                /* e[0]: t -> -Inf, e[1]: t -> +Inf           */
    int    k, jlo, jhi;         /* level and index range of g                 */
    double *g;
    double T, S, d1, d2, R1, R2, RH;
    int    kr;                  /* level at which R1 was computed             */
    double err;
    int    status;              /* 0 active, 1 done, 2 stopped, 3 replaced    */
    int    code;                /* ST_ code when stopped                      */
    int    tiny;                /* too short for the change of variable       */
    int    nozoom, verified, depth, nnoise;
    double *r; int nr, r0;      /* residuals at the points added last         */
    double *ts, *gs, *ws; int ns, nnew;
    double *kx, *kf; int nk;     /* samples inherited from the parent         */
    double *kt, *kw;            /* their t and dx/dt, if known               */
    double *xs, *fs;            /* scan points and values                    */    /* scan points                                */
    double *zl, *zr; int nz;    /* requested zooms                            */
} Piece;

typedef struct {
    SEXP   f, env;
    double *x, *y; int n, cap;
    double neval; int ncall;
    double maxeval;
    double depth;               /* scale of the deepest end probes (1: full)   */
    double xmax, ymax;          /* largest |f| seen so far and its position   */
    int two; double x0;         /* 1: call f(x0, points), for safequad2d()        */
} Batch;

/* ------------------------------------------------------------- batches ---- */
static void need(Batch *B, int m)
{
    if (B->n + m <= B->cap) return;
    int cap = 2 * (B->n + m) + 256;
    double *x = (double *) R_alloc(cap, sizeof(double));
    if (B->n) memcpy(x, B->x, B->n * sizeof(double));
    B->x = x;
    B->y = (double *) R_alloc(cap, sizeof(double));
    B->cap = cap;
}

static SEXP spent_symbol = NULL;   /* set when the package is loaded */

static int push(Batch *B, double x)
{
    if (B->n >= B->cap) need(B, 1);
    B->x[B->n] = x;
    return B->n++;
}

static void run(Batch *B)
{
    int n = B->n;
    if (n == 0) return;
    SEXP a = PROTECT(allocVector(REALSXP, n));
    memcpy(REAL(a), B->x, n * sizeof(double));
    SEXP call;
    if (B->two) {
        SEXP a0 = PROTECT(allocVector(REALSXP, n));
        double *p0 = REAL(a0), v0 = B->x0;
        for (int i = 0; i < n; i++) p0[i] = v0;
        call = lang3(B->f, a0, a);
        UNPROTECT(1);
        PROTECT(call);
    } else call = PROTECT(lang2(B->f, a));
    SEXP r = PROTECT(eval(call, B->env));
    if (xlength(r) != n)
        error("the integrand returned %lld values for %d points; it must be vectorized",
              (long long) xlength(r), n);
    if (inherits(r, "factor")) error("the integrand returned a factor");
    if (TYPEOF(r) == REALSXP) {
        memcpy(B->y, REAL(r), n * sizeof(double));
    } else if (TYPEOF(r) == INTSXP || TYPEOF(r) == LGLSXP) {
        const int *ip = TYPEOF(r) == INTSXP ? INTEGER(r) : LOGICAL(r);
        for (int i = 0; i < n; i++) B->y[i] = ip[i] == NA_INTEGER ? NA_REAL : ip[i];
    } else error("the integrand must return numeric values");
    /* safequad2d() marks the values of the inner integrals in this way when the
       total number of evaluations has reached its limit; the outer integral then
       ends as at its own limit */
    int spent = !B->two && getAttrib(r, spent_symbol) != R_NilValue;
    UNPROTECT(3);
    for (int i = 0; i < n; i++) if (fabs(B->y[i]) > B->ymax) { B->ymax = fabs(B->y[i]); B->xmax = B->x[i]; }
    B->neval += n;
    B->ncall++;
    if (spent) B->maxeval = 0;
}

/* --------------------------------------------------------- change of variable */
static double ulp(double o) { return DBL_EPSILON * fabs(o); }

/* The nodes of the first levels and the default scan points are tabulated when
   the package is loaded; everything else is computed when needed. */
#define TK    6                          /* finest tabulated step: 2^-6        */
#define TN    400                        /* |t| up to 6.25                     */
#define SMAX  1024
static double tb_ch[TN + 1], tb_sh[TN + 1], tb_E[TN + 1], tb_ev[TN + 1];
static double tb_x[TN + 1], tb_w[TN + 1];   /* node and weight, whole line      */
static int    sc_n = 0;                  /* scan table: size and columns       */
static double sc_fr[SMAX], sc_t0[SMAX], sc_w0[SMAX], sc_z[SMAX], sc_t1[SMAX], sc_w1[SMAX];

#define NHI   8                          /* half width of the 16-point formula */
static double IWH[NHI];

static void make_tables(void)
{
    for (int i = 0; i < NHI; i++) {      /* Lagrange weights for a midpoint    */
        double xi = 2 * i + 1, w = 1;
        for (int j = 0; j < NHI; j++) {
            double xj = 2 * j + 1;
            if (j != i) w *= -xj / (xi - xj);
            w *= xj / (xi + xj);
        }
        IWH[i] = w;
    }
    for (int i = 0; i <= TN; i++) {
        double t = ldexp(i, -TK), sh = sinh(t);
        tb_ch[i] = cosh(t); tb_E[i] = exp(-PI_ * sh);
        double v = PI_2_ * sh, ev = exp(v);
        tb_sh[i] = sh; tb_ev[i] = ev;
        tb_x[i] = v < 0.3 ? sinh(v) : 0.5 * (ev - 1 / ev);
        tb_w[i] = 0.5 * (ev + 1 / ev) * PI_2_ * tb_ch[i];
    }
}

static void make_scan(int n)
{
    if (n == sc_n || n > SMAX) return;
    for (int m = 0; m < n; m++) {
        double fr = (m + 0.381966) / n, w = log(fr / (1 - fr)), sh = w / PI_;
        sc_fr[m] = fr; sc_t0[m] = asinh(sh);
        sc_w0[m] = fr * (1 - fr) * PI_ * sqrt(1 + sh * sh);
        double lz = -2.0 + 12.0 * fr;                       /* 0.14 to 2.2e4   */
        sc_z[m] = exp(lz); sh = lz / PI_2_;
        sc_t1[m] = asinh(sh); sc_w1[m] = sc_z[m] * PI_2_ * sqrt(1 + sh * sh);
    }
    sc_n = n;
}

/* node at t: point, weight dx/dt, distance d from the finite end on its side
   (or |x| scale), and end index */
static inline void node(const Piece *P, double t, double *x, double *w, double *d, int *side)
{
    double at = fabs(t), z = at * (1 << TK), ch, E = 0, ev = 0;
    int i = z <= TN ? (int) z : -1, up = t >= 0;
    *side = up;
    if (i >= 0 && i == z) {
        if (P->type == 2) {
            *x = up ? tb_x[i] : -tb_x[i]; *d = tb_x[i]; *w = tb_w[i];
            return;
        }
        ch = tb_ch[i]; E = tb_E[i];
        ev = up ? tb_ev[i] : 1 / tb_ev[i];
    } else {
        double sh = sinh(at), v = PI_2_ * (up ? sh : -sh);
        ch = sqrt(1 + sh * sh);
        if (P->type == 0) E = exp(-PI_ * sh); else ev = exp(v);
        if (P->type == 2) {
            *x = fabs(v) < 0.3 ? sinh(v) : 0.5 * (ev - 1 / ev);
            *d = fabs(*x);
            *w = 0.5 * (ev + 1 / ev) * PI_2_ * ch;
            return;
        }
    }
    if (P->type == 0) {
        *d = (P->q - P->p) * (E / (1 + E));
        *x = up ? P->q - *d : P->p + *d;
        *w = *d / (1 + E) * PI_ * ch;
    } else {
        *d = ev;
        *x = P->p + P->type * *d;
        *w = *d * PI_2_ * ch;
    }
}

/* log distance u (increasing outward) and du/dt far out on one side */
static void outer(const Piece *P, int side, double at, double *u, double *du)
{
    double ch, sh, z = at * (1 << TK);
    int i = z <= TN ? (int) z : -1;
    (void) side;
    if (i >= 0 && i == z) { ch = tb_ch[i]; sh = tb_sh[i]; } else { ch = cosh(at); sh = sinh(at); }
    if (P->type == 0) {
        double w = PI_ * sh, E = exp(-w);
        *u = w + log1p(E) - log(P->q - P->p); *du = PI_ * ch / (1 + E);
    }
    else if (P->type == 2) { *u = PI_2_ * sh - LN2_; *du = PI_2_ * ch; }
    else { *u = PI_2_ * sh; *du = PI_2_ * ch; }
}

static double t_of_u(const Piece *P, double u)
{
    double v;
    if (P->type == 0) {                    /* d = L E / (1 + E), E = exp(-w) */
        double z = u + log(P->q - P->p);
        v = (z > 30 ? z : log(expm1(z))) / PI_;
    }
    else if (P->type == 2) v = (u + LN2_) / PI_2_;
    else v = u / PI_2_;
    return asinh(v);
}

/* --------------------------------------------------------- ends: probe points */
static const double tier[NTIER] = {1.0, 0.42, 0.16};

/* On a half line that starts at a large p, a point p + d differs from p only if d
   is well above the spacing of the numbers there. Smallest log distance of a probe
   at the infinite end, or a negative number if there is no such limit. */
static double far_floor(const Piece *P)
{
    if (P->type == 2 || P->type == 0 || P->p == 0) return -1;
    double um = log(ldexp(ulp(P->p), 13));
    return um > 13.0 ? um : -1;
}

static void set_probes(Piece *P, int s, int deep, int tr, double depth)
{
    /* irregular, so that no period of the integrand fits them all */
    static const double sh_fin[NPROBE] = {1.0273e-4, 4.8171e-4, 1.0619e-3, 2.1457e-3, 3.9013e-3};
    static const double sh_inf[NPROBE] = {26.031, 22.417, 19.083, 15.949, 13.127};
    static const double dp_far[NPROBE] = {345, 300, 250, 195, 135};
    End *e = &P->e[s];
    double L = P->type == 0 ? P->q - P->p : 1.0;
    e->deep = deep;
    for (int i = 0; i < NPROBE; i++) {
        double u;
        if (e->inf) u = deep ? depth * tier[tr] * dp_far[i] : sh_inf[i];
        else if (!deep) u = -log(L * sh_fin[i]);
        else if (e->o == 0) u = depth * tier[tr] * dp_far[i];
        /* a nested integral over the same range must not use the same points */
        else u = -log(ldexp(ulp(e->o), 10 + 3 * i) * (depth < 1 ? 1.5 : 1));
        if (e->inf) {
            double um = far_floor(P);
            if (um > 0 && u < um + 3.3 * (NPROBE - 1 - i)) u = um + 3.3 * (NPROBE - 1 - i);
        }
        e->u[i] = u;
    }
    e->tcut = t_of_u(P, e->u[0]);
}

/* A thin layer at a finite end, such as in 1 + a exp(-a x), can lie between the end
   and all other points of the first batch. NCLOSE points look for it. */
static const double close_d[NCLOSE] = {2.3e-5, 1.1e-6, 2.0e-8};

/* the points of end s; they need a distance that is well above rounding. If the user
   asks for a light search, one point has to do. */
static int close_x(const Piece *P, int s, int nscan, double *x)
{
    const End *e = &P->e[s];
    if (e->inf || e->hard || P->type == 2) return 0;
    double L = P->type == 0 ? P->q - P->p : 1, sg = P->type == 0 ? (s ? -1 : 1) : P->type;
    int n = 0;
    for (int i = nscan < 100 ? 1 : 0; i < (nscan < 100 ? 2 : NCLOSE); i++)
        if (L * close_d[i] > 1e4 * ulp(e->o)) x[n++] = e->o + sg * L * close_d[i];
    return n;
}

static double probe_x(const Piece *P, int s, int i)
{
    const End *e = &P->e[s];
    double sg;
    if (P->type == 0) sg = s ? -1 : 1;
    else if (P->type == 2) sg = s ? 1 : -1;
    else sg = P->type;
    return e->inf ? (P->type == 2 ? 0 : P->p) + sg * exp(e->u[i])
                  : e->o + sg * exp(-e->u[i]);
}

/* least cost linear algebra: exact fit through three points */
static int solve3(double A[3][4])
{
    for (int i = 0; i < 3; i++) {
        int m = i;
        for (int r = i + 1; r < 3; r++) if (fabs(A[r][i]) > fabs(A[m][i])) m = r;
        if (fabs(A[m][i]) < 1e-300) return 0;
        if (m != i) for (int c = 0; c < 4; c++) { double z = A[i][c]; A[i][c] = A[m][c]; A[m][c] = z; }
        for (int r = 0; r < 3; r++) if (r != i) {
            double z = A[r][i] / A[i][i];
            for (int c = i; c < 4; c++) A[r][c] -= z * A[i][c];
        }
    }
    for (int i = 0; i < 3; i++) A[i][3] /= A[i][i];
    return 1;
}

static double model_h(const End *e, double u)
{
    if (e->model == 1) return e->sgn * exp(e->al - e->c * u - (e->q != 0 ? e->q * log(u) : 0));
    if (e->model == 2) { double d = exp(-u); return d * (e->a0 + d * (e->a1 + d * e->a2)); }
    return 0;
}

/* Choose a model for one end from its probe values. Returns 1 if satisfied,
   0 if the deep stage is needed. S is the size of the integral of |f|. */
static int fit_end(End *e, double S)
{
    double hm = 0; int bad = 0, pos = 0, neg = 0;
    e->model = 0; e->osc = 0; e->diverges = 0; e->miss = 0; e->tail = e->terr = 0;
    for (int i = 0; i < NPROBE; i++) {
        if (!R_FINITE(e->h[i])) { bad++; continue; }
        if (fabs(e->h[i]) > hm) hm = fabs(e->h[i]);
        if (e->h[i] > 0) pos++; else if (e->h[i] < 0) neg++;
    }
    if (bad) { e->model = -1; return e->deep; }
    if (!e->deep && e->hard) return 0;
    if (hm == 0 || (fabs(e->h[0]) * fabs(e->u[0]) < 1e-19 * S && fabs(e->h[1]) * fabs(e->u[1]) < 1e-19 * S))
        return 1;                                         /* nothing out there */

    if (e->deep && !e->inf && fabs(e->h[0]) * (fabs(e->u[0]) + 1) < 1e-15 * S) {
        e->terr = fabs(e->h[0]) * (fabs(e->u[0]) + 1);
        e->tiny = e->terr;
        return 1;
    }
    if (!e->inf) {                                        /* regular end?     */
        double y[NPROBE], ym = 0, A[3][4];
        for (int i = 0; i < NPROBE; i++) { y[i] = e->h[i] / e->dl[i]; if (fabs(y[i]) > ym) ym = fabs(y[i]); }
        double sc = e->dl[4], yi = max2(fabs(y[2]), max2(fabs(y[3]), fabs(y[4])));
        int flat = ym <= 10 * yi;        /* a regular integrand varies little */
        for (int r = 0; r < 3; r++) {
            double z = e->dl[2 * r] / sc;
            A[r][0] = 1; A[r][1] = z; A[r][2] = z * z; A[r][3] = y[2 * r];
        }
        if (!e->deep && e->hard) return 0;
        if (solve3(A)) {
            double m = 0;
            for (int i = 1; i < NPROBE; i += 2) {
                double z = e->dl[i] / sc, v = fabs(A[0][3] + z * (A[1][3] + z * A[2][3]) - y[i]);
                if (v > m) m = v;
            }
            if (!e->deep && flat && m <= 1e-3 * yi) {
                e->fb = 1; e->f0 = A[0][3]; e->f1 = A[1][3] / sc; e->f2 = A[2][3] / (sc * sc);
                e->fmiss = m; e->ftcut = e->tcut; e->fd = e->dl[0];
            }
            if (flat && m * e->dl[0] <= 3e-12 * S && m <= 1e-6 * yi) {
                e->model = 2;
                e->a0 = A[0][3]; e->a1 = A[1][3] / sc; e->a2 = A[2][3] / (sc * sc);
                e->miss = m;
                return 1;
            }
        }
    }
    if (e->deep && !e->inf) {      /* smooth very close to the end: innermost points */
        double y[NPROBE], A[3][4], sc = e->dl[2], z = e->dl[3] / sc, m;
        for (int i = 0; i < NPROBE; i++) y[i] = e->h[i] / e->dl[i];
        for (int r = 0; r < 3; r++) {
            double v = e->dl[r] / sc;
            A[r][0] = 1; A[r][1] = v; A[r][2] = v * v; A[r][3] = y[r];
        }
        if (solve3(A)) {
            m = fabs(A[0][3] + z * (A[1][3] + z * A[2][3]) - y[3]);
            if (m <= 1e-2 * fabs(y[0]) && fabs(y[2] - y[0]) < 0.1 * fabs(y[0])) {
                e->model = 2;
                e->a0 = A[0][3]; e->a1 = A[1][3] / sc; e->a2 = A[2][3] / (sc * sc);
                e->miss = m;
                return 1;
            }
        }
    }
    if ((pos && neg) || pos + neg < NPROBE) {
        if (!e->deep) return 0;
        e->model = -1; e->osc = 1;
        return 1;
    }
    {                                                      /* power and log    */
        double l[NPROBE], best = R_PosInf;
        int uselog = 1;
        for (int i = 0; i < NPROBE; i++) { l[i] = log(fabs(e->h[i])); if (e->u[i] < 1) uselog = 0; }
        e->sgn = pos ? 1 : -1;
        for (int v = 0; v <= uselog; v++) {                /* 0: q = 0, 1: full */
            double al, c, q = 0, m = 0;
            if (v == 0) {
                c = (l[4] - l[0]) / (e->u[0] - e->u[4]);
                al = l[0] + c * e->u[0];
            } else {
                double A[3][4];
                for (int r = 0; r < 3; r++) {
                    A[r][0] = 1; A[r][1] = -e->u[2 * r]; A[r][2] = -log(e->u[2 * r]); A[r][3] = l[2 * r];
                }
                if (!solve3(A)) continue;
                al = A[0][3]; c = A[1][3]; q = A[2][3];
                if (fabs(c) < 1e-9) c = 0;
            }
            for (int i = 0; i < NPROBE; i++) {
                double z = fabs(al - c * e->u[i] - (q != 0 ? q * log(e->u[i]) : 0) - l[i]);
                if (z > m) m = z;
            }
            if (m < 0.1 * best && !(best < 1e-11)) { best = m; e->al = al; e->c = c; e->q = q; }
        }
        e->miss = best;
        if (!e->deep && best > 1e-9) return 0;
        if (best > 0.05) { e->model = -1; e->osc = 1; return 1; }
        e->model = 1;
        double ctol = best > 1e-9 ? best / 10 : 1e-10;
        /* relative uncertainty of the exponent, and hence of the tail */
        double rc = e->c > 0 && e->q == 0 ? (best + 4 * DBL_EPSILON * fabs(l[0])) / (e->c * (e->u[0] - e->u[NPROBE - 1])) : 0;
        e->rc = rc;
        if (e->c < -ctol || (e->c <= ctol && e->q <= 1 + 1e-3)) {
            if (!e->deep) return 0;                        /* confirm deeper   */
            e->diverges = 1;
        } else if (!e->deep && rc > 1e-7) {
            /* almost a pole: nearly all of the value would come from the model and
               depend on tiny differences between the probes */
            return 0;
        } else if (e->deep && !e->inf && e->o != 0) {
            /* The distance from the end is known only to about one unit in the last
               place of the end point. Very close to the end a pole can then look
               barely integrable, with nearly all of the value coming from the
               part that is not sampled. An exponent that is clearly integrable
               farther out was accepted in the shallow stage. */
            double s1 = (l[1] - l[0]) / (e->u[0] - e->u[1]), s2 = (l[2] - l[1]) / (e->u[1] - e->u[2]);
            if (s1 <= 2 * ulp(e->o) / e->dl[0] + fabs(s1 - s2)) e->diverges = 2;
        }
    }
    return 1;
}

/* Model values g(jh), j = jc + 1, jc + 2, ..., until they are negligible */
static void extend(Piece *P, int s)
{
    End *e = &P->e[s];
    int jc = s ? P->jhi : -P->jlo, cap = 64;
    if (e->x && e->kx == P->k && e->jx == jc) return;
    e->kx = P->k; e->jx = jc; e->nx = 0;
    if (!e->x) e->x = (double *) R_alloc(1, sizeof(double));
    if (e->model < 1 || e->diverges) return;
    double *x = (double *) R_alloc(cap, sizeof(double)), a = 0, h = step2(P->k);
    double L = P->q - P->p;
    int n = 0, sh = TK - P->k;
    for (int j = jc + 1; n < 4000000; j++) {
        double t = j * h, g;
        long i = sh >= 0 ? (long) j << sh : TN + 1;
        if (t > 700) break;
        if (e->model == 2 && i <= TN) {
            double E = P->type == 0 ? tb_E[i] : 0, d = P->type == 0 ? L * E / (1 + E) : 1 / tb_ev[i];
            g = d * (e->a0 + d * (e->a1 + d * e->a2)) * tb_ch[i] * (P->type == 0 ? PI_ / (1 + E) : PI_2_);
        } else {
            double u, du;
            outer(P, s, t, &u, &du);
            g = model_h(e, u) * du;
        }
        if (n == cap) {
            double *z = (double *) R_alloc(4 * cap, sizeof(double));
            memcpy(z, x, n * sizeof(double)); x = z; cap *= 4;
        }
        x[n++] = g; a += fabs(g);
        if (fabs(g) * t < 1e-18 * a || g == 0) break;
    }
    e->x = x; e->nx = n;
}

/* Does the model agree with the values very close to the end? f * distance is
   about what the difference would add to the integral. */
static int close_agrees(const End *e, double S)
{
    if (e->model < 0) return 1;
    for (int i = 0; i < e->nclose; i++) {
        double v = fabs(e->ch[i] - (e->model ? model_h(e, e->cu[i]) : 0));
        if (!(v <= CLOSETOL * S)) return 0;
    }
    return 1;
}

/* Does the model of a shallow end agree with the grid values next to the cut? */
static int agrees(const Piece *P, int s)
{
    const End *e = &P->e[s];
    if (e->model < 1) return 1;
    double h = step2(P->k), umin = e->u[NPROBE - 1];
    int jc = s ? P->jhi : -P->jlo;
    for (int j = jc; j > 0; j--) {
        double u, du;
        outer(P, s, j * h, &u, &du);
        if (u < umin) break;
        double g = P->g[(s ? j : -j) - P->jlo], v = model_h(e, u) * du;
        if (!(fabs(g - v) <= 1e-4 * fabs(v) + 1e-13 * P->S)) return 0;
    }
    return 1;
}

static int jmax(const Piece *P, int s, int k) { return (int) floor(P->e[s].tcut * pow2(k) + 1e-9); }

/* value f(x) at a node -> weighted value; corrects for the rounding of x next
   to a non-zero finite end where the integrand behaves like a power */
static double weigh(const Piece *P, double t, double x, double y)
{
    double xx, w, d; int s;
    node(P, t, &xx, &w, &d, &s);
    const End *e = &P->e[s];
    if (!e->inf && e->o != 0 && e->model == 1 && d < 1e12 * ulp(e->o)) {
        double dd = fabs(x - e->o);
        if (dd > 0) {
            double u = -log(d);
            y *= exp((1 - e->c - (e->q != 0 ? e->q / u : 0)) * log(dd / d));
        }
    }
    return y * w;
}

/* ------------------------------------------------- trapezoidal sums by level */
/* From g at level k over [jlo, jhi], compute T, S and, for the levels below,
   the differences and residual sums. */
static const double IW[4] = {1225. / 2048, -245. / 2048, 49. / 2048, -5. / 2048};

static inline double gat(const Piece *P, int j)          /* value at index j, level k */
{
    if (j >= P->jlo && j <= P->jhi) return P->g[j - P->jlo];
    const End *e = &P->e[j >= 0];
    int i = abs(j) - e->jx - 1;
    return i >= 0 && i < e->nx ? e->x[i] : 0;
}

static double trap(Piece *P, int step, double *S)
{
    double sum = 0, as = 0, comp = 0;
    int j0 = P->jlo;
    while (j0 % step) j0++;
    for (int j = j0; j <= P->jhi; j += step) {          /* compensated sum    */
        double v = P->g[j - P->jlo], y = v - comp, z = sum + y;
        comp = (z - sum) - y; sum = z; as += fabs(v);
    }
    for (int s = 0; s < 2; s++) {
        const End *e = &P->e[s];
        double a = 0;
        int i = 0;
        while ((e->jx + 1 + i) % step) i++;
        for (; i < e->nx; i += step) { a += e->x[i]; as += fabs(e->x[i]); }
        sum += a;
    }
    double h = step * step2(P->k);
    *S = as * h;
    return sum * h;
}

/* Residuals of the midpoints (odd multiples of step) interpolated from the even
   multiples; v points to index jlo of an array with PAD values on each side. */
#define PAD (2 * NHI)
static double residuals(Piece *P, const double *v, int step, int keep)
{
    double R = 0, RH = 0;
    int j0 = P->jlo;
    while (j0 % step || !((j0 / step) & 1)) j0++;
    int n = j0 <= P->jhi ? (P->jhi - j0) / (2 * step) + 1 : 0;
    if (keep) { P->r = (double *) R_alloc(n + 1, sizeof(double)); P->nr = n; P->r0 = j0; }
    const double *c = v + (j0 - P->jlo);
    for (int i = 0; i < n; i++, c += 2 * step) {
        double z = *c - IW[0] * (c[-step] + c[step]) - IW[1] * (c[-3 * step] + c[3 * step])
                   - IW[2] * (c[-5 * step] + c[5 * step]) - IW[3] * (c[-7 * step] + c[7 * step]);
        z = fabs(z);
        R += z;
        if (keep) {
            double y = *c;
            P->r[i] = z;
            for (int m = 0; m < NHI; m++) y -= IWH[m] * (c[-(2 * m + 1)] + c[2 * m + 1]);
            RH += fabs(y);
        }
    }
    double h = step * step2(P->k);
    if (keep) P->RH = RH * h;
    return R * h;
}

/* values of g with PAD extra (model) values on each side */
static double *padded(const Piece *P)
{
    int n = P->jhi - P->jlo + 1;
    double *v = (double *) R_alloc(n + 2 * PAD, sizeof(double));
    memcpy(v + PAD, P->g, n * sizeof(double));
    for (int i = 0; i < PAD; i++) {
        v[i] = gat(P, P->jlo - PAD + i);
        v[PAD + n + i] = gat(P, P->jhi + 1 + i);
    }
    return v + PAD;
}

/* ------------------------------------------- samples handed to sub-pieces -- */
/* all known samples of P as (x, f), sorted by x */
static void collect(Piece *P)
{
    int n = P->jhi - P->jlo + 1, m = 0;
    if (P->nk && P->xs == NULL) { P->xs = P->kx; P->fs = P->kf; P->ns = P->nk; }
    if (n > 1500 || !P->g) n = 0;
    double *x = (double *) R_alloc(n + P->ns + 1, sizeof(double)),
           *f = (double *) R_alloc(n + P->ns + 1, sizeof(double)), h = step2(P->k);
    int i = 0, a = 0, dir = P->type == -1 ? -1 : 1, ns = P->xs ? P->ns : 0;
    /* both lists increase in t, i.e. in dir * x */
    int inh = P->xs == P->kx && P->xs != NULL && dir < 0;      /* sorted by x */
    while (i < n || a < ns) {
        double xg = R_PosInf, w = 1, d; int s;
        if (i < n) { node(P, (P->jlo + i) * h, &xg, &w, &d, &s); }
        int ia = inh ? ns - 1 - a : a;
        if (a >= ns || (i < n && dir * xg <= dir * P->xs[ia])) { x[m] = xg; f[m] = P->g[i] / w; i++; }
        else { x[m] = P->xs[ia]; f[m] = P->fs[ia]; a++; }
        if (R_FINITE(f[m])) m++;
    }
    if (dir < 0) for (int l = 0, r = m - 1; l < r; l++, r--) {
        double z = x[l]; x[l] = x[r]; x[r] = z; z = f[l]; f[l] = f[r]; f[r] = z;
    }
    P->kx = x; P->kf = f; P->nk = m;
}

/* turn inherited samples into scan points of this piece */
static void inherit(Piece *P)
{
    double h = step2(P->k), t0 = P->jlo * h, t1 = P->jhi * h;
    P->ts = (double *) R_alloc(P->nk, sizeof(double));
    P->gs = (double *) R_alloc(P->nk, sizeof(double));
    P->ns = 0;
    if (P->kt) {
        for (int m = 0; m < P->nk; m++) if (P->kt[m] > t0 && P->kt[m] < t1) {
            P->ts[P->ns] = P->kt[m]; P->gs[P->ns++] = P->kf[m] * P->kw[m];
        }
        return;
    }
    for (int m0 = 0; m0 < P->nk; m0++) {
        int m = P->type == -1 ? P->nk - 1 - m0 : m0;
        double x = P->kx[m], sh, w, dl = x - P->p, dr = P->q - x;
        if (P->type == 0) {
            if (dl <= 0 || dr <= 0) continue;
            sh = log(dl / dr) / PI_; w = dl * dr / (P->q - P->p) * PI_;
        } else {
            dl *= P->type;
            if (dl <= 0) continue;
            sh = log(dl) / PI_2_; w = dl * PI_2_;
        }
        double t = asinh(sh);
        if (t <= t0 || t >= t1) continue;
        P->ts[P->ns] = t; P->gs[P->ns++] = P->kf[m] * w * sqrt(1 + sh * sh);
    }
}

/* ---------------------------------------------------------- pieces: set up -- */
static void init_piece(Piece *P, int type, double p, double q, int depth)
{
    memset(P, 0, sizeof(Piece));
    P->type = type; P->p = p; P->q = q; P->depth = depth;
    if (type == 0) { P->e[0].o = p; P->e[1].o = q; }
    else if (type == 2) { P->e[0].inf = P->e[1].inf = 1; }
    else { P->e[0].o = p; P->e[1].inf = 1; }
    P->k = KSTART;
}

/* For an inner integral of safequad2d() the variable is y, and x is fixed. */
static void nonfinite(const Batch *B, double x)
{
    if (B->two)
        error("non-finite function value at x = %.15g, y = %.15g", B->x0, x);
    error("non-finite function value at x = %.15g", x);
}

/* Zoom requests around the largest residuals. Returns the number requested, 0
   if the residual is spread out. */
static int request_zooms(Piece *P)
{
    int n = P->nr, idx[MAXCAND], m = 0;
    double *r = P->r, tot = 0, got = 0, h = step2(P->k), rm = 0;
    for (int i = 0; i < n; i++) { tot += r[i]; if (r[i] > rm) rm = r[i]; }
    if (tot <= 0 || P->R1 < P->R2 / 7) return 0;            /* improving fast   */
    int nn = 0;                                /* points that carry weight    */
    double gm = 0;
    for (int j = 0; j <= P->jhi - P->jlo; j++) if (fabs(P->g[j]) > gm) gm = fabs(P->g[j]);
    for (int i = 0; i < n; i++) if (fabs(P->g[P->r0 + 2 * i - P->jlo]) > 1e-6 * gm) nn++;
    for (;;) {
        int b = -1;
        for (int i = 0; i < n; i++) {
            if (r[i] < 0.05 * rm) continue;
            int near = 0;
            for (int c = 0; c < m; c++) if (abs(i - idx[c]) <= 3) near = 1;
            if (!near && (b < 0 || r[i] > r[b])) b = i;
        }
        if (b < 0) break;
        if (m == MAXCAND) return 0;
        idx[m++] = b;
    }
    char *in = (char *) R_alloc(n, 1);
    memset(in, 0, n);
    for (int c = 0; c < m; c++)
        for (int i = idx[c] - 3; i <= idx[c] + 3; i++)
            if (i >= 0 && i < n && !in[i]) { in[i] = 1; got += r[i]; }
    if (got < 0.8 * tot || (m > 1 && 7 * m > 0.35 * nn)) return 0;
    P->zl = (double *) R_alloc(m, sizeof(double));
    P->zr = (double *) R_alloc(m, sizeof(double));
    P->nz = m;
    for (int c = 0; c < m; c++) {
        double t = (P->r0 + 2 * idx[c]) * h;
        P->zl[c] = t - 1.6 * h; P->zr[c] = t + 1.6 * h;
    }
    return m;
}

/* After apparent convergence: do scan points or grid points stick out? */
static int check_peaks(Piece *P)
{
    double h = step2(P->k), gm = 0, bl[MAXCAND], br[MAXCAND], bv[MAXCAND];
    const double *pd = padded(P) - P->jlo, hi = pow2(P->k);     /* pd[j]: value j  */
    int m = 0;
    for (int j = P->jlo; j <= P->jhi; j++) if (fabs(pd[j]) > gm) gm = fabs(pd[j]);
#define ADD(L_, R_, V_) do { \
        int at_ = m; \
        if (m == MAXCAND) { at_ = 0; for (int z_ = 1; z_ < m; z_++) if (bv[z_] < bv[at_]) at_ = z_; \
                            if (bv[at_] >= (V_)) break; } else m++; \
        bl[at_] = (L_); br[at_] = (R_); bv[at_] = (V_); } while (0)
    for (int j = P->jlo; j <= P->jhi; j++) {
        double v = fabs(pd[j]);
        if (v > 0 && v > 10 * max2(fabs(pd[j - 1]), fabs(pd[j + 1])) &&
            v > 10 * max2(max2(fabs(pd[j - 2]), fabs(pd[j - 3])), max2(fabs(pd[j + 2]), fabs(pd[j + 3]))))
            ADD((j - 1) * h, (j + 1) * h, v);
    }
    for (int i = 0; i < P->ns; i++) {
        double t = P->ts[i], v = fabs(P->gs[i]);
        int j = (int) floor(t * hi);
        if (!R_FINITE(P->gs[i])) continue;
        /* outer part of a finite end that was dropped as negligible */
        if ((j < P->jlo && !P->e[0].inf) || (j >= P->jhi && !P->e[1].inf)) if (v < 1e-18 * gm) continue;
        double far[6];
        const double *c = pd + j;                   /* c[-2], ..., c[3]        */
        if (j - 2 < P->jlo - PAD || j + 3 > P->jhi + PAD) {
            for (int k = 0; k < 6; k++) far[k] = gat(P, j - 2 + k);
            c = far + 2;
        }
        double a = c[0], b = c[1], z = t * hi - j;
        double nb = max2(fabs(a), fabs(b));
        double in = -z * (z - 1) * (z - 2) / 6 * c[-1] + (z + 1) * (z - 1) * (z - 2) / 2 * a
                    - (z + 1) * z * (z - 2) / 2 * b + (z + 1) * z * (z - 1) / 6 * c[2];
        double tl = t - h, tr = t + h;
        if (i > 0 && P->ts[i - 1] > tl) tl = P->ts[i - 1];
        if (i + 1 < P->ns && P->ts[i + 1] < tr) tr = P->ts[i + 1];
        double nb2 = max2(nb, max2(max2(fabs(c[-1]), fabs(c[-2])), max2(fabs(c[2]), fabs(c[3]))));
        if (v > 1.5 * nb2 && v > 0) ADD(tl, tr, v);
        else if (fabs(P->gs[i] - in) > 0.05 * max2(v, nb) && fabs(P->gs[i] - in) > 1e-3 * gm)
            ADD(tl, tr, fabs(P->gs[i] - in));
    }
#undef ADD
    if (!m) return 0;
    P->zl = (double *) R_alloc(m, sizeof(double));
    P->zr = (double *) R_alloc(m, sizeof(double));
    memcpy(P->zl, bl, m * sizeof(double)); memcpy(P->zr, br, m * sizeof(double));
    P->nz = m;
    return m;
}

typedef struct { int piece; double l, r, M, c, S, xk, fk; int alarm, state; /* 0 active 1 found 2 none */ } Cand;

/* largest known |f| for t in (tl, tr) */
static void known_peak(const Piece *P, double tl, double tr, Cand *C)
{
    double h = step2(P->k), x, w, d; int s;
    C->fk = 0; C->xk = 0;
    for (int j = (int) ceil(tl / h); j * h <= tr; j++) if (j >= P->jlo && j <= P->jhi) {
        node(P, j * h, &x, &w, &d, &s);
        double f = fabs(P->g[j - P->jlo] / w);
        if (f > C->fk) { C->fk = f; C->xk = x; }
    }
    for (int i = 0; i < P->ns; i++) if (P->ts[i] >= tl && P->ts[i] <= tr && P->xs && P->nnew) {
        double f = fabs(P->fs[i]);
        if (f > C->fk) { C->fk = f; C->xk = P->xs[i]; }
    }
}

static void zoom(Batch *B, Cand *C, int nc)
{
    for (int round = 0; round < MAXROUND; round++) {
        int act = 0;
        B->n = 0;
        for (int i = 0; i < nc; i++) if (!C[i].state) {
            act++;
            double w = C[i].r - C[i].l;
            for (int j = 0; j < NZOOM; j++) push(B, j == NZOOM - 1 ? C[i].r : C[i].l + w * j / (NZOOM - 1));
        }
        if (!act) return;
        run(B);
        int off = 0;
        for (int i = 0; i < nc; i++) if (!C[i].state) {
            double *x = B->x + off, *y = B->y + off, M = -1, fm = 0;
            int m = 1, nf = -1;
            off += NZOOM;
            for (int j = 0; j < NZOOM; j++) { if (!R_FINITE(y[j])) nf = j; else if (fabs(y[j]) > fm) fm = fabs(y[j]); }
            if (nf >= 0) { C[i].c = x[nf]; C[i].state = 1; continue; }
            for (int j = 1; j < NZOOM - 1; j++) {
                double v = fabs((y[j - 1] - y[j]) - (y[j] - y[j + 1]));
                if (v > M) { M = v; m = j; }
            }
            double w = C[i].r - C[i].l, z = (NZOOM - 1) / 2.0;
            if (round == 0 && fm < 0.5 * C[i].fk) {         /* a known peak was missed */
                C[i].c = C[i].xk; C[i].state = 1; continue;
            }
            C[i].c = x[m];
            if (M <= 64 * DBL_EPSILON * fm) { C[i].state = round >= 1 ? 1 : 2; continue; }
            if (round > 0 && M < C[i].M / pow(z, 1.85)) {
                /* smooth at this scale: split only if the feature is narrow or
                   if the rule had missed it */
                C[i].state = round >= 2 || C[i].alarm ? 1 : 2;
                continue;
            }
            if (M * w < 1e-17 * C[i].S || w <= 4 * ulp(x[m]) || w < 1e-290) { C[i].state = 1; continue; }
            C[i].M = M;
            C[i].l = x[m - 1]; C[i].r = x[m + 1];
        }
    }
    for (int i = 0; i < nc; i++) if (!C[i].state) C[i].state = 1;
}

static int cmpd(const void *a, const void *b)
{
    double x = *(const double *) a, y = *(const double *) b;
    return (x > y) - (x < y);
}

/* Error caused by rounding the nodes: f is evaluated at a point that is off by
   up to half a unit in the last place. Matters for steep integrands. */
static double rounding(const Piece *P)
{
    double ss = 0, sc = P->S > 0 ? 1 / max2(P->S, TINY) : 1, h = step2(P->k), px = 0, pf = 0, pw = 0, gm = 0;
    int n = P->jhi - P->jlo + 1, stride = n > 300 ? n / 240 + 1 : 1;
    for (int i = 0; i < n; i++) if (fabs(P->g[i]) > gm) gm = fabs(P->g[i]);
    for (int i = 0; i < n; i++) if (i % (stride * 8) < 2 || stride == 1) {
        if (stride > 1 && i % (stride * 8) == 0) pw = 0;    /* a new pair    */
        if (fabs(P->g[i]) < 1e-6 * gm) { pw = 0; continue; }
        double x, w, d; int s;
        node(P, (P->jlo + i) * h, &x, &w, &d, &s);
        const End *en = &P->e[s];
        if (!en->inf && en->o != 0 && en->model == 1 && d < 1e12 * ulp(en->o)) { pw = 0; continue; }
        double f = P->g[i] / w;                       /* (corrected in weigh()) */
        if (pw > 0 && x != px) {
            double e = (f - pf) * sc / (x - px) * ulp(x) * w;
            ss += e * e * (stride == 1 ? 1 : 8 * stride);
        }
        px = x; pf = f; pw = w;
    }
    return h * sqrt(ss) / sc;
}

/* assess a piece after its values at level k are complete */
static void assess(Piece *P, double tol)
{
    double S, s1, h = step2(P->k);
    extend(P, 0); extend(P, 1);
    S = P->S;
    double T1 = trap(P, 2, &s1), T2 = trap(P, 4, &s1);
    P->d1 = fabs(P->T - T1); P->d2 = fabs(T1 - T2);
    const double *v = padded(P);
    P->R2 = P->kr == P->k - 1 && P->kr ? P->R1 : residuals(P, v, 2, 0);
    P->R1 = residuals(P, v, 1, 1);
    P->kr = P->k;
    double terr = 0;
    for (int s = 0; s < 2; s++) {
        End *e = &P->e[s];
        double a = 0, b = 0;
        for (int i = 0; i < e->nx; i++) { a += e->x[i]; b += fabs(e->x[i]); }
        e->tail = a * h;
        e->terr = e->tiny;
        if (e->model == 1) e->terr = (30 * e->miss + 64 * DBL_EPSILON + 6 * e->rc) * b * h;
        else if (e->model == 2) {
            e->terr = 3 * e->miss * exp(-e->u[0]);
            /* a jump is located to within one unit in the last place */
            if (e->hard) e->terr += 2 * ulp(e->o) * fabs(e->a0);
        }
        else if (e->osc) e->terr = fabs(e->h[0]) + fabs(e->h[1]);
        terr += e->terr;
    }
    double est = P->d1 < P->d2 ? P->d1 * (P->d1 / P->d2) : P->d1;
    /* two step sizes can agree by chance; the residuals show that */
    if (S > 0) est = max2(est, P->d1 * min2(1, 10 * P->R1 / S));
    /* a small kink can hide behind small residuals: interpolation of higher
       order helps for a smooth function, but not at a kink. In tests RH / R1
       was above 0.3 for 99% of the integrands with a kink and typically below
       0.1 for resolved smooth ones. */
    if (P->R1 > 0) {
        double z = min2(1, P->RH / (0.6 * P->R1));
        z *= z;
        /* at a kink d1 and d2 are of the size of R1 and R2; the chance that both
           are much smaller is about the product c of the ratios */
        double rh = P->RH > 0 ? P->RH : 1e-300;
        double c = min2(1, 10 * P->d1 / rh) * min2(1, 10 * P->d2 / (rh * max2(1, P->R2 / P->R1)));
        est = max2(est, P->RH * z * z * (c < 1e-6 ? sqrt(sqrt(c)) : 1));
    }
    double ro = 6 * DBL_EPSILON * S;
    P->err = est + ro + terr;
    double tl = max2(tol, ro);
    /* halving the step reduces the residual sum by 2 for a jump, 4 for a kink
       and 256 for a resolved smooth function */
    int smooth = P->R1 <= P->R2 / 12 || P->R1 <= tl || (P->R1 <= P->R2 / 7 && P->d1 <= 1e-3 * tl);
    if (est <= tl && smooth) {
        P->status = 1;
        P->err += rounding(P);
        return;
    }
    P->err = max2(P->d1, P->R1) + ro + terr;
    if (P->R1 < 1e-4 * S && P->R1 > 0.35 * P->R2) P->nnoise++; else P->nnoise = 0;
}

/* ------------------------------------------------- Clenshaw-Curtis first stage */
/* On a finite range the points of the peak search are Chebyshev points, so that
   the search also gives the integral if the integrand is smooth. The points are
   stretched by x = asin(al y) / asin(al) (Kosloff and Tal-Ezer, 1993), which
   makes their spacing almost uniform. The rules for N, 2N, 4N, ... are nested.
   Interior points only (Fejer's second rule), so that the ends of the
   range are never evaluated. */
#define CCMAX  1176                      /* largest N of the first level       */
#define CCMMAX (4 * CCMAX)               /* largest number of intervals        */
#define CCLEV  5                         /* at most N, 2N, ..., 16N            */
#define CCSAME 3                         /* levels tried if all values agree   */
#define CCBAND 12                        /* number of coefficients inspected   */
#define CCMARG 2.5                       /* safety factor of the estimate      */
#define CCSAFE 0.1                       /* extra caution, algebraic decay     */
/* Tables for one value of N. The integrand may call safequad1d() itself, so a table
   is never changed once it is in use, except for adding weights of higher levels.
   The first CCSLOT values of N are kept; others are computed for one call. */
#define CCSLOT 4
typedef struct {
    int N, M, lev, have;
    double *fr, *sn, *dx, *t, *tw, *w, *wh;
    /* first level only: sines of the inspected coefficients, weights that give
       the value at the points very close to an end, factors for rounding errors */
    double *bs, *cl, *rd;
} Cheb;
static Cheb cc_slot[CCSLOT];
static int  cc_used = 0;

static double *cc_weights(const Cheb *K, int lev) { return K->w + ((1 << lev) - 1) * K->N + lev; }

static void cc_fill(const Cheb *K, int n, double *w)
{
    int st = K->M / n;
    for (int j = 1; j <= n / 2; j++) {
        double s = 0;
        for (int k = 1, i = j, m = 2 * n; k < n; k += 2) {
            s += K->sn[i * st] / k;
            i += 2 * j; if (i >= m) i -= m;
        }
        w[j] = w[n - j] = 2.0 / n * K->sn[j * st] * K->dx[j * st] * s;
    }
}

static void cc_extend(Cheb *K, int lev)
{
    for (; K->have <= lev; K->have++) cc_fill(K, K->N << K->have, cc_weights(K, K->have));
}

/* The value at distance d (relative to the range) from an end is the sum of v[j]
   times the value at point j: barycentric formula */
static void close_weights(const Cheb *K, int n, double d, double *v)
{
    int st = K->M / n;
    double al = 1 / cosh(40.0 / K->N), z = sin(asin(al) * (1 - 2 * d)) / al, b = 0;
    for (int j = 1; j < n; j++) {
        double si = K->sn[j * st], co = K->sn[j * st + K->M / 2];
        v[j] = (j & 1 ? -1 : 1) * si * si / (z - co);
        b += v[j];
    }
    for (int j = 1; j < n; j++) v[j] /= b;
}

static Cheb *get_cheb(int N)
{
    for (int i = 0; i < cc_used; i++) if (cc_slot[i].N == N) return &cc_slot[i];
    Cheb k, *K = &k;
    memset(K, 0, sizeof k);
    K->N = N; K->lev = 1;
    while (K->lev < CCLEV && (N << K->lev) <= CCMMAX) K->lev++;
    int M = K->M = N << (K->lev - 1), n1 = M + 1, keep = 0;
    int nb = N / 8 < CCBAND ? N / 8 : CCBAND, h = N / 2;
    int nn = 6 * n1 + 2 * M + K->lev + h + 1 + 5 * nb * h + (NCLOSE + 1) * (N + 1);
    double *z = NULL;
    if (cc_used < CCSLOT) { z = (double *) malloc(nn * sizeof(double)); keep = z != NULL; }
    if (!z) z = (double *) R_alloc(nn, sizeof(double));
    K->fr = z; K->dx = z + n1; K->t = z + 2 * n1; K->tw = z + 3 * n1; K->sn = z + 4 * n1;
    K->wh = K->sn + 2 * n1; K->w = K->wh + h + 1;
    K->bs = K->w + 2 * M + K->lev; K->cl = K->bs + 5 * nb * h; K->rd = K->cl + NCLOSE * (N + 1);
    double al = 1 / cosh(40.0 / N);             /* keeps the full accuracy at N */
    long double as = asinl((long double) al);
    for (int j = 0; j <= 2 * M; j++) K->sn[j] = sin(PI_ * j / M);
    for (int j = 0; j <= M / 2; j++) {
        long double y = al * cosl(3.14159265358979323846264338L * j / M);
        K->fr[j] = (double) (0.5L * (1 - asinl(y) / as));
        K->fr[M - j] = (double) (0.5L * (1 + asinl(y) / as));
        if (j) {                                /* position for the DE rule    */
            double sh = log(K->fr[j] / K->fr[M - j]) / PI_;
            K->t[j] = asinh(sh); K->t[M - j] = -K->t[j];
            K->tw[j] = K->tw[M - j] = K->fr[j] * K->fr[M - j] * PI_ * sqrt(1 + sh * sh);
        }
        K->dx[j] = K->dx[M - j] = (double) (al / (as * sqrtl(1 - y * y)));
    }
    cc_fill(K, h, K->wh);
    cc_extend(K, 0);
    int st = M / N;
    const int last[5] = {N / 8, N / 4, N / 2, 3 * N / 4, N - 1};
    for (int b = 0, i = 0; b < 5; b++) for (int k = last[b] - nb + 1; k <= last[b]; k++)
        for (int j = 1; j <= h; j++) K->bs[i++] = K->sn[(int) (((long) k * j * st) % (2 * M))];
    for (int i = 0; i < NCLOSE; i++) close_weights(K, N, close_d[i], K->cl + i * (N + 1));
    const double *w = cc_weights(K, 0);
    for (int j = 2; j < N; j++) K->rd[j] = DBL_EPSILON * w[j] / (K->fr[j * st] - K->fr[(j - 1) * st]);
    Cheb *res = keep ? &cc_slot[cc_used++] : (Cheb *) R_alloc(1, sizeof(Cheb));
    *res = k;
    return res;
}

/* Values prepared for the coefficients: sums (e) and differences (o) of the two
   halves of the range */
static void cc_fold(const Cheb *K, const double *y, int n, double *e, double *o)
{
    int st = K->M / n;
    for (int j = 1; j <= n / 2; j++) {
        double c = K->sn[j * st] * K->dx[j * st];
        e[j] = c * (y[j] + y[n - j]); o[j] = c * (y[j] - y[n - j]);
    }
    e[n / 2] *= 0.5; o[n / 2] = 0;
}

/* largest of the (up to CCBAND) sine coefficients that end with number k1, of
   g(cos th) sin th */
static double cc_band(const Cheb *K, const double *e, const double *o, int n, int which)
{
    double mx = 0;
    int st = K->M / n, nb = n / 8 < CCBAND ? n / 8 : CCBAND, m = 2 * K->M, h = n / 2;
    int k1 = which == 0 ? n / 8 : which == 1 ? n / 4 : which == 2 ? n / 2 : which == 3 ? 3 * n / 4 : n - 1;
    const double *t = n == K->N ? K->bs + which * nb * h : NULL;
    for (int k = k1 - nb + 1; k <= k1; k++) {
        const double *v = (k % 2 ? e : o) + 1;
        double s = 0;
        if (t) {
            double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
            int j = 0;
            for (; j + 3 < h; j += 4) {
                s0 += v[j] * t[j]; s1 += v[j + 1] * t[j + 1];
                s2 += v[j + 2] * t[j + 2]; s3 += v[j + 3] * t[j + 3];
            }
            for (; j < h; j++) s0 += v[j] * t[j];
            s = (s0 + s1) + (s2 + s3);
            t += h;
        } else for (int j = 0, i = k * st, d = k * st; j < h; j++) {
            s += v[j] * K->sn[i];
            i += d; if (i >= m) i -= m;
        }
        if (fabs(s) > mx) mx = fabs(s);
    }
    return 2 * mx / n;
}

/* Do the values very close to the ends fit the polynomial through the others? It is
   evaluated by the barycentric formula. */
static int close_fits(const Cheb *K, const double *y, int n, const Piece *P,
                      const double *xc, const double *yc, int nc, double tl)
{
    double L = P->q - P->p, *u = NULL;
    for (int i = 0; i < nc; i++) {
        if (!R_FINITE(yc[i])) return 0;
        double d0 = xc[i] - P->p, d1 = P->q - xc[i], d = min2(d0, d1), a = 0;
        const double *v = NULL;
        if (n == K->N) {
            int m = 0;
            while (m < NCLOSE - 1 && d < 0.5 * close_d[m] * L) m++;
            v = K->cl + m * (n + 1);
        } else {
            if (!u) u = (double *) R_alloc(n + 1, sizeof(double));
            close_weights(K, n, d / L, u);
            v = u;
        }
        if (d0 < d1) for (int j = 1; j < n; j++) a += v[j] * y[j];
        else for (int j = 1; j < n; j++) a += v[j] * y[n - j];
        if (!(fabs(yc[i] - a) * d <= 3 * tl)) return 0;
    }
    return 1;
}

/* Returns 1 if the integral over the piece P was obtained. Otherwise the values
   are kept as samples of P, and the double-exponential rule takes over. */
static int clenshaw(Batch *B, Piece *P, int nscan, double rtol, double atol)
{
    int N = 4 * (int) (0.2875 * nscan), ok = 0, lev, n = 0;
    if (N < 32) N = 32;
    if (N > CCMAX) N = CCMAX;
    double L = P->q - P->p, *y = NULL, xc[2 * NCLOSE], yc[2 * NCLOSE];
    int nc0 = close_x(P, 0, nscan, xc), nc = nc0 + close_x(P, 1, nscan, xc + nc0);
    Cheb *K = get_cheb(N);
    for (lev = 0; lev < K->lev; lev++) {
        cc_extend(K, lev);
        n = N << lev;
        int st = K->M / n, by = lev ? 2 : 1, bad = 0, same = 1;
        B->n = 0;
        need(B, n + nc);
        for (int j = 1; j < n; j += by) {
            double fr = K->fr[j * st];
            push(B, fr <= 0.5 ? P->p + fr * L : P->q - K->fr[(n - j) * st] * L);
        }
        if (!lev) for (int j = 0; j < nc; j++) push(B, xc[j]);
        run(B);
        if (!lev) for (int j = 0; j < nc; j++) yc[j] = B->y[n - 1 + j];
        double *z = (double *) R_alloc(n + 1, sizeof(double));
        z[0] = z[n] = 0;
        for (int j = 1, i = 0; j < n; j += by) z[j] = B->y[i++];
        if (lev) for (int j = 2; j < n; j += 2) z[j] = y[j / 2];
        y = z;
        for (int j = 1; j < n; j++) {
            if (!R_FINITE(y[j])) bad = 1;
            if (y[j] != y[1]) same = 0;
        }
        if (bad) break;
        for (int j = 0; j < nc; j++) if (yc[j] != y[1]) same = 0;
        /* identical values: constant, or everything of interest was missed */
        if (same && lev < CCSAME - 1) continue;
        const double *w = cc_weights(K, lev);
        double T = 0, S = 0, T2 = 0;            /* T2: every second point     */
        for (int j = 1; j < n; j++) { double v = w[j] * y[j]; T += v; S += fabs(v); }
        w = lev ? cc_weights(K, lev - 1) : K->wh;
        for (int j = 1; j < n / 2; j++) T2 += w[j] * y[2 * j];
        w = cc_weights(K, lev);
        T *= L; S *= L; T2 *= L;
        if (!R_FINITE(S)) break;
        double ro = 6 * DBL_EPSILON * S, tl = max2(max2(atol, rtol * fabs(T)), ro);
        /* Size of the coefficients around n/8, n/4, n/2, 3n/4 and n. The last two
           say little on their own: mode n - m is computed as b(n-m) - b(n+m),
           which nearly cancels if the b's decrease slowly. */
        double H = 0.5 * L, fl = 0.01 * ro, *ev = (double *) R_alloc(n + 2, sizeof(double)), *od = ev + n / 2 + 1;
        cc_fold(K, y, n, ev, od);
        double D = max2(H * cc_band(K, ev, od, n, 3), fl), Z = max2(H * cc_band(K, ev, od, n, 4), fl);
        int resolved = D <= ro && Z <= ro;
        double O = 1, A = 1, C = 1;
        if (!resolved) {
            O = max2(H * cc_band(K, ev, od, n, 0), fl); A = max2(H * cc_band(K, ev, od, n, 1), fl);
            C = max2(H * cc_band(K, ev, od, n, 2), fl);
        }
        double r = min2(1, D / C), lr = -log(r), lo = log(O / A), la = log(A / C);
        /* Per doubling of the index the decrease is constant if the decay is
           algebraic, and grows by a factor of 2 if it is exponential. */
        int algebraic = !resolved && C > 10 * ro && lo > 0.2 && la < 1.5 * lo;
#ifdef QC_TRACE
        Rprintf("cc n=%d T=%.17g O %.2g A %.2g C %.2g D %.2g Z %.2g ro %.2g dT %.2g alg %d res %d\n", n, T, O, A, C, D, Z, ro, fabs(T - T2), algebraic, resolved);
#endif
        /* a decay that slows down points to an algebraic remainder */
        int slows = !resolved && !algebraic && (lr < 0.7 * la || log(D / Z) < 0.5 * lr);
        double est;
        if (resolved) est = max2(D, Z) * 4 / n;
        else if (algebraic) {
            /* order p from C to D; the neglected coefficients add up to about
               2 / (p - 1) times the one at n if they have the same sign */
            double p = 2.47 * lr;
            est = 4 * D * exp(-0.288 * p) / max2(0.5, p - 1);
        }
        else if (slows) est = max2(Z, 0.5 * D);
        else {
            /* sum of a geometric series, b(n) / (2 lr), and a safety factor */
            double c = max2(10 * r, lr > 0.5 ? 0.5 / lr : 1);
            est = CCMARG * max2(Z, D * r) * min2(1, max2(4.0 / n, c));
        }
        /* order 2 at least: halving n increases the error by a factor of 4 */
        if (algebraic || slows) est = max2(est, fabs(T - T2) / 3);
        if (est <= (algebraic || slows ? CCSAFE * tl : tl) && (resolved || Z <= tl)) {
            double ss = 0;                      /* rounding of the points     */
            if (n == K->N) for (int j = 2; j < n && S > 0; j++) {
                double e = (y[j] - y[j - 1]) / S * (P->p + K->fr[j * st] * L) * K->rd[j];
                ss += e * e;
            } else for (int j = 2; j < n; j++) {
                double xa = P->p + K->fr[(j - 1) * st] * L, xb = P->p + K->fr[j * st] * L;
                if (xb > xa && S > 0) {
                    double e = (y[j] - y[j - 1]) / S / (xb - xa) * ulp(xb) * w[j] * L;
                    ss += e * e;
                }
            }
            if (!close_fits(K, y, n, P, xc, yc, nc, max2(tl, 1e-8 * S))) break;
            P->T = T; P->S = S; P->err = est + ro + S * sqrt(ss);
            P->status = 1; ok = 1;
            break;
        }
        /* double n only if exponential decay predicts success */
        int flat = 0;                           /* rapid oscillation?         */
        if (lev == 0 && D > 0.5 * O) {
            for (int j = 2; j < n - 1; j++) flat += (y[j] - y[j - 1]) * (y[j + 1] - y[j]) < 0;
            flat = flat > n / 6;
        }
        /* largest increase considered; an integrand that is largest at an end is
           better left to the double-exponential rule */
        double q = ldexp(1.0, K->lev - 1 - lev), ym = 0;
        for (int j = 2; j < n - 1; j++) if (fabs(y[j]) > ym) ym = fabs(y[j]);
        if (max2(fabs(y[1]), fabs(y[n - 1])) > 1.5 * ym) q = 1;
        if (algebraic) break;
        if (!flat && C * exp(-(4 * q - 2) * max2(la, lr)) > 3 * tl) break;
    }
    if (!ok) {
        int st = K->M / n, m = 0;
        P->kx = (double *) R_alloc(n, sizeof(double));
        P->kf = (double *) R_alloc(n, sizeof(double));
        P->kt = (double *) R_alloc(n, sizeof(double));
        P->kw = (double *) R_alloc(n, sizeof(double));
        for (int j = 1; j < n; j++) if (R_FINITE(y[j])) {
            double fr = K->fr[j * st];
            P->kx[m] = fr <= 0.5 ? P->p + fr * L : P->q - K->fr[(n - j) * st] * L;
            P->kt[m] = K->t[j * st]; P->kw[m] = L * K->tw[j * st];
            P->kf[m++] = y[j];
        }
        P->nk = m;
    }
    B->n = 0;
    return ok;
}

/* ------------------------------------------------ extra search for lost peaks */
/* Used only if the integral of |f| came out as exactly 0: f was 0 at (nearly) all
   points, so a peak may lie between them. One large batch of points covers the
   range; the largest value in each group of nonzero values is located by zooming
   in, and the range is then split at these points. */
#define XSIDE  4000                      /* points per side of the line        */
#define XUNIF  8000                      /* even points on a finite range      */
#define XEND   1000                      /* log-spaced points at each end      */
#define XZOOM  64
#define XROUND 10
#define XPEAK  8

static int add_log(double *x, int n, double o, double sg, double a, double b, int m, double lo, double up)
{
    double la = log(a), s = (log(b) - la) / m;
    for (int i = 0; i < m; i++) {
        double z = o + sg * exp(la + (i + 0.5) * s);
        if (z > lo && z < up) x[n++] = z;
    }
    return n;
}

/* points on one side of o out to infinity; denser at the usual scales */
static int add_side(double *x, int n, double o, double sg, double lo, double up)
{
    n = add_log(x, n, o, sg, 1e-8, 1e-2, XSIDE * 3 / 20, lo, up);
    n = add_log(x, n, o, sg, 1e-2, 1e6, XSIDE * 7 / 10, lo, up);
    return add_log(x, n, o, sg, 1e6, 1e12, XSIDE * 3 / 20, lo, up);
}

/* returns the number of peaks and their positions, sorted, in *pk */
static int search_peaks(Batch *B, double lo, double up, double **pk)
{
    double *x = (double *) R_alloc(4 * XSIDE + XUNIF + 4 * XEND + 2, sizeof(double)), L = up - lo;
    int n = 0, m = 0;
    if (R_FINITE(lo) && R_FINITE(up)) {
        if (!R_FINITE(L)) L = DBL_MAX;                  /* up - lo overflows   */
        for (int i = 0; i < XUNIF; i++) {
            double fr = (i + 0.5) / XUNIF;
            x[n++] = R_FINITE(up - lo) ? lo + L * fr : lo * (1 - fr) + up * fr;
        }
        n = add_log(x, n, lo, 1, 1e-10 * L, 0.1 * L, XEND, lo, up);
        n = add_log(x, n, up, -1, 1e-10 * L, 0.1 * L, XEND, lo, up);
        if (lo < 0 && up > 0) {
            n = add_log(x, n, 0, 1, 1e-10 * L, L, XEND, lo, up);
            n = add_log(x, n, 0, -1, 1e-10 * L, L, XEND, lo, up);
        }
    } else {
        double o = R_FINITE(lo) ? lo : (R_FINITE(up) ? up : 0);
        if (!R_FINITE(up)) n = add_side(x, n, o, 1, lo, up);
        if (!R_FINITE(lo)) n = add_side(x, n, o, -1, lo, up);
        if (o != 0 && lo < 0 && up > 0) {
            n = add_side(x, n, 0, 1, lo, up);
            n = add_side(x, n, 0, -1, lo, up);
        }
    }
    if (lo < 0 && up > 0) x[n++] = 0;
    if (B->ymax > 0 && B->xmax > lo && B->xmax < up) x[n++] = B->xmax;
    if (B->neval + n > B->maxeval) return 0;
    qsort(x, n, sizeof(double), cmpd);
    for (int i = 0; i < n; i++) if (!m || x[i] > x[m - 1]) x[m++] = x[i];
    n = m;
    B->n = 0; need(B, n);
    for (int i = 0; i < n; i++) push(B, x[i]);
    run(B);
    double l[XPEAK], r[XPEAK], xb[XPEAK], yb[XPEAK]; int go[XPEAK], np = 0;
    for (int i = 0; i < n; ) {                      /* groups of nonzero values */
        double v = R_FINITE(B->y[i]) ? fabs(B->y[i]) : 0;
        if (v == 0) { i++; continue; }
        int a = i, b = i, at = np;
        while (i < n && R_FINITE(B->y[i]) && B->y[i] != 0) {
            if (fabs(B->y[i]) > v) { v = fabs(B->y[i]); b = i; }
            i++;
        }
        if (np == XPEAK) {                          /* keep the largest        */
            at = 0;
            for (int j = 1; j < np; j++) if (yb[j] < yb[at]) at = j;
            if (yb[at] >= v) continue;
        } else np++;
        xb[at] = x[b]; yb[at] = v; go[at] = 1;
        l[at] = a > 0 ? x[a - 1] : (R_FINITE(lo) ? lo : x[a]);
        r[at] = i < n ? x[i] : (R_FINITE(up) ? up : x[i - 1]);
    }
    for (int round = 0; round < XROUND; round++) {
        B->n = 0;
        for (int j = 0; j < np; j++) if (go[j])
            for (int i = 1; i <= XZOOM; i++) push(B, l[j] + (r[j] - l[j]) * ((double) i / (XZOOM + 1)));
        if (!B->n || B->neval + B->n > B->maxeval) break;
        run(B);
        for (int j = 0, pos = 0; j < np; j++) if (go[j]) {
            const double *y = B->y + pos, *xx = B->x + pos;
            int k = -1; double v = 0, ll = l[j], rr = r[j];
            for (int i = 0; i < XZOOM; i++) if (R_FINITE(y[i]) && fabs(y[i]) > v) { v = fabs(y[i]); k = i; }
            pos += XZOOM;
            if (k < 0 || (round > 0 && v < 1.5 * yb[j])) go[j] = 0;
            if (k < 0) continue;
            if (v > yb[j]) { yb[j] = v; xb[j] = xx[k]; }
            l[j] = k > 0 ? xx[k - 1] : ll;
            r[j] = k < XZOOM - 1 ? xx[k + 1] : rr;
        }
    }
    B->n = 0;
    qsort(xb, np, sizeof(double), cmpd);
    *pk = (double *) R_alloc(np + 1, sizeof(double));
    memcpy(*pk, xb, np * sizeof(double));
    return np;
}

/* ------------------------------------------------------------------ driver -- */
typedef struct { double val, err, abssum, *bk; int code, nb; } Result;

static void integrate_core(Batch *BB, double lo, double up, const double *br, int nbr,
                           double rtol, double atol, int nscan, Result *R)
{
    Batch B = *BB;
    B.n = 0;
    int np = 0, capp = nbr + 64;
    Piece *P = (Piece *) R_alloc(capp, sizeof(Piece));
    {   /* initial pieces */
        double *b = (double *) R_alloc(nbr + 2, sizeof(double));
        int m = 0;
        if (R_FINITE(lo)) b[m++] = lo;
        for (int i = 0; i < nbr; i++) b[m++] = br[i];      /* sorted, inside */
        if (R_FINITE(up)) b[m++] = up;
        if (m == 0) init_piece(&P[np++], 2, 0, 0, 0);
        else {
            if (!R_FINITE(lo)) init_piece(&P[np++], -1, b[0], 0, 0);
            for (int i = 0; i + 1 < m; i++) init_piece(&P[np++], 0, b[i], b[i + 1], 0);
            if (!R_FINITE(up)) init_piece(&P[np++], 1, b[m - 1], 0, 0);
            for (int i = 0; i < np; i++) for (int e = 0; e < 2; e++)
                if (!P[i].e[e].inf && P[i].e[e].o != lo && P[i].e[e].o != up) P[i].e[e].hard = 1;
        }
    }
    int first = 1, nsplit = 0, worst = ST_OK;
    if (nscan > 0 && np == 1 && P[0].type == 0 && up - lo >= 1e7 * ulp(max2(fabs(lo), fabs(up))))
        clenshaw(&B, &P[0], nscan, rtol, atol);
    double total = 0, size = 0;

    /* stage of a piece: P.g == NULL means that nothing has been sampled */
    for (int iter = 0; iter < 400; iter++) {
        int active = 0;
        B.n = 0;
        /* ---- 1. collect points ---- */
        int *off = (int *) R_alloc(np, sizeof(int));
        for (int i = 0; i < np; i++) {
            Piece *Q = &P[i];
            off[i] = B.n;
            if (Q->status) continue;
            active++;
            double x, w, d; int s;
            if (!Q->g && Q->type == 0 && Q->q - Q->p < 1e7 * ulp(max2(fabs(Q->p), fabs(Q->q)))) {
                Q->tiny = 1;
                for (int m = 0; m < NSHORT; m++) push(&B, Q->p + (Q->q - Q->p) * (m + 0.5) / NSHORT);
            } else if (!Q->g) {
                set_probes(Q, 0, 0, 0, B.depth); set_probes(Q, 1, 0, 0, B.depth);
                Q->jlo = -jmax(Q, 0, Q->k); Q->jhi = jmax(Q, 1, Q->k);
                need(&B, Q->jhi - Q->jlo + 1 + 2 * (NPROBE + NCLOSE) + 2 * nscan);
                for (int e = 0; e < 2; e++) {
                    double xc[NCLOSE];
                    int nc = nscan > 0 ? close_x(Q, e, nscan, xc) : 0;
                    for (int m = 0; m < NPROBE; m++) push(&B, probe_x(Q, e, m));
                    for (int m = 0; m < nc; m++) push(&B, xc[m]);
                    Q->e[e].nclose = nc;
                }
                for (int j = Q->jlo; j <= Q->jhi; j++) { node(Q, j * step2(Q->k), &x, &w, &d, &s); push(&B, x); }
                if (first && nscan > 0 && !Q->nk) {
                    Q->ns = 0;
                    int ns = nscan / np > 16 ? nscan / np : 16;
                    if (ns > SMAX) ns = SMAX;
                    Q->ts = (double *) R_alloc(2 * ns, sizeof(double));
                    Q->gs = (double *) R_alloc(2 * ns, sizeof(double));
                    Q->ws = (double *) R_alloc(2 * ns, sizeof(double));
                    make_scan(ns);
                    double t0 = Q->jlo * step2(Q->k), t1 = Q->jhi * step2(Q->k);
                    for (int half = Q->type == 2 ? 0 : 1; half < 2; half++)
                        for (int m0 = 0; m0 < ns; m0++) {      /* increasing in t */
                            int m = half ? m0 : ns - 1 - m0;
                            double xs, t, ww;
                            if (Q->type == 0) {
                                double L = Q->q - Q->p;
                                xs = Q->p + sc_fr[m] * L; t = sc_t0[m]; ww = L * sc_w0[m];
                            } else {
                                double sg = half ? 1 : -1;
                                t = sg * sc_t1[m]; ww = sc_w1[m];
                                if (Q->type == 2) xs = sg * 0.5 * (sc_z[m] - 1 / sc_z[m]);
                                else xs = Q->p + Q->type * sc_z[m];
                                if (Q->type == 2) {
                                    if (sc_z[m] <= 1) continue;
                                    ww *= 0.5 * (1 + 1 / (sc_z[m] * sc_z[m]));
                                }
                            }
                            if (t > t0 && t < t1) { Q->ts[Q->ns] = t; Q->ws[Q->ns++] = ww; push(&B, xs); Q->nnew = Q->ns; }
                        }
                }
            } else if (Q->e[0].deep == 2 || Q->e[1].deep == 2) {   /* go deeper */
                for (int e = 0; e < 2; e++) if (Q->e[e].deep == 2) {
                    int jc = e ? Q->jhi : -Q->jlo;
                    need(&B, NTIER * NPROBE);
                    for (int tr = NTIER - 1; tr >= 0; tr--) {      /* deepest last */
                        set_probes(Q, e, 1, tr, B.depth);
                        for (int m = 0; m < NPROBE; m++) push(&B, probe_x(Q, e, m));
                    }
                    Q->e[e].deep = 3;
                    int jn = jmax(Q, e, Q->k);
                    if (jn < jc) jn = jc;
                    need(&B, jn - jc);
                    for (int j = jc + 1; j <= jn; j++) { node(Q, (e ? j : -j) * step2(Q->k), &x, &w, &d, &s); push(&B, x); }
                }
            } else {                                              /* halve step */
                need(&B, Q->jhi - Q->jlo + 2);
                for (int j = 2 * Q->jlo + 1; j < 2 * Q->jhi; j += 2) {
                    node(Q, j * step2(Q->k + 1), &x, &w, &d, &s); push(&B, x);
                }
                for (int e = 0; e < 2; e++) if (Q->e[e].model != 0) {
                    int jn = jmax(Q, e, Q->k + 1), jc = e ? 2 * Q->jhi : -2 * Q->jlo;
                    if (jn > jc) { node(Q, (e ? jn : -jn) * step2(Q->k + 1), &x, &w, &d, &s); push(&B, x); }
                }
            }
        }
        if (!active) break;
        if (B.neval + B.n > B.maxeval && !first) {
            for (int i = 0; i < np; i++) if (!P[i].status) {
                P[i].status = 2; P[i].code = ST_LIMIT;
                if (!P[i].g || P[i].T == 0) P[i].err = R_PosInf;
            }
            break;
        }
        run(&B);
        /* ---- 2. distribute values ---- */
        for (int i = 0; i < np; i++) {
            Piece *Q = &P[i];
            if (Q->status) continue;
            double *xx = B.x + off[i], *y = B.y + off[i];
            int fresh = !Q->g, deeper = Q->e[0].deep == 3 || Q->e[1].deep == 3;
            Q->nz = 0;
            if (Q->tiny) {
                double L = Q->q - Q->p, a = R_PosInf, b = R_NegInf, sm = 0, sa = 0;
                for (int m = 0; m < NSHORT; m++) {
                    if (!R_FINITE(y[m])) nonfinite(&B, xx[m]);
                    sm += y[m]; sa += fabs(y[m]);
                    if (y[m] < a) a = y[m];
                    if (y[m] > b) b = y[m];
                }
                Q->g = y; Q->jlo = 0; Q->jhi = -1;
                Q->T = sm * L / NSHORT; Q->S = sa * L / NSHORT;
                Q->err = (b - a) * L / NSHORT + 6 * DBL_EPSILON * Q->S;
                Q->status = 1;
                continue;
            }
            if (fresh || deeper) {
                int n0 = Q->jlo, n1 = Q->jhi, pos = 0;
                double *raw, *rx;
                if (fresh) {
                    for (int e = 0; e < 2; e++) {
                        End *E = &Q->e[e];
                        for (int m = 0; m < NPROBE; m++, pos++) {
                            E->dl[m] = E->inf ? 0 : fabs(xx[pos] - E->o);
                            if (!E->inf) E->u[m] = -log(E->dl[m]);
                            else if (far_floor(Q) > 0 && xx[pos] != Q->p) E->u[m] = log(fabs(xx[pos] - Q->p));
                            E->h[m] = y[pos] * (E->inf ? fabs(xx[pos] - (Q->type == 2 ? 0 : Q->p)) : E->dl[m]);
                        }
                        for (int m = 0; m < E->nclose; m++, pos++) {
                            double dd = fabs(xx[pos] - E->o);
                            E->cu[m] = -log(dd); E->ch[m] = y[pos] * dd;
                        }
                    }
                    raw = y + pos; rx = xx + pos;
                    Q->g = (double *) R_alloc(n1 - n0 + 1, sizeof(double));
                    double S = 0;
                    int brk = 0; double bx = 0;
                    for (int j = n0; j <= n1; j++) {
                        double v = raw[j - n0], X, w, d; int s;
                        if (!R_FINITE(v)) { brk++; bx = rx[j - n0]; Q->g[j - n0] = v; continue; }
                        node(Q, j * step2(Q->k), &X, &w, &d, &s);
                        Q->g[j - n0] = v * w; S += fabs(v * w);
                    }
                    Q->S = S * step2(Q->k);
                    if (brk) {
                        /* values lost far out (e.g. Inf * 0): shorten the range */
                        int a = n0, b = n1;
                        while (a < 0 && !R_FINITE(Q->g[a - n0])) a++;
                        while (b > 0 && !R_FINITE(Q->g[b - n0])) b--;
                        int inner = 0;
                        for (int j = a; j <= b; j++) if (!R_FINITE(Q->g[j - n0])) { inner++; bx = rx[j - n0]; }
                        /* one value next to an end: perhaps an isolated singularity */
                        if (a == n0 + 1 && !Q->e[0].inf && rx[0] > Q->p && Q->depth <= 6) { inner++; bx = rx[0]; a = n0; }
                        if (b == n1 - 1 && !Q->e[1].inf && rx[n1 - n0] < Q->q && Q->depth <= 6) { inner++; bx = rx[n1 - n0]; b = n1; }
                        if (a > n0 && (!Q->e[0].inf || fabs(Q->g[a - n0]) > 1e-12 * S)) nonfinite(&B, rx[a - 1 - n0]);
                        if (b < n1 && (!Q->e[1].inf || fabs(Q->g[b - n0]) > 1e-12 * S)) nonfinite(&B, rx[b + 1 - n0]);
                        if (inner > 1 || (inner && Q->depth > 6)) nonfinite(&B, bx);
                        if (inner == 1) {                 /* isolated: split there */
                            Q->zl = (double *) R_alloc(1, sizeof(double)); Q->zr = NULL;
                            Q->zl[0] = bx; Q->nz = -1;
                            continue;
                        }
                        if (a > n0) { Q->jlo = a; Q->e[0].model = 0; Q->e[0].deep = 9; }
                        if (b < n1) { Q->jhi = b; Q->e[1].model = 0; Q->e[1].deep = 9; }
                        Q->g += a - n0;
                    }
                    pos += n1 - n0 + 1;
                    if (Q->nnew) {
                        Q->xs = (double *) R_alloc(Q->ns, sizeof(double));
                        Q->fs = (double *) R_alloc(Q->ns, sizeof(double));
                        for (int m = 0; m < Q->ns; m++, pos++) {
                            Q->xs[m] = xx[pos]; Q->fs[m] = y[pos];
                            Q->gs[m] = y[pos] * Q->ws[m];
                        }
                    } else if (Q->nk) inherit(Q);
                } else {
                    int jn[2] = {-Q->jlo, Q->jhi}, st[2] = {0, 0};
                    for (int e = 0; e < 2; e++) if (Q->e[e].deep == 3) {
                        End *E = &Q->e[e];
                        int jc = e ? Q->jhi : -Q->jlo, use = -1, fin = -1;
                        /* deepest set at which f neither over- nor underflows */
                        for (int tr = 0; tr < NTIER; tr++) {
                            double *yt = y + pos + (NTIER - 1 - tr) * NPROBE;
                            int ok = 1, nz = 1;
                            for (int m = 0; m < NPROBE; m++) { if (!R_FINITE(yt[m])) ok = 0; if (yt[m] == 0) nz = 0; }
                            if (ok && fin < 0) fin = tr;
                            if (ok && nz && use < 0) use = tr;
                        }
                        /* f is exactly 0 at the two outermost points of a deeper set:
                           the integrand has died out, so a set that lies inside the
                           live part must not be extrapolated */
                        if (fin >= 0 && use > fin) {
                            const double *yf = y + pos + (NTIER - 1 - fin) * NPROBE;
                            if (yf[0] == 0 && yf[1] == 0) {
                                /* A factor of f can also underflow while f itself
                                   decays slowly or grows. The integrand has died out
                                   only if its outermost nonzero value is negligible. */
                                double ref = E->inf ? (Q->type == 2 ? 0 : Q->p) : E->o;
                                double uo = 0, ho = 0, hmx = 0;
                                int any = 0;
                                for (int pass = 0; pass < 2; pass++)
                                    for (int i = (NTIER - 1 - fin) * NPROBE; i < NTIER * NPROBE; i++) {
                                        double v = y[pos + i], dist = fabs(xx[pos + i] - ref);
                                        if (!R_FINITE(v) || v == 0 || dist <= 0) continue;
                                        double uu = E->inf ? log(dist) : -log(dist), hh = fabs(v) * dist;
                                        if (!pass) { if (!any || uu > uo) { uo = uu; ho = hh; any = 1; } }
                                        else if (uu < uo && hh > hmx) hmx = hh;
                                    }
                                if (!any || ho <= 1e-20 * hmx) use = fin;
                            }
                        }
                        if (use < 0) use = fin < 0 ? 0 : fin;
                        jn[e] = jmax(Q, e, Q->k);
                        if (jn[e] < jc) jn[e] = jc;
                        int full = jn[e];
                        if (use > 0) {
                            set_probes(Q, e, 1, use, B.depth);
                            E->deep = 3;
                            jn[e] = jmax(Q, e, Q->k);
                            if (jn[e] < jc) jn[e] = jc;
                        }
                        double *xt = xx + pos + (NTIER - 1 - use) * NPROBE, *yt = y + pos + (NTIER - 1 - use) * NPROBE;
                        for (int m = 0; m < NPROBE; m++) {
                            E->dl[m] = E->inf ? 0 : fabs(xt[m] - E->o);
                            if (!E->inf && E->dl[m] > 0) E->u[m] = -log(E->dl[m]);
                            else if (E->inf && far_floor(Q) > 0 && xt[m] != Q->p) E->u[m] = log(fabs(xt[m] - Q->p));
                            E->h[m] = yt[m] * (E->inf ? fabs(xt[m] - (Q->type == 2 ? 0 : Q->p)) : E->dl[m]);
                        }
                        pos += NTIER * NPROBE;
                        st[e] = pos;
                        pos += full - jc;
                    }
                    int jn2[2] = {jn[0], jn[1]}, isolated = 0;
                    double split = 0;
                    double *g = (double *) R_alloc(jn[0] + jn[1] + 1, sizeof(double));
                    memcpy(g + jn[0] + Q->jlo, Q->g, (Q->jhi - Q->jlo + 1) * sizeof(double));
                    for (int e = 0; e < 2; e++) if (Q->e[e].deep == 3) {
                        End *E = &Q->e[e];
                        int jc = e ? Q->jhi : -Q->jlo;
                        E->deep = 1;
                        fit_end(E, Q->S);
                        if (E->fb && (E->diverges || E->model == -1)) {
                            /* regular down to the shallow cut, wild below it: the
                               integrand loses its accuracy there (cancellation) */
                            E->model = 2; E->diverges = E->osc = 0;
                            E->a0 = E->f0; E->a1 = E->f1; E->a2 = E->f2;
                            E->miss = E->fmiss; E->tcut = E->ftcut; E->u[0] = -log(E->fd);
                            jn2[e] = jc;
                        }
                        int cut = jn[e], bad = 0, nbad = 0;
                        for (int j = jc + 1; j <= jn[e]; j++) {
                            double v = y[st[e] + j - jc - 1], X = xx[st[e] + j - jc - 1];
                            int js = e ? j : -j;
                            if (!R_FINITE(v)) { nbad++; if (!bad) { cut = j - 1; bad = 1; } g[js + jn[0]] = 0; continue; }
                            g[js + jn[0]] = weigh(Q, js * step2(Q->k), X, v);
                        }
                        if (jn2[e] < jn[e]) continue;
                        if (E->model == -1 && !E->osc) {   /* non-finite probes */
                            double last = fabs(g[(e ? cut : -cut) + jn[0]]);
                            if (last > 1e-10 * Q->S || !bad) nonfinite(&B, probe_x(Q, e, 0));
                            E->model = 0;
                        } else if (bad) {
                            /* a single value: an isolated singularity close to the end */
                            split = xx[st[e] + cut - jc];
                            if (nbad > 1 || E->inf || Q->depth > 6 || split <= Q->p || split >= Q->q) nonfinite(&B, split);
                            isolated = 1;
                        }
                        if (bad) for (int j = cut + 1; j <= jn[e]; j++) g[(e ? j : -j) + jn[0]] = 0;
                    }
                    if (isolated) {
                        Q->zl = (double *) R_alloc(1, sizeof(double)); Q->zr = NULL;
                        Q->zl[0] = split; Q->nz = -1;
                        continue;
                    }
                    Q->g = g + jn[0] - jn2[0]; Q->jlo = -jn2[0]; Q->jhi = jn2[1];
                }
                if (fresh) for (int e = 0; e < 2; e++) {
                    if (Q->e[e].deep == 9) { Q->e[e].deep = 1; continue; }
                    if (!fit_end(&Q->e[e], Q->S)) Q->e[e].deep = 2;
                    else if (!agrees(Q, e)) { Q->e[e].deep = 2; Q->e[e].fb = 0; }
                    else if (!close_agrees(&Q->e[e], Q->S)) Q->e[e].deep = 2;
                }
                if (Q->e[0].deep == 2 || Q->e[1].deep == 2) { Q->nz = -2; continue; }
                /* drop negligible outer values */
                double gm = 0;
                int n = Q->jhi - Q->jlo + 1, a = 0, b = n - 1;
                for (int j = 0; j < n; j++) if (fabs(Q->g[j]) > gm) gm = fabs(Q->g[j]);
                double z0 = Q->e[0].inf ? 0 : 1e-22 * gm, z1 = Q->e[1].inf ? 0 : 1e-22 * gm;
                if (Q->e[0].model == 0) while (a < n - 9 && fabs(Q->g[a + 2]) <= z0) a++;
                if (Q->e[1].model == 0) while (b > a + 8 && fabs(Q->g[b - 2]) <= z1) b--;
                if (gm > 0) { Q->g += a; Q->jhi = Q->jlo + b; Q->jlo += a; }
            } else {
                int lo2 = 2 * Q->jlo, hi2 = 2 * Q->jhi, pos = hi2 / 2 - lo2 / 2;
                int xl = 0, xh = 0;
                for (int e = 0; e < 2; e++) if (Q->e[e].model != 0) {
                    int jn = jmax(Q, e, Q->k + 1), jc = e ? hi2 : -lo2;
                    if (jn > jc) { if (e) xh = 1; else xl = 1; }
                }
                double *g = (double *) R_alloc(hi2 - lo2 + 1 + xl + xh, sizeof(double));
                for (int j = Q->jlo; j <= Q->jhi; j++) g[2 * j - lo2 + xl] = Q->g[j - Q->jlo];
                double hh = step2(Q->k + 1);
                int badx = -1;
                for (int m = 0; m < pos; m++) {
                    double v = y[m];
                    int j = lo2 + 1 + 2 * m;
                    if (!R_FINITE(v)) { badx = m; v = 0; }
                    g[j - lo2 + xl] = weigh(Q, j * hh, xx[m], v);
                }
                if (xl) { g[0] = weigh(Q, (lo2 - 1) * hh, xx[pos], y[pos]); pos++; }
                if (xh) { g[hi2 + 1 - lo2 + xl] = weigh(Q, (hi2 + 1) * hh, xx[pos], y[pos]); }
                if (badx >= 0) {
                    if (Q->depth > 6) nonfinite(&B, xx[badx]);
                    Q->zl = (double *) R_alloc(1, sizeof(double)); Q->zl[0] = xx[badx]; Q->nz = -1;
                    continue;
                }
                Q->g = g; Q->k++; Q->jlo = lo2 - xl; Q->jhi = hi2 + xh;
            }
        }
        /* ---- 3. assess ---- */
        total = size = 0;
        for (int i = 0; i < np; i++) if (P[i].status != 3 && P[i].g && P[i].nz == 0) {
            if (!P[i].status) {
                double s;
                extend(&P[i], 0); extend(&P[i], 1);
                P[i].T = trap(&P[i], 1, &s); P[i].S = s;
            }
            total += P[i].T; size += P[i].S;
        }
        double tol = max2(max2(atol, rtol * fabs(total)), 4 * DBL_EPSILON * size) / (np - nsplit);
        int nc = 0;
        for (int i = 0; i < np; i++) {
            Piece *Q = &P[i];
            if (Q->status || Q->nz) continue;
            if (Q->e[0].diverges || Q->e[1].diverges) { Q->status = 2; Q->code = ST_DIVERGENT; continue; }
            assess(Q, tol);
            int osc = Q->e[0].osc || Q->e[1].osc;
            if (Q->status == 1) {
                if (!Q->verified) {
                    Q->verified = 1;
                    /* do not chase oscillations of a negligible tail for ever */
                    if ((Q->depth < 3 || Q->S > 1e-16 * size) && check_peaks(Q)) { Q->status = 0; nc += Q->nz; }
                }
            } else if (osc && Q->k < 8) { ;
            } else if (osc) { Q->status = 2; Q->code = ST_OSCILLATE; }
            else if (Q->nnoise >= 3) { Q->status = 2; Q->code = ST_NOISE; }
            else if (Q->depth < 40 && Q->nozoom < 6 && np < 2000) nc += request_zooms(Q);
            if (Q->k >= 24) { Q->status = 2; Q->code = ST_LIMIT; }
        }
#ifdef QC_TRACE
        for (int i = 0; i < np; i++) if (P[i].g && P[i].status != 3) Rprintf("it %d piece %d [%g,%g] type %d k=%d n=%d T=%.6g d1=%.2g d2=%.2g R1=%.2g R2=%.2g RH=%.2g S=%.3g err=%.2g st=%d nz=%d noz=%d deep %d%d model %d%d\n",
            iter, i, P[i].p, P[i].q, P[i].type, P[i].k, P[i].jhi - P[i].jlo + 1, P[i].T, P[i].d1, P[i].d2, P[i].R1, P[i].R2, P[i].RH, P[i].S, P[i].err, P[i].status, P[i].nz, P[i].nozoom, P[i].e[0].deep, P[i].e[1].deep, P[i].e[0].model, P[i].e[1].model);
#endif
        /* ---- 4. locate and split ---- */
        if (nc) {
            Cand *C = (Cand *) R_alloc(nc, sizeof(Cand));
            int m = 0;
            for (int i = 0; i < np; i++) if (P[i].status == 0 && P[i].nz > 0)
                for (int z = 0; z < P[i].nz; z++) {
                    double w, d, xa, xb; int s;
                    node(&P[i], P[i].zl[z], &xa, &w, &d, &s);
                    node(&P[i], P[i].zr[z], &xb, &w, &d, &s);
                    C[m].piece = i; C[m].l = min2(xa, xb); C[m].r = max2(xa, xb);
                    C[m].M = 0; C[m].state = 0; C[m].alarm = P[i].verified == 1;
                    known_peak(&P[i], P[i].zl[z], P[i].zr[z], &C[m]); C[m].S = P[i].S;
                    m++;
                }
            zoom(&B, C, m);
            int old = np;
            for (int i = 0; i < old; i++) if (P[i].status == 0 && P[i].nz > 0) {
                double *bk = (double *) R_alloc(P[i].nz, sizeof(double));
                int nb = 0;
                for (int c = 0; c < m; c++) if (C[c].piece == i && C[c].state == 1) bk[nb++] = C[c].c;
                P[i].zl = bk; P[i].nz = nb ? -1 - (nb - 1) * 16 : 0;       /* encodes count */
                if (!nb) { P[i].nozoom++; if (P[i].verified == 1) P[i].verified = 2; }
            }
        }
        int old = np;
        for (int i = 0; i < old; i++) if (P[i].status == 0 && P[i].nz < 0 && P[i].nz != -2) {
            int nb = (-P[i].nz - 1) / 16 + 1, m = 0;
            double *bk = P[i].zl, *b = (double *) R_alloc(nb + 2, sizeof(double));
            qsort(bk, nb, sizeof(double), cmpd);
            collect(&P[i]);
            Piece O = P[i];
            double lf = O.type == 0 || O.type == 1 ? O.p : R_NegInf;
            double rt = O.type == 0 ? O.q : (O.type == -1 ? O.p : R_PosInf);
            if (R_FINITE(lf)) b[m++] = lf;
            for (int c = 0; c < nb; c++) {
                double mn = 1e5 * ulp(bk[c]) + 1e-280;
                if (bk[c] - (m ? b[m - 1] : R_NegInf) > mn && rt - bk[c] > mn) b[m++] = bk[c];
            }
            if (R_FINITE(rt)) b[m++] = rt;
            int added = m - (R_FINITE(lf) ? 1 : 0) - (R_FINITE(rt) ? 1 : 0);
            if (!added) { P[i].nz = 0; P[i].nozoom++; if (P[i].verified == 1) P[i].verified = 2; continue; }
            if (np + m + 2 > capp) {
                capp = 2 * (np + m + 2);
                Piece *N = (Piece *) R_alloc(capp, sizeof(Piece));
                memcpy(N, P, np * sizeof(Piece)); P = N;
            }
            P[i].status = 3; nsplit++;
            int np0 = np;
            if (!R_FINITE(lf)) init_piece(&P[np++], -1, b[0], 0, O.depth + 1);
            for (int c = 0; c + 1 < m; c++) init_piece(&P[np++], 0, b[c], b[c + 1], O.depth + 1);
            if (!R_FINITE(rt)) init_piece(&P[np++], 1, b[m - 1], 0, O.depth + 1);
            for (int c = np0; c < np; c++) { P[c].kx = O.kx; P[c].kf = O.kf; P[c].nk = O.nk; }
            for (int c = np0; c < np; c++) for (int e = 0; e < 2; e++) if (!P[c].e[e].inf) {
                double o = P[c].e[e].o;
                P[c].e[e].hard = o == O.p && (O.type == 0 || O.type == 1 || O.type == -1) ? O.e[0].hard :
                                 (o == O.q && O.type == 0 ? O.e[1].hard : 1);
            }
        }
        for (int i = 0; i < np; i++) if (P[i].nz != 0 && P[i].status == 0) P[i].nz = 0;
        /* a verified piece whose alarms came to nothing is finished */
        for (int i = 0; i < np; i++) if (!P[i].status && P[i].verified == 2) P[i].status = 1;
        first = 0;
        R_CheckUserInterrupt();
    }

    /* ---- result ---- */
    double val = 0, err = 0, abssum = 0; int nb = 0, posd = 0, negd = 0, sure = 0;
    for (int i = 0; i < np; i++) if (P[i].status != 3) {
        val += P[i].T; err += P[i].err; abssum += P[i].S;
        if (P[i].status != 1) {
            int c = P[i].status == 0 ? ST_LIMIT : P[i].code;
            if (c == ST_DIVERGENT) for (int e = 0; e < 2; e++) if (P[i].e[e].diverges) {
                if (P[i].e[e].diverges == 1) sure = 1;
                if (P[i].e[e].sgn > 0) posd = 1; else negd = 1;
            }
            if (worst != ST_DIVERGENT && (c == ST_DIVERGENT || worst == ST_OK || c == ST_OSCILLATE)) worst = c;
        }
    }
    if (abssum > 0 && abssum < TINY) err = (ISNAN(err) ? 0 : err) + FLOOR;
    if (worst == ST_OK) {
        /* The pieces converged, but the total error estimate also contains the
           ends and roundoff. Never report success if it exceeds the tolerance. A
           value that cannot be told from 0 is judged by the integral of |f|. */
        double ref = fabs(val) <= err ? abssum : fabs(val);
        if (!(err <= max2(atol, max2(rtol, RTMIN) * ref))) worst = ST_INACCURATE;
    }
    if (worst == ST_DIVERGENT && !sure) { worst = ST_UNDECIDED; val = R_NaN; err = R_PosInf; }
    if (worst == ST_DIVERGENT) { val = posd && negd ? R_NaN : (posd ? R_PosInf : R_NegInf); err = R_PosInf; }
    double *bk = (double *) R_alloc(np + 1, sizeof(double));
    for (int i = 0; i < np; i++) if (P[i].status != 3) {
        if (P[i].type != 2 && P[i].p > lo && P[i].p < up) bk[nb++] = P[i].p;
    }
    qsort(bk, nb, sizeof(double), cmpd);
    int nu = 0;
    for (int i = 0; i < nb; i++) if (!nu || bk[i] != bk[nu - 1]) bk[nu++] = bk[i];
    R->val = val; R->err = err; R->abssum = abssum; R->code = worst; R->bk = bk; R->nb = nu;
    *BB = B;
}

/* the whole computation for one integral, lo < up */
static void solve(Batch *B, double lo, double up, const double *br, int nbr,
                  double rtol, double atol, int nscan, Result *R)
{
    if (R_FINITE(lo) && R_FINITE(up) && !R_FINITE(up - lo)) {
        /* the length of the range overflows: split at 0, which lies inside */
        double *b = (double *) R_alloc(nbr + 1, sizeof(double));
        int n = 0, done = 0;
        for (int i = 0; i < nbr; i++) {
            if (!done && br[i] >= 0) { if (br[i] > 0) b[n++] = 0; done = 1; }
            b[n++] = br[i];
        }
        if (!done) b[n++] = 0;
        br = b; nbr = n;
    }
    integrate_core(B, lo, up, br, nbr, rtol, atol, nscan, R);
    if (R->code == ST_OK && R->abssum == 0) {
        double *pk;
        int m = nscan > 0 ? search_peaks(B, lo, up, &pk) : 0;
        if (m) {
            double *b = (double *) R_alloc(m + nbr, sizeof(double));
            int nb = 0;
            memcpy(b, pk, m * sizeof(double));
            if (nbr) memcpy(b + m, br, nbr * sizeof(double));
            qsort(b, m + nbr, sizeof(double), cmpd);
            for (int i = 0; i < m + nbr; i++)
                if (b[i] > lo && b[i] < up && (!nb || b[i] > b[nb - 1])) b[nb++] = b[i];
            integrate_core(B, lo, up, b, nb, rtol, atol, nscan, R);
        }
        if (R->code == ST_OK && R->abssum == 0) R->code = ST_ZERO;
    }
}

static const char *messages[] = {
    "OK",
    "the requested accuracy was not reached within 'max.eval' evaluations",
    "the integral is probably divergent",
    "the integrand oscillates without decaying fast enough",
    "roundoff or noise in the integrand limits the accuracy",
    "the estimated error exceeds the requested tolerance",
    "the integral is divergent, or too close to divergent to decide in double precision",
    "the integrand is zero at all or nearly all points tried; a very narrow peak may have been missed"
};

static double number(SEXP s, const char *msg)
{
    if (xlength(s) != 1 || !(isNumeric(s) || isLogical(s))) error("%s", msg);
    double v = asReal(s);
    if (ISNAN(v)) error("%s", msg);
    return v;
}

/* checked settings that are common to both entry points */
static void settings(SEXP rt_, SEXP at_, SEXP nscan_, SEXP maxeval_,
                     double *rtol, double *atol, int *nscan, double *maxeval)
{
    const char *m1 = "tolerances must be non-negative numbers";
    const char *m2 = "'scan' and 'max.eval' must be non-negative numbers";
    *rtol = number(rt_, m1); *atol = number(at_, m1);
    double sc = number(nscan_, m2);
    *maxeval = number(maxeval_, m2);
    if (*rtol < 0 || *atol < 0) error("%s", m1);
    if (sc < 0 || *maxeval < 1) error("%s", m2);
    *nscan = sc > 1e6 ? 1000000 : (int) sc;
}

SEXP C_quad1d(SEXP f, SEXP env, SEXP lo_, SEXP up_, SEXP br_, SEXP rt_, SEXP at_,
              SEXP nscan_, SEXP maxeval_, SEXP depth_)
{
    const char *m0 = "'lower' and 'upper' must be single numbers and not NA";
    double lo = number(lo_, m0), up = number(up_, m0), rtol, atol, sg = 1;
    int nscan, nbr = 0;
    Batch B; memset(&B, 0, sizeof B);
    settings(rt_, at_, nscan_, maxeval_, &rtol, &atol, &nscan, &B.maxeval);
    B.f = f; B.env = env; B.depth = asReal(depth_);
    if (lo > up) { double z = lo; lo = up; up = z; sg = -1; }
    double *br = NULL;
    if (xlength(br_) > 0) {                     /* sorted, distinct, inside   */
        SEXP p = PROTECT(coerceVector(br_, REALSXP));
        int n = LENGTH(p), m = 0;
        br = (double *) R_alloc(n, sizeof(double));
        for (int i = 0; i < n; i++) {
            double v = REAL(p)[i];
            if (R_FINITE(v) && v > lo && v < up) br[m++] = v;
        }
        qsort(br, m, sizeof(double), cmpd);
        for (int i = 0; i < m; i++) if (!nbr || br[i] > br[nbr - 1]) br[nbr++] = br[i];
        UNPROTECT(1);
    }
    Result R; memset(&R, 0, sizeof R);
    if (lo < up) solve(&B, lo, up, br, nbr, rtol, atol, nscan, &R);
    const char *nm[] = {"value", "abs.error", "message", "evaluations", "calls", "points", ""};
    SEXP ans = PROTECT(mkNamed(VECSXP, nm));
    SET_VECTOR_ELT(ans, 0, ScalarReal(sg * R.val));
    SET_VECTOR_ELT(ans, 1, ScalarReal(R.err));
    SET_VECTOR_ELT(ans, 2, mkString(messages[R.code]));
    SET_VECTOR_ELT(ans, 3, ScalarReal(B.neval));
    SET_VECTOR_ELT(ans, 4, ScalarInteger(B.ncall));
    SEXP b = allocVector(REALSXP, R.nb);
    SET_VECTOR_ELT(ans, 5, b);
    if (R.nb) memcpy(REAL(b), R.bk, R.nb * sizeof(double));
    setAttrib(ans, R_ClassSymbol, mkString("safequad"));
    UNPROTECT(1);
    return ans;
}

/* Inner integrals of safequad2d(): the integral of f(x[i], y) over y from lo[i] to up[i].
   br is empty or the position of a feature that is already known. 'left' is the
   number of evaluations that remain of the total; when they are used up, each
   further integral ends after its first set of points. Returns a matrix with the
   rows value, error, code, evaluations, calls. */
SEXP C_inner(SEXP f, SEXP env, SEXP x_, SEXP lo_, SEXP up_, SEXP rt_, SEXP nscan_,
             SEXP maxeval_, SEXP br_, SEXP left_)
{
    int n = LENGTH(x_), nscan, nbr = isReal(br_) ? LENGTH(br_) : 0;
    double rtol, atol, maxeval, left = asReal(left_);
    if (ISNAN(left)) error("internal error: wrong arguments in C_inner");
    SEXP zero = PROTECT(ScalarReal(0));
    settings(rt_, zero, nscan_, maxeval_, &rtol, &atol, &nscan, &maxeval);
    SEXP ans = PROTECT(allocMatrix(REALSXP, 5, n));
    double *a = REAL(ans);
    const double *x = REAL(x_), *l = REAL(lo_), *u = REAL(up_);
    for (int i = 0; i < n; i++, a += 5) {
        const void *vmax = vmaxget();
        double lo = l[i], up = u[i], sg = 1;
        Batch B; memset(&B, 0, sizeof B);
        B.f = f; B.env = env; B.depth = 1; B.two = 1; B.x0 = x[i];
        B.maxeval = left < maxeval ? (left < 1 ? 1 : left) : maxeval;
        Result R; memset(&R, 0, sizeof R);
        if (lo > up) { double z = lo; lo = up; up = z; sg = -1; }
        double b = nbr ? REAL(br_)[0] : 0;
        if (lo < up) solve(&B, lo, up, &b, nbr && b > lo && b < up, rtol, atol, nscan, &R);
        a[0] = sg * R.val; a[1] = R.err; a[2] = R.code; a[3] = B.neval; a[4] = B.ncall;
        left -= B.neval;
        vmaxset(vmax);
    }
    UNPROTECT(2);
    return ans;
}

SEXP C_message(SEXP code)
{
    int k = asInteger(code);
    return mkString(messages[k < 0 || k > 7 ? 0 : k]);
}

/* in plane2d.c */
SEXP C_plane_fit(SEXP g_, SEXP h_, SEXP tmax_, SEXP tx_, SEXP ty_, SEXP order_, SEXP small_);
SEXP C_plane_high(SEXP size_, SEXP neighbor_, SEXP above_);
SEXP C_plane_groups(SEXP u_, SEXP v_, SEXP gap_, SEXP factor_);
SEXP C_plane_climb(SEXP fn, SEXP env, SEXP u_, SEXP v_, SEXP scale_, SEXP maxit_, SEXP reltol_);

/* in modes.c */
SEXP C_find_modes(SEXP g, SEXP env, SEXP lower_, SEXP upper_, SEXP extra_, SEXP unit_,
                  SEXP near_, SEXP far_, SEXP set_);

static const R_CallMethodDef calls[] = {
    {"C_quad1d", (DL_FUNC) &C_quad1d, 10},
    {"C_inner", (DL_FUNC) &C_inner, 10},
    {"C_message", (DL_FUNC) &C_message, 1},
    {"C_plane_fit", (DL_FUNC) &C_plane_fit, 7},
    {"C_plane_high", (DL_FUNC) &C_plane_high, 3},
    {"C_plane_groups", (DL_FUNC) &C_plane_groups, 4},
    {"C_plane_climb", (DL_FUNC) &C_plane_climb, 7},
    {"C_find_modes", (DL_FUNC) &C_find_modes, 9},
    {NULL, NULL, 0}
};

void R_init_safequad(DllInfo *dll)
{
    make_tables();
    spent_symbol = install("safequad.spent");
    R_registerRoutines(dll, NULL, calls, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}

void R_unload_safequad(DllInfo *dll)
{
    (void) dll;
    for (int i = 0; i < cc_used; i++) free(cc_slot[i].fr);
    cc_used = 0;
}
