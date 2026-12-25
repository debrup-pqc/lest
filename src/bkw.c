/*
 * Coded-BKW: estimator/lwe_bkw.py.
 *
 * The reference evaluates the same formula in two ways. Inside the root search for ntest the
 * argument is a 53-bit Sage real, so everything is floating point. Everywhere else b, t2 and
 * ntest are integers, the expression stays symbolic and Sage takes its floor exactly (this is
 * what makes the reference slow). Totals converted with float() become inf above 2^1024, and
 * float(sigma / q) raises OverflowError for q >= 2^1024; both decide the reported status.
 */
#include "internal.h"

#include <stdio.h>
#include <stdlib.h>

typedef struct {
    const le_params *p;
    const char *error;      /* set where the reference raises */
    /* arguments of the ntest() root search */
    int64_t ell, t1, t2, b;
} bkw_ctx;

/* sigma_set = sqrt(q^(2 (1 - ell/ntest)) / 12), kept with the exponent it came from */
typedef struct {
    double s;               /* the value, if q^e fits a double */
    double e;               /* 2 (1 - ell/ntest) */
    bool big;               /* q^e is beyond double range (only reachable with Sage reals) */
} sigma_set;

/* floating-point evaluation (Sage reals have no exponent limit, so q^e may exceed a double) */
static sigma_set bkw_sigma_set(const bkw_ctx *c, double ell, double ntest)
{
    sigma_set r;
    r.e = 2 * (1 - ell / ntest);
    double v = pow(c->p->q, r.e);
    r.big = isinf(v) || isinf(c->p->q);
    r.s = sqrt(v / 12);
    return r;
}

/* CodedBKW.N in floating point: N_i of the i-th [N_i, b] linear code */
static double bkw_N(const bkw_ctx *c, int64_t i, const sigma_set *ss, int64_t b)
{
    double L;
    if (ss->big || i > 900) {
        /* log_q(12 sigma_set^2 / 2^i) without forming the huge numbers */
        L = ss->e - (double)i * M_LN2 / c->p->lnq;
    } else {
        double w = 12 * (ss->s * ss->s) / exp2((double)i);
        L = log(w) / log(c->p->q);
    }
    return floor((double)b / (1 - L / 2));
}

/*
 * CodedBKW.N for integer arguments, where the reference takes the floor of the exact value
 *     b / (ell/ntest + i log_q(2) / 2).
 * For q = 2^k this is a rational number and can be an integer, so it is computed in integers.
 */
static double bkw_N_exact(const bkw_ctx *c, int64_t i, int64_t ell, int64_t ntest, int64_t b)
{
    if (c->p->pow2_gap == -INFINITY) {
        long long k = llround(c->p->lnq / M_LN2);
        long long num = (long long)b * 2 * k * ntest, den = 2 * k * ell + (long long)i * ntest;
        return (double)(num / den);
    }
    return floor((double)b / ((double)ell / (double)ntest + (double)i * M_LN2 / (2 * c->p->lnq)));
}

/* ntop(ntest) = n - ncod - ntest - t1 b for a real ntest: the function whose root ntest() seeks */
static double bkw_ntop(double ntest, void *ctx)
{
    bkw_ctx *c = ctx;
    sigma_set ss = bkw_sigma_set(c, (double)c->ell, ntest);
    double ncod = 0;
    for (int64_t i = 1; i <= c->t2; i++) ncod += bkw_N(c, i, &ss, c->b);
    return (double)c->p->n - ncod - ntest - (double)(c->t1 * c->b);
}

static double bkw_neg_ntop(double ntest, void *ctx) { return -bkw_ntop(ntest, ctx); }

/*
 * Sage's find_root(f, a, b, rtol=0.1). Returns 0 with the root, 1 where it raises RuntimeError
 * (the caller then starts its scan at 2), 2 where another exception escapes.
 */
static int bkw_find_root(bkw_ctx *c, double a, double b, double *root)
{
    const double rtol = 0.1;
    double left = bkw_ntop(a, c), right = bkw_ntop(b, c);
    if (left > 0 && right > 0) {
        double val, s = le_fminbound(bkw_ntop, c, a, b, 1.48e-08, 500, &val);
        if (val > 0) {
            if (val < rtol) { *root = s; return 0; }
            return 1;
        }
        a = s;
    } else if (left < 0 && right < 0) {
        double val, s = le_fminbound(bkw_neg_ntop, c, a, b, 1.48e-08, 500, &val);
        val = -val;
        if (val < 0) {
            if (fabs(val) < rtol) { *root = s; return 0; }
            return 1;
        }
        a = s;
    }
    int status;
    double x = le_brentq(bkw_ntop, c, a, b, 10e-13, rtol, 100, &status);
    if (status == 1) { c->error = "ValueError: f(a) and f(b) must have different signs"; return 2; }
    if (status == 2) return 1;
    /* Sage raises NotImplementedError here, which is a RuntimeError and so is caught as well */
    if (fabs(bkw_ntop(x, c)) > fmax(fabs(x * rtol * (right - left) / (b - a)), 1e-6)) return 1;
    *root = x;
    return 0;
}

/* CodedBKW.ntest: number of coordinates left for hypothesis testing, aiming for ntop == 0 */
static int64_t bkw_ntest(bkw_ctx *c, int64_t ell, int64_t t1, int64_t t2, int64_t b)
{
    int64_t n = c->p->n;
    if (t1 * b >= n) return 0;
    c->ell = ell;
    c->t1 = t1;
    c->t2 = t2;
    c->b = b;

    int64_t start = 2;
    double root;
    int rc = bkw_find_root(c, 2, (double)(n - t1 * b + 1), &root);
    if (rc == 2) return 0;
    if (rc == 0) {
        start = lrint(root) - 1;            /* int(round(root)) - 1 */
        if (start < 2) start = 2;
    }
    int64_t ntest_min = 1;
    for (int64_t ntest = start; ntest < n - t1 * b + 1; ntest++) {
        if (fabs(bkw_ntop((double)ntest, c)) >= fabs(bkw_ntop((double)ntest_min, c))) break;
        ntest_min = ntest;
    }
    return ntest_min;
}

/* the reference converts some totals with float(): anything above the double range becomes inf */
static double float_overflow(double log2_v) { return log2_v >= 1024 ? INFINITY : log2_v; }

/* log2(2^a - x) for a plain number x */
static double log2_minus(double a, double x)
{
    if (a > 100) return a;
    return le_log2(exp2(a) - x);
}

/* CodedBKW.cost */
static le_cost bkw_cost(bkw_ctx *c, int64_t t2, int64_t b)
{
    const le_params *p = c->p;
    int64_t n = p->n;
    double log2q = p->lnq / M_LN2;
    le_cost cost = le_cost_inf();
    cost.rop = NAN;
    int64_t ell = b - 1;
    cost.b = b;
    cost.ell = ell;

    double lo = p->Xs.lo, hi = p->Xs.hi;
    if (p->Xs.gaussian_like && p->Xs.mean == 0) {
        lo = fmax(lo, -3 * p->Xs.stddev);
        hi = fmin(hi, 3 * p->Xs.stddev);
    }
    double zeta = hi - lo + 1;              /* base of the table size */

    /* CodedBKW.t1: codes with N_i <= b give no advantage over plain BKW steps */
    int64_t nt = bkw_ntest(c, ell, 0, t2, b);
    if (c->error) return cost;
    int64_t t1 = 0;
    for (int64_t i = 1; i <= t2; i++)
        if (bkw_N_exact(c, i, ell, nt, b) <= (double)b) t1++;
    if (b * t1 > n) t1 = n / b;
    t2 -= t1;
    cost.t1 = t1;
    cost.t2 = t2;

    int64_t ntest = bkw_ntest(c, ell, t1, t2, b);
    if (c->error) return cost;
    if (ntest == 0) {
        c->error = "UnboundLocalError: sigma_set is not defined when ntest == 0";
        return cost;
    }
    double *N = malloc((size_t)(t2 + 1) * sizeof *N);
    if (!N) {
        c->error = "out of memory";
        return cost;
    }
    double ncod = 0;
    for (int64_t i = 1; i <= t2; i++) {
        N[i] = bkw_N_exact(c, i, ell, ntest, b);
        ncod += N[i];
    }
    /* sigma_set^2 = q^(2 (1 - ell/ntest)) / 12 */
    double log2_sigma_set2 = 2 * (1 - (double)ell / (double)ntest) * log2q - le_log2(12);

    double ntot = ncod + (double)ntest;
    double ntop = fmax((double)n - ncod - (double)ntest - (double)(t1 * b), 0);
    cost.n_cod = (int64_t)ncod;
    cost.n_top = (int64_t)ntop;
    cost.n_test = ntest;

    /* Theorem 1: quantisation noise + addition noise */
    double se = p->Xe.stddev, sd = p->Xs.stddev;
    double log2_sigma_final = 0.5 * le_log2add((double)(t1 + t2) + 2 * le_log2(se),
                                               le_log2(sd * sd * ntot) + log2_sigma_set2);
    double log2_sigma = float_overflow(log2_sigma_final) + 0.5 * le_log2(2 * M_PI);
    double M_linear, M;
    if (log2_sigma - log2q > 4) {
        M = INFINITY;                       /* sigma > 16 q */
    } else if (isinf(p->q) && !le_corrected) {
        c->error = "OverflowError: int too large to convert to float";      /* float(sigma / q) */
        free(N);
        return cost;
    } else {
        M = le_amplify_sigma_log2(0.99, exp2(log2_sigma - log2q), &M_linear);
    }
    if (M == INFINITY) {
        cost.rop = INFINITY;
        cost.m = INFINITY;
        free(N);
        return cost;
    }

    /* X = (q^b - 1) / 2 samples are used up per step */
    double X = (double)b * log2q + log1p(-exp2(-(double)b * log2q)) / M_LN2 - 1;
    double m = le_log2add(le_log2((double)(t1 + t2)) + X, M);
    cost.m = float_overflow(m);

    double C0 = -INFINITY;
    if (!(p->Xs.stddev <= p->Xe.stddev)) {
        /* Equation (7) */
        double n_ = (double)(n - t1 * b);
        C0 = log2_minus(m, n_) + le_log2((double)(n + 1)) + le_log2(ceil(n_ / (double)(b - 1)));
    }

    /* Equation (8): m - i X = (t1 + t2 - i) X + M */
    double C1 = -INFINITY;
    for (int64_t i = 1; i <= t1; i++)
        C1 = le_log2add(C1, le_log2((double)(n + 1 - i * b))
                            + le_log2add(le_log2((double)(t1 + t2 - i)) + X, M));

    /* Equation (9) */
    double C2 = -INFINITY, cum = 0;
    for (int64_t i = 1; i <= t2; i++)
        C2 = le_log2add(C2, 2 + le_log2add(M, le_log2((double)i) + X) + le_log2(N[i]));
    C2 = float_overflow(C2);
    for (int64_t i = 1; i <= t2; i++) {
        cum += N[i];
        double term = le_log2(ntop + (double)ntest + cum) + le_log2add(M, le_log2((double)(i - 1)) + X);
        C2 = float_overflow(le_log2add(C2, float_overflow(term)));
    }
    free(N);

    /* Equations (10) and (11) */
    double guess = ntop * le_log2(2 * zeta + 1);
    double C3 = ntop > 0 ? M + le_log2(ntop) + guess : -INFINITY;
    double C4 = le_log2add(2 + M + le_log2((double)ntest),
                           guess + (double)(ell + 1) * log2q + le_log2((double)(ell + 1) * log2q + 1));

    double C = le_log2add(le_log2add(le_log2add(C0, C1), le_log2add(C2, C3)), C4);
    C -= ntop * le_log2(erf(zeta / sqrt(2 * se)));
    cost.rop = float_overflow(C);
    cost.mem = le_log2((double)(t1 + t2)) + (double)b * log2q;
    return cost;
}

/* smallerf of CodedBKW.b: cheaper, and not trading enough samples for too many */
static bool bkw_smaller(const le_cost *x, const le_cost *best, void *ctx)
{
    double pm = ((const le_params *)ctx)->m;
    double log2_pm = le_log2(pm);
    return x->rop <= best->rop && !(best->m <= log2_pm && log2_pm < x->m);
}

/* CodedBKW.b: search over the table size q^b and the number of coded steps t2 */
static le_cost bkw_b(bkw_ctx *c)
{
    const le_params *p = c->p;
    double log2q = p->lnq / M_LN2;
    if (le_corrected && p->ceil_log2q > 0) {
        /* exact ceil(log2 q) */
    } else if (p->pow2_gap != -INFINITY && p->pow2_gap < -244) {
        c->error = "ValueError: cannot compute ceil(log(q)/log(2)) using 256 bits of precision";
        return le_cost_inf();
    }
    int64_t b_max = le_corrected && p->ceil_log2q > 0 ? 3 * p->ceil_log2q
               : 3 * (int64_t)(p->pow2_gap == -INFINITY ? round(log2q) : ceil(log2q));

    le_lm it_b, it_t2;
    int64_t b, t2;
    le_lm_init(&it_b, 2, b_max, 1);
    it_b.smaller = bkw_smaller;
    it_b.smaller_ctx = (void *)p;
    while (!c->error && le_lm_next(&it_b, &b)) {
        int64_t t2_max = p->n / b > 3 ? p->n / b : 3;
        le_lm_init(&it_t2, 2, t2_max, 1);
        it_t2.smaller = bkw_smaller;
        it_t2.smaller_ctx = (void *)p;
        while (!c->error && le_lm_next(&it_t2, &t2))
            le_lm_update(&it_t2, bkw_cost(c, t2, b));
        le_lm_update(&it_b, it_t2.best);
        le_lm_free(&it_t2);
    }
    le_cost best = it_b.best;
    le_lm_free(&it_b);
    return best;
}

/* LWEParameters.amplify_m: build 2^log2_m samples from sums of k of the given ones */
static bool bkw_amplify_m(bkw_ctx *c, const le_params *orig, double log2_m, le_params *out)
{
    *out = *orig;
    if (log2_m <= le_log2(orig->m) || isinf(orig->m)) return true;
    if (orig->Xe.mean != 0) {
        c->error = "NotImplementedError: Amplifying for \u03bc\u22600 not implemented.";
        return false;
    }
    if (isinf(log2_m)) {
        /* the reference reaches ceil(log(m, 2.0)) with m = oo, and Sage's ceil raises */
        c->error = "ValueError: Calling ceil() on infinity or NaN";
        return false;
    }
    int64_t kmax = (int64_t)ceil(log2_m);
    for (int64_t k = 0; k < kmax; k++) {
        /* binomial(m, k) 2^k - 1 >= target */
        double have = (lgamma(orig->m + 1) - lgamma(k + 1.0) - lgamma(orig->m - k + 1)) / M_LN2 + (double)k;
        if (log2_minus(have, 1) >= log2_m) {
            le_nd Xe = le_nd_gaussian(sqrt((double)k) * orig->Xe.stddev);
            out->Xe = Xe;
            out->m = log2_m < 62 ? ceil(exp2(log2_m)) : exp2(log2_m);
            return true;
        }
    }
    c->error = "NotImplementedError: Cannot amplify using {+1,-1} additions.";
    return false;
}

le_result le_coded_bkw(const le_params *params)
{
    le_params p = *params;
    const char *bad = le_params_prepare(&p);
    if (bad) return le_result_error(bad);

    le_params cur = p;
    for (int round = 0; round < 64; round++) {
        bkw_ctx c = {&cur, NULL, 0, 0, 0, 0};
        le_cost best = bkw_b(&c);
        if (c.error) return le_result_error(c.error);
        if (!(best.m > le_log2(cur.m))) {
            le_result r;
            r.cost = best;
            r.error[0] = 0;
            r.status = best.rop < INFINITY ? LE_OK : LE_INF;
            return r;
        }
        /* not enough samples: amplify the original instance to what the best attack needs */
        if (!bkw_amplify_m(&c, &p, best.m, &cur)) return le_result_error(c.error);
    }
    return le_result_error("sample amplification did not settle");
}
