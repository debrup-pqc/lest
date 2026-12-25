/*
 * SIS large_norm: the attack of [C:DucEspPos23] on q-ary lattices, estimator/sis_large_norm.py,
 * on the Z-shape (ZGSA) basis profile of simulator.py that SIS.estimate() gives it.
 */
#include "internal.h"

#include <stdio.h>
#include <stdlib.h>

/* ---- ZGSA (simulator.ZGSA), tau = False, xi = 1 ------------------------------------------ */

static double ball_log_vol(double n)
{
    return (n / 2.) * log(M_PI) - lgamma(n / 2. + 1);
}

static double zgsa_log_gh(int64_t d)
{
    if (d < 49) return le_gh_const(d);
    return 1. / d * (0 - ball_log_vol(d));
}

static double zgsa_delta(int64_t k)
{
    return exp(zgsa_log_gh(k) / (k - 1));
}

static double zgsa_slope(int64_t beta)
{
    if (beta <= 60) return le_small_slope(beta);
    if (beta <= 70) {
        double ratio = (70 - beta) / 10.;
        return ratio * le_small_slope(60) + (1. - ratio) * 2 * log(zgsa_delta(70));
    }
    return 2 * log(zgsa_delta(beta));
}

static int desc(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return x < y ? 1 : x > y ? -1 : 0;
}

/* squared Gram-Schmidt norms of ZGSA(d, n, q, beta, xi=1, tau=False): d - n q-vectors */
static void zgsa(double *L, int64_t d, int64_t n, double lnq, int64_t beta)
{
    int64_t num_q = d - n;
    for (int64_t i = 0; i < d; i++) L[i] = i < num_q ? lnq : 0.0;
    double slope = zgsa_slope(beta);
    double diff = slope / 2.;
    for (int64_t i = 0; i < num_q; i++) {
        if (diff > (lnq - 0.0) / 2.) break;
        int64_t low = num_q - i - 1, high = num_q + i;
        if (low >= 0) L[low] = (lnq + 0.0) / 2. + diff;
        if (high < d) L[high] = (lnq + 0.0) / 2. - diff;
        diff += slope;
    }
    qsort(L, (size_t)d, sizeof *L, desc);
    for (int64_t i = 0; i < d; i++) L[i] = exp(2 * L[i]);
}

/* ---- log2_lift_proportion: the saddle-point count -------------------------------------- */

typedef struct { double h, a; int64_t n_q; } lift_ctx;

static void derivatives(double t, double h, double *I0, double *mean, double *var)
{
    double s = -t, i0, i2, i4;
    if (s < 1e-8) {
        i0 = h;
        i2 = pow(h, 3) / 3;
        i4 = pow(h, 5) / 5;
    } else {
        double decay = exp(-s * h * h);
        i0 = sqrt(M_PI / s) / 2 * erf(h * sqrt(s));
        i2 = (i0 - h * decay) / (2 * s);
        i4 = (3 * i2 - pow(h, 3) * decay) / (2 * s);
    }
    *I0 = i0;
    *mean = i2 / i0;
    *var = i4 / i0 - (i2 / i0) * (i2 / i0);
}

static double saddle_eq(double x, void *ctx)
{
    const lift_ctx *c = ctx;
    double I0, mean, var;
    derivatives(x, c->h, &I0, &mean, &var);
    return c->n_q * mean - c->a;
}

/* returns false where brentq raises (no sign change) */
static bool log2_lift_proportion(int64_t n_q, double sq_radius, double q, double *out)
{
    double a = sq_radius, h = q / 2.0;
    if (a >= n_q * h * h / 3) { *out = 0; return true; }
    if (a < 1) { *out = -n_q * (log(q) / log(2.0)); return true; }
    lift_ctx c = {h, a, n_q};
    int status;
    double t = le_brentq(saddle_eq, &c, -(2.0 * n_q / a + 50), 0.0, 2e-12, 8.881784197001252e-16, 100, &status);
    if (status == 1) return false;
    double I0, mean, var;
    derivatives(t, h, &I0, &mean, &var);
    if (var <= 0) { *out = 0; return true; }
    double ln_p = n_q * (log(I0) - log(h)) - t * a - log(-t) - log(2 * M_PI * n_q * var) / 2;
    *out = fmin(0.0, ln_p) / log(2.0);
    return true;
}

/* ---- the attack ---------------------------------------------------------------------- */

typedef struct {
    const le_sis_params *p;
    le_rc model;
    double *L;
    const char *error;
} ln_ctx;

/* SISLargeNorm.cost for one block size */
static le_cost ln_cost(ln_ctx *c, int64_t beta)
{
    const le_sis_params *p = c->p;
    int64_t d = (int64_t)p->m;
    if (beta > d) return le_cost_inf();
    zgsa(c->L, d, d - p->n, p->lnq, beta);
    /* q-vectors left at the head of the basis */
    if (!(fabs(sqrt(c->L[0]) - p->q) < 1e-6)) return le_cost_inf();
    int64_t n_q = d;
    for (int64_t i = 0; i < d; i++)
        if (c->L[i] < c->L[0]) { n_q = i; break; }
    int64_t sieve_dim = beta < d - n_q ? beta : d - n_q;

    /* terminal sieve database (Sect. 3.4), then on-the-fly lifting (Sect. 4) */
    const double proj[2] = {sqrt(4.0 / 3) * p->q, sqrt(2.0) * p->q};
    const double dens[2] = {le_log2(4.0 / 3) / 2, le_log2(3.0 / 2) / 2};
    bool any = false;
    double log2_solutions = 0;
    for (int k = 0; k < 2; k++) {
        if (proj[k] >= p->length_bound) continue;
        double sq_radius = floor(p->length_bound * p->length_bound - proj[k] * proj[k]);
        double lp;
        if (!log2_lift_proportion(n_q, sq_radius, p->q, &lp)) {
            c->error = "ValueError: f(a) and f(b) must have different signs";
            return le_cost_inf();
        }
        double l2 = dens[k] * sieve_dim + lp;
        log2_solutions = any ? fmax(log2_solutions, l2) : l2;
        any = true;
    }
    if (!any) return le_cost_inf();
    double log2_prob = fmin(0, log2_solutions);

    double cost_red = le_rc_sieve_cost(c->model, beta, d, sieve_dim);
    double bkz = le_rc_log2(c->model, beta, d);
    double sieve = cost_red > bkz ? le_log2(exp2(cost_red - bkz) - 1) + bkz : le_log2(1e-100);
    if (isnan(log2_prob) || log2_prob == -INFINITY) return le_cost_inf();
    double rep = le_amplify_from_log2(0.99, log2_prob);

    le_cost r = le_cost_inf();
    r.rop = cost_red + rep;
    r.red = bkz + rep;
    r.sieve = sieve + rep;
    r.beta = beta;
    r.eta = sieve_dim;
    r.ell_q = n_q + 1;
    r.d = d;
    r.prob = log2_prob;
    r.repetitions = rep;
    return r;
}

le_result le_sis_large_norm(const le_sis_params *p, le_rc model)
{
    const char *bad = le_sis_params_validate(p);
    if (bad) return le_result_error(bad);
    if (p->infinity_norm)
        return le_result_error("NotImplementedError: This attack is only available for the euclidean norm.");
    if (p->length_bound <= p->q) return le_result_from_cost(le_cost_inf());

    int64_t d = (int64_t)p->m;
    ln_ctx c = {p, model, malloc(sizeof(double) * (size_t)(d > 0 ? d : 1)), NULL};
    if (!c.L) return le_result_error("out of memory");
    int64_t stop = d < LE_MAX_BETA ? d : LE_MAX_BETA;
    le_lm it;
    if (!le_lm_init(&it, 40, stop, 2)) {
        free(c.L);
        char msg[96];
        snprintf(msg, sizeof msg, "ValueError: Incorrect bounds 40 > %" PRId64 ".", stop);
        return le_result_error(msg);
    }
    int64_t beta, lo, hi;
    while (!c.error && le_lm_next(&it, &beta)) le_lm_update(&it, ln_cost(&c, beta));
    le_lm_neighborhood(&it, &lo, &hi);
    for (beta = lo; !c.error && beta < hi; beta++) le_lm_update(&it, ln_cost(&c, beta));
    le_cost cost = it.has_best ? it.best : le_cost_inf();
    le_lm_free(&it);
    free(c.L);
    if (c.error) return le_result_error(c.error);
    char err[160];
    if (!le_cost_sanity_check(&cost, err, sizeof err)) return le_result_error(err);
    return le_result_from_cost(cost);
}
