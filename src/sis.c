/* SIS lattice attack: estimator/sis_lattice.py (and SIS.estimate() for the lattice attack) */
#include "internal.h"

#include <float.h>
#include <string.h>

/* ---- ReductionCost.beta: block size for a root-Hermite factor --------------------------- */

static double delta_minus(double beta, void *ctx) { return le_delta_raw(beta) - *(const double *)ctx; }

/* ReductionCost._beta_simple */
static double beta_simple(double delta)
{
    double beta = 40;
    while (le_delta_raw(2 * beta) > delta) beta *= 2;
    while (le_delta_raw(beta + 10) > delta) beta += 10;
    while (le_delta_raw(beta) >= delta) beta += 1;
    return beta;
}

/* ReductionCost._beta_find_root: Sage's find_root(f, 40, 2^16) on f(beta) = delta(beta) - delta */
static double beta_find_root(double delta)
{
    const double lo = 40, hi = 65536, rtol = 0x1p-50;
    if (le_delta_raw(40) < delta) return 40;
    double a = lo, b = hi, ctxd = delta;
    double left = delta_minus(a, &ctxd), right = delta_minus(b, &ctxd);
    bool failed = false;
    double root = 0;
    if (left > 0 && right > 0) {
        double val, s = le_fminbound(delta_minus, &ctxd, a, b, 1.48e-08, 500, &val);
        if (val > 0) {
            if (val < rtol) root = s;
            else failed = true;                 /* RuntimeError: no zero on the interval */
        } else {
            a = s;
        }
    } else if (left < 0 && right < 0) {
        failed = true;                          /* cannot happen: delta(40) >= delta here */
    }
    if (!failed && root == 0) {
        int status;
        double x = le_brentq(delta_minus, &ctxd, a, b, 10e-13, rtol, 500, &status);
        if (status != 0) failed = true;
        else if (fabs(delta_minus(x, &ctxd)) > fmax(fabs(x * rtol * (right - left) / (b - a)), 1e-6)) failed = true;
        else root = x;
    }
    if (failed) {
        if (delta < le_delta_raw(hi)) return INFINITY;     /* _beta_unbracketed */
        return beta_simple(delta);
    }
    return ceil(root - 1e-8);
}

/* ---- Euclidean norm --------------------------------------------------------------------- */

/* SISLattice.cost_euclidean; the error is set where the reference raises */
static le_cost sis_euclidean(const le_sis_params *p, le_rc model, const char **error)
{
    double log2q = p->lnq / M_LN2, n = (double)p->n, B = p->length_bound;
    if (B >= p->q) {
        *error = "ValueError: SIS trivially easy. Please set norm bound < q.";
        return le_cost_inf();
    }
    /* _opt_sis_d */
    double log_delta = le_log2(B) * le_log2(B) / (4 * n * log2q);
    double d = fmin(floor(sqrt(n * log2q / log_delta)), p->m);
    /* _solve_for_delta_euclidean */
    double delta = exp2((le_log2(B) - (n / d) * log2q) / (d - 1));
    double beta = delta >= 1 ? beta_find_root(delta) : INFINITY;
    bool possible = true;
    if (!(beta <= d)) {
        beta = d;
        possible = false;
    }
    /* lb = min(sqrt(n ln q), sqrt(d) q^(n/d)), compared in log space as the reference does */
    double log_A_sq = log(n * p->lnq);
    double log_B_sq = log(d) + 2 * (n / d) * p->lnq;
    double log_lb = log_A_sq <= log_B_sq ? 0.5 * log_A_sq : 0.5 * log_B_sq;
    bool predicate = log(B) > log_lb && possible;
    return le_cost_reduction(model, (int64_t)beta, (int64_t)d, predicate);
}

/* ---- infinity norm ---------------------------------------------------------------------- */

typedef struct {
    const le_sis_params *p;
    le_rc model;
    const char *error;      /* set where the reference raises */
} sis_ctx;

/* SISLattice.cost_infinity with the GSA shape */
static le_cost sis_cost_infinity(sis_ctx *c, int64_t beta, int64_t zeta)
{
    const le_sis_params *p = c->p;
    double B = p->length_bound, d = p->m, log2q = p->lnq / M_LN2;
    int64_t d_ = (int64_t)d - zeta;
    le_cost inf = le_cost_inf();
    inf.mem = INFINITY;
    if (d_ < beta) return inf;

    /* GSA on a rank-d_ lattice of volume q^n: log2 of the first Gram-Schmidt norm */
    double log2_r0_half = (d_ - 1) * le_log2(le_delta(beta)) + (double)p->n * log2q / d_;

    le_short_vectors sv = le_rc_short_vectors(c->model, beta, d_, NAN, NAN);
    if (sv.overflow && !le_corrected) {
        c->error = "OverflowError: (34, 'Result too large')";
        return le_cost_inf();
    }
    double bkz = le_rc_log2(c->model, beta, d_);

    double log2_sigma, coords;
    if (sqrt(d) * B <= p->q) {
        /* expected length rho * sqrt(r_0), spread over d_ coordinates */
        log2_sigma = le_log2(sv.rho) + log2_r0_half - 0.5 * le_log2(d_);
        coords = d_;
    } else {
        /* "Dilithium style": no q-vectors and no unit vectors under the GSA, so the whole
         * profile from index 0 is Gaussian */
        coords = fmax(d_, sv.sieve_dim);
        log2_sigma = log2_r0_half - 0.5 * le_log2(coords);
    }
    /* Pr[|x| <= B] per coordinate: 1 - 2 gaussian_cdf(0, sigma, -B), in 53-bit arithmetic */
    double sigma = exp2(log2_sigma);
    double cdf = 0.5 * (1 + erf(-B / (sqrt(2.0) * sigma)));
    double log_trial = le_log2(1 - 2 * cdf) * coords;
    double log2_prob = fmin(0, log_trial + sv.N);    /* expected number of solutions, at most 1 */

    le_cost r = le_cost_inf();
    r.rop = sv.cost;
    r.red = bkz;
    /* max(cost_red - bkz, 1e-100) on the plain values */
    r.sieve = sv.cost > bkz ? sv.cost + le_log2(-expm1((bkz - sv.cost) * M_LN2)) : le_log2(1e-100);
    if (r.sieve < le_log2(1e-100)) r.sieve = le_log2(1e-100);
    r.beta = beta;
    r.eta = sv.sieve_dim;
    r.zeta = zeta;
    r.d = d_;
    r.prob = log2_prob;
    if (isnan(log2_prob) || log2_prob == -INFINITY) return le_cost_inf();
    double rep = le_amplify_from_log2(0.99, log2_prob);
    r.rop += rep;
    r.red += rep;
    r.sieve += rep;
    r.repetitions = rep;
    return r;
}

/* SISLattice.cost_zeta: optimise beta below the Euclidean baseline's block size */
static le_cost sis_cost_zeta(sis_ctx *c, int64_t zeta, int64_t baseline_beta)
{
    const int64_t precision = 2;
    le_lm it;
    int64_t beta, lo, hi;
    if (!le_lm_init(&it, 40, baseline_beta + 1, precision)) {
        c->error = "ValueError: Incorrect bounds";
        return le_cost_inf();
    }
    while (!c->error && le_lm_next(&it, &beta)) le_lm_update(&it, sis_cost_infinity(c, beta, zeta));
    if (c->error) { le_lm_free(&it); return le_cost_inf(); }
    if (!it.has_best) {
        /* an empty search (baseline beta <= 41): the reference's neighborhood fails on None */
        le_lm_free(&it);
        c->error = "TypeError: unsupported operand type(s) for *: 'NoneType' and 'int'";
        return le_cost_inf();
    }
    le_lm_neighborhood(&it, &lo, &hi);
    for (beta = lo; !c->error && beta < hi; beta++) le_lm_update(&it, sis_cost_infinity(c, beta, zeta));
    le_cost cost = it.has_best ? it.best : le_cost_inf();
    le_lm_free(&it);
    return cost;
}

const char *le_sis_params_validate(const le_sis_params *p)
{
    if (p->n < 1) return "ValueError: n < 1";
    if (p->n > LE_MAX_N) return "ValueError: n above LE_MAX_N";
    if (isnan(p->lnq)) return "ValueError: the modulus q is not a number";
    if (p->lnq < M_LN2) return "ValueError: q < 2";      /* -INFINITY for q = 0 */
    if (isinf(p->lnq)) return "ValueError: the modulus q is not finite";
    if (isnan(p->m) || p->m < 1) return "ValueError: m < 1";
    if (isinf(p->m)) return "ValueError: m must be finite";
    if (p->m > (double)LE_MAX_N) return "ValueError: m above LE_MAX_N";
    if (p->m != floor(p->m)) return "ValueError: m is not an integer";
    if (p->m < (double)p->n) return "ValueError: m < n";
    if (isnan(p->length_bound) || p->length_bound <= 0)
        return "ValueError: the length bound must be positive";
    return NULL;
}

le_result le_sis_lattice(const le_sis_params *params, le_rc model)
{
    const char *bad = le_sis_params_validate(params);
    if (bad) return le_result_error(bad);
    const char *error = NULL;
    le_cost cost;
    if (!params->infinity_norm) {
        cost = sis_euclidean(params, model, &error);
        if (error) return le_result_error(error);
        return le_result_from_cost(cost);
    }
    if (params->length_bound >= (params->q - 1) / 2)
        return le_result_error("ValueError: SIS trivially easy. Please set norm bound < (q-1)/2.");

    /* step 0: baseline from the Euclidean estimate with the same bound */
    le_sis_params eu = *params;
    eu.infinity_norm = false;
    if (eu.length_bound == 1) eu.length_bound = 2;
    le_cost baseline = sis_euclidean(&eu, model, &error);
    if (error) return le_result_error(error);

    sis_ctx c = {params, model, NULL};
    le_lm it;
    int64_t zeta;
    if (!le_lm_init(&it, 0, (int64_t)params->m, 1)) return le_result_error("ValueError: Incorrect bounds");
    while (!c.error && le_lm_next(&it, &zeta)) le_lm_update(&it, sis_cost_zeta(&c, zeta, baseline.beta));
    cost = it.has_best ? it.best : le_cost_inf();
    le_lm_free(&it);
    if (c.error) return le_result_error(c.error);
    /* min(it.y, f(0)): the second only if strictly cheaper */
    le_cost c0 = sis_cost_zeta(&c, 0, baseline.beta);
    if (c.error) return le_result_error(c.error);
    if (c0.rop < cost.rop) cost = c0;
    return le_result_from_cost(cost);
}
