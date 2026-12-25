/* Dual attack: estimator/lwe_dual.py (DualHybrid with zeta = 0 and the distinguisher as solver) */
#include "internal.h"

#include <stdio.h>

typedef struct {
    le_cost cost;
    const char *error;      /* set where the reference raises */
} dual_eval;

/* DualHybrid.cost(solver=distinguish, zeta=0, h1=0, t=0) */
static dual_eval dual_cost(const le_params *p, le_rc model, int64_t beta)
{
    const double success_probability = 0.99;
    dual_eval r = {le_cost_inf(), NULL};
    double ld = log(le_delta(beta));

    /* only the scaling factor matters here and d is not known yet: 2*beta is a dummy d */
    double rho = le_rc_short_vectors(model, beta, 2 * beta, NAN, NAN).rho;

    /* dual_reduce: with zeta = 0 the whole secret goes to the lattice part */
    if (le_nd_is_sparse(&p->Xs)) {
        if (!p->Xs.sparse_ternary) {
            r.error = "NotImplementedError: Unknown how to exploit sparsity of Xs";
            return r;
        }
        if (le_nd_hamming_weight(&p->Xs) == 0) {
            r.error = "NotImplementedError: zero-weight sparse secret";
            return r;
        }
    }
    double n = p->n, ss = p->Xs.stddev;
    double lnc = log(ss) + p->lnq - log(p->Xe.stddev);
    double m_ = fmax(1, ceil(sqrt(n * lnc / ld)) - n);
    m_ = fmin(p->m, m_);
    double d = m_ + n;
    /* sigma_ = rho * stddev * delta^d / c^(m_/d): noise rate of the 0-dimensional instance */
    double sigma_ = exp(log(rho) + log(ss) + d * ld - (m_ / d) * lnc);

    /* distinguish(): number of samples to tell the reduced instance from uniform */
    double m_linear;
    double m_dist = le_amplify_sigma_log2(success_probability, sqrt(2 * M_PI) * sigma_, &m_linear);
    r.cost.rop = m_dist > 10000 ? INFINITY : m_dist;    /* Cost.sanity_check */
    r.cost.mem = r.cost.m = m_dist;
    r.cost.beta = beta;
    if (r.cost.rop == INFINITY || r.cost.m == INFINITY) return r;

    le_short_vectors sv = le_rc_short_vectors(model, beta, (int64_t)d, m_dist, m_linear);
    r.cost.rop = le_log2add(r.cost.rop, sv.cost);
    /* storing N dual vectors with sieve_dim coefficients each */
    r.cost.mem = le_log2add(r.cost.mem, le_log2(sv.sieve_dim) + sv.N);
    r.cost.m = le_log2(m_);
    r.cost.d = (int64_t)d;
    r.cost.repetitions = 0;     /* a zeta = 0 split always succeeds: one repetition */
    return r;
}

le_result le_dual(const le_params *p, le_rc model)
{
    /* the reference's plain dual() calls DualHybrid.optimize_blocksize directly, which does not
     * normalise the instance, so this only validates */
    const char *bad = le_params_validate(p);
    if (bad) return le_result_error(bad);
    const int64_t opt_step = 8;
    int64_t max_beta = (int64_t)fmax(fmin(p->m, LE_MAX_BETA), 40 + opt_step);

    le_lm it;
    int64_t beta, lo, hi;
    const char *error = NULL;
    le_lm_init(&it, 40, max_beta, opt_step);
    while (!error && le_lm_next(&it, &beta)) {
        dual_eval e = dual_cost(p, model, beta);
        error = e.error;
        le_lm_update(&it, e.cost);
    }
    le_lm_neighborhood(&it, &lo, &hi);
    for (beta = lo; !error && beta < hi; beta++) {
        dual_eval e = dual_cost(p, model, beta);
        error = e.error;
        le_lm_update(&it, e.cost);
    }
    le_cost cost = it.best;
    le_lm_free(&it);
    if (error) return le_result_error(error);

    le_result r;
    r.cost = cost;
    r.error[0] = 0;
    r.status = cost.rop < INFINITY ? LE_OK : LE_INF;
    return r;
}
