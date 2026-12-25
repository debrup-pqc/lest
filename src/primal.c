/* Primal attacks: estimator/lwe_primal.py (uSVP and BDD, GSA shape model) */
#include "internal.h"

#include <stdint.h>

#include <stdlib.h>

static double xi_factor(const le_nd *Xs, const le_nd *Xe)
{
    return Xs->stddev < Xe->stddev ? Xe->stddev / Xs->stddev : 1.0;
}

/* Bai-Galbraith: a larger embedding dimension is available when the secret is small */
static double embedding_m(const le_params *p)
{
    return p->Xs.stddev <= p->Xe.stddev ? p->m + p->n : p->m;
}

/* ---- uSVP ----------------------------------------------------------------------------- */

/* PrimalUSVP._solve_for_d: smallest d in [n, m] satisfying the uSVP condition, or -1 for oo */
static int64_t usvp_solve_for_d(const le_params *p, double m, int64_t beta, double tau, double xi)
{
    double ld = log(le_delta(beta));
    double se = p->Xe.stddev, n = p->n;
    double a = -ld;
    /* tau = 0 stands for tau = False: a homogeneous instance, no embedding row */
    double C = tau == 0 ? log(se * se * (beta - 1)) / 2.0 : log(se * se * (beta - 1) + tau * tau) / 2.0;
    double c = tau == 0 ? n * log(xi) - (n + 1) * p->lnq : log(tau) + n * log(xi) - (n + 1) * p->lnq;
    double b = ld * (2 * beta - 1) + p->lnq - C;
    if (a * n * n + b * n + c >= 0) return p->n;
    double disc = b * b - 4 * a * c;
    if (disc < 0) return -1;
    double d1 = (-b + sqrt(disc)) / (2 * a);
    double d2 = (-b - sqrt(disc)) / (2 * a);
    if (a > 0) return (int64_t)fmin(m, ceil(d2));
    if (n <= d1) return (int64_t)fmin(m, ceil(d1));
    return -1;
}

/* PrimalUSVP.cost_gsa */
static le_cost usvp_cost_gsa(const le_params *p, le_rc model, int64_t beta, double m)
{
    double ld = log(le_delta(beta));
    double xi = xi_factor(&p->Xs, &p->Xe);
    double tau = p->homogeneous ? 0 : p->Xe.stddev, se = p->Xe.stddev;

    int64_t d = usvp_solve_for_d(p, m, beta, tau, xi);
    if (d < 0) return le_cost_inf();
    if (d < beta) d = beta;
    if (d == beta && d < m) d += 1;

    double lhs, rhs;
    if (p->homogeneous) {
        lhs = log(sqrt(se * se * (beta - 1)));
        rhs = ld * (2 * beta - d - 1) + (log(xi) * p->n + p->lnq * (d - p->n - 1)) / d;
    } else {
        lhs = log(sqrt(se * se * (beta - 1) + tau * tau));
        rhs = ld * (2 * beta - d - 1) + (log(tau) + log(xi) * p->n + p->lnq * (d - p->n - 1)) / d;
    }
    return le_cost_reduction(model, beta, d, lhs <= rhs);
}

le_cost le_usvp_gsa(const le_params *p, le_rc model)
{
    double m = embedding_m(p);
    const int64_t precision = 5;
    int64_t max_beta = (int64_t)fmax(fmin(LE_MAX_BETA, m), 40 + precision);

    le_lm it;
    le_lm_init(&it, 40, max_beta, precision);
    int64_t beta, lo, hi;
    while (le_lm_next(&it, &beta))
        le_lm_update(&it, usvp_cost_gsa(p, model, beta, m));
    le_lm_neighborhood(&it, &lo, &hi);
    for (beta = lo; beta < hi; beta++)
        le_lm_update(&it, usvp_cost_gsa(p, model, beta, m));
    le_cost cost = it.best;
    le_lm_free(&it);
    return cost;
}

le_result le_primal_usvp(const le_params *params, le_rc model)
{
    le_params p = *params;
    const char *bad = le_params_prepare(&p);
    if (bad) return le_result_error(bad);
    return le_result_from_cost(le_usvp_gsa(&p, model));
}

/* ---- BDD (primal hybrid with zeta = 0, no MITM, no Babai-only) --------------------------- */

static double ball_log_vol(double n)
{
    return (n / 2.0) * log(M_PI) - lgamma(n / 2.0 + 1);
}

/* PrimalHybrid.svp_dimension_gsa; a homogeneous instance (NTRU) has no embedding row tau */
static int64_t svp_dimension_gsa(int64_t d, double log_total_vol, double log_delta, double stddev, bool homogeneous)
{
    double tau = stddev;
    int64_t min_i = d > 4096 ? d - 1754 : 0;
    if (homogeneous) {
        for (int64_t i = min_i; i < d; i++) {
            double n = d - i;
            double log_projected_vol = (double)(d - i) / d * log_total_vol - (double)i * (d - i) * log_delta;
            double log_gh = 1.0 / n * (2 * log_projected_vol - 2 * ball_log_vol(n));
            if (log_gh < log(stddev * stddev * (d - i))) return d - (i - 1);
        }
        return 2;
    }
    for (int64_t i = min_i; i < d; i++) {
        double n = d - i + 1;
        double log_projected_vol = (double)(d - i) / d * log_total_vol - (double)i * (d - i) * log_delta;
        double log_vol = 2 * log_projected_vol + 2 * log(tau);
        double log_gh = 1.0 / n * (log_vol - 2 * ball_log_vol(n));
        if (log_gh < log(stddev * stddev * (d - i) + tau * tau)) return d - (i - 1) + 1;
    }
    return 2;
}

/* prob.babai on the first k squared Gram-Schmidt norms of the GSA profile (given as log2) */
typedef struct {
    double p;               /* the value as the reference computes it (faithful mode) */
    double log2p;           /* its log2; in corrected mode computed directly and accurately */
} babai_prob;

static babai_prob babai_probability(int64_t k, int64_t d, double log2_delta, double log2_vol, double norm)
{
    double denom = (2 * norm) * (2 * norm);
    double log2_denom = le_log2(denom);
    double a = (k - 1) / 2.0;
    babai_prob r = {1.0, 0.0};
    if (le_corrected) {
        /* each factor is 1 - I_(1-t)(a, 1/2) = I_t(1/2, a), t = r_i / denom: take the upper tail
         * directly, summing logs, instead of 1 - cdf in double precision */
        for (int64_t i = 0; i < k; i++) {
            double r_log = (d - 1 - 2 * i) * log2_delta + log2_vol / d;
            double t = exp2(2 * r_log - log2_denom);
            if (t >= 1) continue;
            r.log2p += le_ln_beta_inc(t, 0.5, a) / M_LN2;
            if (r.log2p == -INFINITY) break;
        }
        r.p = exp2(r.log2p);
        return r;
    }
    double prob = 1.0;
    for (int64_t i = 0; i < k; i++) {
        double r_log = (d - 1 - 2 * i) * log2_delta + log2_vol / d;
        double x = 1 - exp2(2 * r_log - log2_denom);
        if (x <= 0) continue;                   /* cdf = 0, factor 1 */
        prob *= 1 - le_beta_cdf(x, a, 0.5);
        if (prob == 0) break;
    }
    r.p = prob;
    r.log2p = le_log2(prob);
    return r;
}

/*
 * PrimalHybrid.cost for zeta = 0, babai = False, mitm = False, i.e. one guess that hits with
 * probability 1. d_in < 0 means "d = None": pick the dimension from the formula.
 */
static le_cost bdd_cost(const le_params *p, le_rc model, int64_t beta, double m, int64_t d_in)
{
    if (m < beta) return le_cost_inf();
    if (d_in >= 0 && d_in < beta) return le_cost_inf();

    double xi = xi_factor(&p->Xs, &p->Xe);
    double delta = le_delta(beta);
    double n = p->n, se = p->Xe.stddev;
    int64_t d = d_in;
    if (d < 0) {
        double opt = ceil(sqrt(n * (p->lnq - log(xi)) / log(delta)));
        d = (int64_t)fmax(beta, fmin(opt, m));
    }

    le_cost bkz = le_cost_reduction(model, beta, d, true);

    double log_vol = (d - n) * p->lnq + n * log(xi);
    int64_t svp_dim = svp_dimension_gsa(d, log_vol, log(delta), se, p->homogeneous);
    int64_t eta = p->homogeneous ? svp_dim : svp_dim - 1;
    if (eta > d) return le_cost_inf();

    /* one SVP call in rank eta + 1, plus the lift */
    double lift = fmax(d - eta, 1);
    double svp = le_log2add(le_rc_log2(model, svp_dim, svp_dim), 2 * le_log2(lift));

    int64_t k = d - eta;
    double log2_vol = (p->lnq * (d - n) + log(xi) * n) / M_LN2;
    babai_prob prob = babai_probability(k, d, le_log2(delta), log2_vol, sqrt((double)k) * se);
    if (prob.log2p == -INFINITY || isnan(prob.log2p)) return le_cost_inf();

    double rep = le_corrected ? le_amplify_from_log2(0.99, prob.log2p) : le_amplify_log2(0.99, prob.p);
    le_cost c = le_cost_inf();
    /* the reference adds bkz + svp in 53-bit arithmetic first, then multiplies by the repetitions */
    le_cost_set_sum(&c, bkz.rop, svp);
    c.rop += rep;
    c.rop_low += rep;
    c.red = bkz.rop + rep;
    c.svp = svp + rep;
    c.beta = beta;
    c.eta = eta;
    c.d = d;
    return c;
}

le_result le_primal_bdd(const le_params *params, le_rc model)
{
    le_params p = *params;
    const char *bad = le_params_prepare(&p);
    if (bad) return le_result_error(bad);
    double m = embedding_m(&p);

    /* step 0: the uSVP estimate bounds the block size */
    le_cost baseline = le_usvp_gsa(&p, model);
    char err[160];
    if (!le_cost_sanity_check(&baseline, err, sizeof err)) return le_result_error(err);
    int64_t max_beta = baseline.rop == INFINITY ? LE_MAX_BETA : baseline.beta;

    /* step 1: optimise beta */
    const int64_t precision = 2;
    le_lm it;
    int64_t x, lo, hi;
    if (!le_lm_init(&it, 40, max_beta + precision, precision))
        return le_result_error("ValueError: Incorrect bounds");
    while (le_lm_next(&it, &x))
        le_lm_update(&it, bdd_cost(&p, model, x, m, -1));
    le_lm_neighborhood(&it, &lo, &hi);
    for (x = lo; x < hi; x++)
        le_lm_update(&it, bdd_cost(&p, model, x, m, -1));
    le_cost cost = it.best;
    le_lm_free(&it);

    /* step 2: optimise d */
    if (cost.rop < INFINITY) {
        int64_t beta = cost.beta;
        if (!le_lm_init(&it, p.n, cost.d + 1, 1))
            return le_result_error("ValueError: Incorrect bounds");
        while (le_lm_next(&it, &x))
            le_lm_update(&it, bdd_cost(&p, model, beta, m, x));
        cost = it.best;
        le_lm_free(&it);
    }
    return le_result_from_cost(cost);
}

/* ---- primal hybrid: guess zeta coordinates, BDD on the rest ---------------------------- */

static double log2_binomial(double n, double k)
{
    if (k < 0 || k > n) return -INFINITY;
    return (lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)) / M_LN2;
}

/* prob.mitm_babai_probability on the GSA profile: log2 of the "e-admissibility" probability */
static double mitm_babai_log2(int64_t d, double log2_delta, double log2_vol, double stddev)
{
    /*
     * log2 of erf(x) - (1 - exp(-x^2)) / (x sqrt(pi)) for tiny x. Sage evaluates the factor at
     * 53 bits like this, but over reals with an unbounded exponent, so x itself never
     * disappears. Here it is a double: once r_i is small enough that x underflows to zero the
     * expression becomes 0/0, and the NaN would be read as "this block size is infeasible",
     * which is how the reference's *other* NaN (GSL's beta CDF, docs/reference-defects.md item
     * 2) must be read -- but not this one, where the reference has an ordinary tiny
     * probability. At 53 bits exp(-x^2) is exactly 1 and erf(x) is exactly 2x/sqrt(pi) long
     * before that point, so the factor is 2x/sqrt(pi) and its log2 is this, with no underflow.
     */
    /* both loop-invariant, and the second is only needed on the branch that underflows */
    const double log2_tiny = le_log2(2 / sqrt(M_PI)) - le_log2(stddev) - 0.5;
    double sum = 0;
    for (int64_t i = 0; i < d; i++) {
        double r_log = (d - 1 - 2 * i) * log2_delta + log2_vol / d;
        double x = exp2(r_log - 0.5) / stddev;          /* sqrt(r_i / 2) / stddev */
        if (x > 0) sum += le_log2(erf(x) - (1 - exp(-x * x)) / (x * sqrt(M_PI)));
        else sum += r_log + log2_tiny;
    }
    return sum;
}

typedef struct {
    const le_params *p;
    le_rc model;
    double m;               /* samples available to the embedding */
    bool babai, mitm;
    int64_t max_beta;
    int64_t hw;                /* Hamming weight of the secret */
    le_cost *cache;         /* cost_zeta by zeta */
    bool *cached;
    const char *error;      /* set if an allocation failed; the result is then an error */
} hybrid_ctx;

/* PrimalHybrid.beta_params: everything about BKZ-beta that does not depend on the search space */
typedef struct {
    bool done, feasible;
    int64_t d, eta;
    double bkz, svp;            /* log2 */
    double babai, log2_babai, log2_mitm;
} beta_params;

static beta_params hybrid_beta_params(const hybrid_ctx *h, int64_t beta, int64_t zeta)
{
    const le_params *p = h->p;
    beta_params bp = {true, false, 0, 0, 0, 0, 0, 0, 0};
    if (h->m - zeta < beta) return bp;

    double xi = xi_factor(&p->Xs, &p->Xe);
    double delta = le_delta(beta);
    double nz = p->n - zeta, se = p->Xe.stddev;
    double opt = ceil(sqrt(nz * (p->lnq - log(xi)) / log(delta)));
    int64_t d = (int64_t)fmax(beta, fmin(opt, h->m - zeta));

    double log2_vol = (p->lnq * (d - nz) + log(xi) * nz) / M_LN2;
    double log2_delta = le_log2(delta);

    bp.d = d;
    bp.bkz = le_rc_log2(h->model, beta, d);
    if (h->babai) {
        bp.eta = 2;
        bp.svp = 2 * le_log2(fmax(d, 1));
        babai_prob b = babai_probability(d, d, log2_delta, log2_vol, sqrt((double)d) * se);
        bp.babai = b.p;
        bp.log2_babai = b.log2p;
    } else {
        double log_vol = (d - nz) * p->lnq + nz * log(xi);
        int64_t svp_dim = svp_dimension_gsa(d, log_vol, log(delta), se, p->homogeneous);
        bp.eta = p->homogeneous ? svp_dim : svp_dim - 1;
        if (bp.eta > d) return bp;
        /* one SVP call in rank eta + 1, plus the lift */
        bp.svp = le_log2add(le_rc_log2(h->model, svp_dim, svp_dim), 2 * le_log2(fmax(d - bp.eta, 1)));
        int64_t k = d - bp.eta;
        babai_prob b = babai_probability(k, d, log2_delta, log2_vol, sqrt((double)k) * se);
        bp.babai = b.p;
        bp.log2_babai = b.log2p;
    }
    bp.log2_mitm = (h->mitm && zeta > 0 && h->babai) ? mitm_babai_log2(d, log2_delta, log2_vol, se) : 0;
    bp.feasible = true;
    return bp;
}

/*
 * PrimalHybrid.cost with a given search space: all guesses of the zeta coordinates up to some
 * Hamming weight (log2_S of them), which contain the truth with probability 2^log2_hit.
 * `memo` holds beta_params by beta for this zeta (the reference caches them the same way).
 */
/*
 * sqrt(n) for a Python int n, as Sage evaluates it, as a log2. For 2^62 <= n < 2^63 Sage hands
 * n to pynac as a C long, and pynac's rational_power_parts() simplifies sqrt(n) = c sqrt(d) by
 * trial division with the first 2000 primes but (for C longs only) drops the cofactor that trial
 * division leaves: e.g. sqrt(6910727434906451760) becomes 12*sqrt(1195). Elsewhere it is exact.
 */
double le_sage_sqrt_int_log2(uint64_t n)
{
    if (n < (1ULL << 62) || n >= (1ULL << 63) || le_corrected) return 0.5 * le_log2((double)n);
    uint64_t r = (uint64_t)llround(sqrt((double)n));
    for (uint64_t t = r > 2 ? r - 2 : 0; t <= r + 2; t++)
        if (t * t == n) return le_log2((double)t);
    /* the first 2000 primes, up to 17389 */
    static const int limit = 17390;
    char composite[17390] = {0};
    uint64_t rest = n, c = 1, d = 1;
    int found = 0;
    for (int p = 2; p < limit && found < 2000; p++) {
        if (composite[p]) continue;
        found++;
        for (int k = 2 * p; k < limit; k += p) composite[k] = 1;
        int e = 0;
        while (rest % (uint64_t)p == 0) { rest /= (uint64_t)p; e++; }
        for (int i = 0; i < e / 2; i++) c *= (uint64_t)p;
        if (e % 2) d *= (uint64_t)p;
    }
    if (d == 1) return le_log2((double)c);                  /* returns c: the cofactor is lost */
    if (c != 1) return le_log2((double)c) + 0.5 * le_log2((double)d);   /* c*sqrt(d), cofactor lost */
    return 0.5 * le_log2((double)n);                        /* nothing simplified: sqrt(n) itself */
}

static le_cost hybrid_cost(const hybrid_ctx *h, beta_params *memo, int64_t beta, int64_t zeta,
                           double log2_S, double log2_hit, uint64_t S_exact)
{
    if (!memo[beta].done) memo[beta] = hybrid_beta_params(h, beta, zeta);
    const beta_params *bp = &memo[beta];
    if (!bp->feasible) return le_cost_inf();

    /* one CVP call per guess, or per square root of the guesses with a meet in the middle */
    double svp = bp->svp + (!h->mitm ? log2_S : S_exact ? le_sage_sqrt_int_log2(S_exact) : log2_S / 2);
    double log2_prob = log2_hit + bp->log2_babai + bp->log2_mitm;
    if (isnan(log2_prob) || log2_prob == -INFINITY) return le_cost_inf();

    /* with hit = 1 and no MITM the probability is `babai` itself: keep it exact for the BDD case */
    double rep = (!le_corrected && log2_hit == 0 && bp->log2_mitm == 0) ? le_amplify_log2(0.99, bp->babai)
                                                                         : le_amplify_from_log2(0.99, log2_prob);
    le_cost c = le_cost_inf();
    /* the reference adds bkz + svp in 53-bit arithmetic first, then multiplies by the repetitions */
    le_cost_set_sum(&c, bp->bkz, svp);
    c.rop += rep;
    c.rop_low += rep;
    c.red = bp->bkz + rep;
    c.svp = svp + rep;
    c.beta = beta;
    c.eta = bp->eta;
    c.zeta = zeta;
    c.S = log2_S;
    c.d = bp->d;
    c.prob = log2_prob;
    c.repetitions = rep;
    return c;
}

/* PrimalHybrid.cost_zeta with optimize_d = False: best attack for a fixed guessing dimension */
static le_cost hybrid_cost_zeta(hybrid_ctx *h, int64_t zeta)
{
    if (h->cached[zeta]) return h->cache[zeta];
    const le_nd *Xs = &h->p->Xs;
    int64_t n = h->p->n;
    int64_t min_hw = zeta - n + h->hw > 0 ? zeta - n + h->hw : 0;
    int64_t max_hw = zeta < h->hw ? zeta : h->hw;
    double base = Xs->hi - Xs->lo;      /* non-zero values per coordinate, e.g. 2 for {-1, 1} */
    double log2_all = log2_binomial(n, zeta);

    /*
     * The cost curve in beta jumps when the search space changes, so the reference fixes the
     * search space (all guesses of weight <= hw), optimises beta, and grows hw until the cost
     * goes up.
     */
    beta_params *memo = calloc((size_t)(h->max_beta + 3), sizeof *memo);
    if (!memo) {            /* not cached: the caller reports the error */
        h->error = "out of memory";
        return le_cost_inf();
    }
    le_cost cost = le_cost_inf();
    double log2_S = -INFINITY, log2_hit = -INFINITY;
    /*
     * the search space exactly, while it stays below 2^63 (it only grows with hw); each product
     * is checked against 2^63 before it is formed, so 64-bit integers suffice
     */
    const uint64_t lim = (uint64_t)1 << 63;
    uint64_t S_exact = 0, binom = 1;
    bool exact = !isinf(base) && base == floor(base) && base < 0x1p64;
    uint64_t ubase = exact ? (uint64_t)base : 0;
    int64_t binom_k = 0;
    for (int64_t hw = min_hw; hw <= max_hw; hw++) {
        if (zeta == 0) {
            log2_S = 0;
            log2_hit = 0;
        } else {
            double s = hw == 0 ? 0 : isinf(base) ? INFINITY : log2_binomial(zeta, hw) + hw * le_log2(base);
            /* prob.drop: exactly hw of the zeta guessed coordinates are non-zero */
            double pr = log2_binomial(n - h->hw, zeta - hw) + log2_binomial(h->hw, hw) - log2_all;
            log2_S = le_log2add(log2_S, s);
            if (exact) {
                /* binom(zeta, hw), stepping k up from the last value */
                while (binom_k < hw && exact) {
                    /* binom * a / b, with binom = qt * b + r: qt * a + r * a / b (exact) */
                    uint64_t a = (uint64_t)(zeta - binom_k), b = (uint64_t)(binom_k + 1);
                    uint64_t qt = binom / b, r = binom % b;
                    if (qt && a > (lim - 1) / qt) { exact = false; break; }
                    binom = qt * a + r * a / b;
                    binom_k++;
                    if (binom >= lim) exact = false;
                }
                uint64_t term = binom;
                for (int64_t i = 0; i < hw && exact; i++) {
                    if (term && ubase > (lim - 1) / term) exact = false;
                    else term *= ubase;
                }
                if (exact) S_exact += term;
                if (S_exact >= lim) exact = false;
            }
            /* prob.drop() comes back as a Python float: terms below 2^-1074 are 0 */
            log2_hit = le_log2add(log2_hit, le_corrected ? pr : le_log2(exp2(pr)));
        }

        const int64_t precision = 2;
        le_lm it;
        int64_t beta, lo, hi;
        if (!le_lm_init(&it, 40, h->max_beta + precision, precision)) break;
        while (le_lm_next(&it, &beta))
            le_lm_update(&it, hybrid_cost(h, memo, beta, zeta, log2_S, log2_hit, exact && zeta > 0 ? (uint64_t)S_exact : 0));
        le_lm_neighborhood(&it, &lo, &hi);
        for (beta = lo; beta < hi; beta++)
            le_lm_update(&it, hybrid_cost(h, memo, beta, zeta, log2_S, log2_hit, exact && zeta > 0 ? (uint64_t)S_exact : 0));
        le_cost new_cost = it.best;
        le_lm_free(&it);

        if (new_cost.rop > cost.rop) break;     /* cost has started increasing */
        cost = new_cost;
    }
    free(memo);
    h->cache[zeta] = cost;
    h->cached[zeta] = true;
    return cost;
}

/* objective of the search over zeta: log(rop) at the nearest integer (Python round()) */
static double hybrid_objective(double x, void *ctx)
{
    return hybrid_cost_zeta(ctx, lrint(x)).rop * M_LN2;
}

le_result le_primal_hybrid(const le_params *params, le_rc model, bool babai, bool mitm)
{
    le_params p = *params;
    const char *bad = le_params_prepare(&p);
    if (bad) return le_result_error(bad);

    le_cost baseline = le_usvp_gsa(&p, model);
    char err[160];
    if (!le_cost_sanity_check(&baseline, err, sizeof err)) return le_result_error(err);

    hybrid_ctx h;
    h.p = &p;
    h.model = model;
    h.m = embedding_m(&p);
    h.babai = babai;
    h.mitm = mitm;
    h.max_beta = baseline.rop == INFINITY ? LE_MAX_BETA : baseline.beta;
    h.hw = le_nd_hamming_weight(&p.Xs);
    h.error = NULL;
    h.cache = malloc((size_t)(p.n + 1) * sizeof *h.cache);
    h.cached = calloc((size_t)(p.n + 1), sizeof *h.cached);
    if (!h.cache || !h.cached) {
        free(h.cache);
        free(h.cached);
        return le_result_error("out of memory");
    }

    /* The cost is roughly parabolic in zeta. Find [min_zeta, max_zeta] on which it is finite. */
    le_cost cost_min = hybrid_cost_zeta(&h, 0);
    int64_t min_zeta = 0;
    if (!(cost_min.rop < INFINITY)) {
        int64_t lower = 0, upper = p.n - 1;
        min_zeta = (upper + lower) / 2;
        while (upper - lower > 1) {
            cost_min = hybrid_cost_zeta(&h, min_zeta);
            if (cost_min.rop < INFINITY) upper = min_zeta; else lower = min_zeta;
            min_zeta = (upper + lower) / 2;
        }
    }
    le_cost cost_max = hybrid_cost_zeta(&h, p.n - 1);
    int64_t max_zeta = p.n - 1;
    if (!(cost_max.rop < INFINITY)) {
        int64_t lower = 0, upper = p.n - 1;
        max_zeta = (upper + lower) / 2;
        while (upper - lower > 1) {
            cost_max = hybrid_cost_zeta(&h, max_zeta);
            if (cost_max.rop < INFINITY) lower = max_zeta; else upper = max_zeta;
            max_zeta = (upper + lower) / 2;
        }
    }

    /* scipy.optimize.minimize_scalar(method="bounded") with its default options; it rejects an
     * empty range, which the bisections above leave when no zeta has a finite cost */
    if (min_zeta > max_zeta) {
        const char *failed = h.error;
        free(h.cache);
        free(h.cached);
        /* an allocation failure also empties the range: report that, not the empty range */
        return le_result_error(failed ? failed : "ValueError: The lower bound exceeds the upper bound.");
    }
    int64_t zeta =(int64_t)le_fminbound(hybrid_objective, &h, (double)min_zeta, (double)max_zeta, 1e-5, 500, NULL);
    le_cost cost = hybrid_cost_zeta(&h, zeta);
    /* check a small neighbourhood of this zeta */
    const int64_t precision = 3;
    int64_t z_lo = zeta - precision > 0 ? zeta - precision : 0;
    int64_t z_hi = zeta + precision < p.n ? zeta + precision : p.n;
    for (int64_t z = z_lo; z <= z_hi; z++) {
        le_cost c = hybrid_cost_zeta(&h, z);
        if (c.rop < cost.rop) cost = c;
    }
    /* the parabola fit can miss minima at the ends of the range */
    if (cost_min.rop < cost.rop) cost = cost_min;
    if (cost_max.rop < cost.rop) cost = cost_max;

    const char *failed = h.error;
    free(h.cache);
    free(h.cached);
    if (failed) return le_result_error(failed);
    return le_result_from_cost(cost);
}
