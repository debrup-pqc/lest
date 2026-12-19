/*
 * Arora-GB (estimator/gb.py) composed with guessing part of the secret
 * (guess_composition in estimator/lwe_guess.py), as LWE.estimate() runs it.
 */
#include "internal.h"

#include <stdio.h>

static double log2_binomial(double n, double k)
{
    if (k < 0 || k > n) return -INFINITY;
    return (lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)) / M_LN2;
}

/* limb operations one estimate may spend on exact series expansions (roughly 10 s) */
#define ARORA_WORK_LIMIT 2e10

typedef struct {
    const char *error;
    double budget;
    bool bounded_only;      /* LWE.estimate.rough(): AroraGB.cost_bounded alone, no normalisation */
} gb_ctx;

/* Cost(rop=oo, dreg=oo) */
static le_cost gb_none(void)
{
    return le_cost_inf();
}

/* gb_cost(): cost of the Groebner basis computation for the given equations */
static le_cost gb_cost(gb_ctx *c, int64_t n, int64_t d1, double m1, int64_t d2)
{
    le_cost cost = gb_none();
    int64_t dreg = le_gb_dreg(n, d1, m1, d2, &c->budget);
    if (dreg == -2) {
        c->error = "WorkLimit: the exact Hilbert series expansion exceeded its budget";
        return cost;
    }
    if (dreg >= 0) {
        cost.dreg = dreg;
        cost.rop = cost.mem = 2 * log2_binomial((double)(n + dreg), (double)dreg);    /* omega = 2 */
    }
    return cost;
}

/* AroraGB.equations_for_secret: degree of the n equations the secret provides, 0 if none */
static int64_t secret_degree(gb_ctx *c, const le_params *p)
{
    if (p->Xs.stddev > p->Xe.stddev) return 0;
    if (p->Xs.hi - p->Xs.lo < INFINITY) return (int64_t)(p->Xs.hi - p->Xs.lo + 1);
    if (p->Xs.gaussian_like) return 2 * (int64_t)ceil(3 * p->Xs.stddev) + 1;
    c->error = "NotImplementedError: Do not know how to handle Xs.";
    return 0;
}

/* AroraGB.cost_bounded: absolute bounds for secret and noise */
static le_cost cost_bounded(gb_ctx *c, const le_params *p)
{
    int64_t n = p->n;
    double width = p->Xe.hi - p->Xe.lo + 1;
    int64_t d2 = secret_degree(c, p);
    if (c->error) return gb_none();
    /* m = min(params.m, n^d) */
    double log2_m = fmin(le_log2(p->m), width * le_log2((double)n));
    double m = log2_m < 1000 ? rint(exp2(log2_m)) : INFINITY;
    int64_t d = width < 4e18 ? (int64_t)width : (int64_t)4e18;

    le_cost cost = gb_cost(c, n, d, m, d2);
    cost.t = (d - 1) / 2;
    double need = cost.dreg >= 0 ? log2_binomial((double)(n + cost.dreg), (double)cost.dreg) : INFINITY;
    cost.m = (cost.dreg >= 0 && need < le_log2(p->m)) ? need : log2_m;
    return cost;
}

/*
 * Number of samples for which all errors stay within t with probability 0.99:
 * floor(log(0.99) / log(ps_single(C))), with ps_single(C) = 1 - 2 exp(-C^2/2) / (C sqrt(2 pi))
 * computed by the reference with 256 bits.
 */
static double gaussian_m_can(double t, double stddev)
{
    double C = t / stddev;
    double log2_eps = le_log2(2 / (C * sqrt(2 * M_PI))) - C * C / 2 / M_LN2;
    if (log2_eps < -257) return 0x1p31;                     /* ps_single == 1: "some arbitrary max" */
    double num = -log(0.99);
    if (log2_eps < -200) {
        /* 1 - eps keeps eps only in units of 2^-256 */
        double j = rint(exp2(256 + log2_eps));
        if (j == 0) return 0x1p31;
        return floor(num / ldexp(j, -256));
    }
    return floor(num / -log1p(-exp2(log2_eps)));
}

/* AroraGB.cost_Gaussian_like: Gaussian tail bounds for the noise */
static le_cost cost_gaussian_like(gb_ctx *c, const le_params *p)
{
    int64_t n = p->n;
    int64_t d2 = secret_degree(c, p);
    if (c->error) return gb_none();

    bool have_best = false;
    le_cost best = gb_none();
    int stuck = 0;
    for (int64_t t = (int64_t)ceil(p->Xe.stddev); t < n; t++) {
        double m_can = gaussian_m_can((double)t, p->Xe.stddev);
        if (m_can > p->m) break;

        le_cost current = gb_cost(c, n, 2 * t + 1, m_can, d2);
        if (c->error) return gb_none();
        if (current.dreg < 0) continue;
        current.t = t;
        current.m = le_log2(m_can);

        if (!have_best) {
            best = current;
            have_best = true;
        } else if (current.rop < best.rop) {
            best = current;
            stuck = 0;
        } else if (++stuck >= 5) {
            break;
        }
    }
    return best;
}

/* AroraGB.__call__ */
static le_cost arora_gb(gb_ctx *c, const le_params *params)
{
    le_params p = *params;
    if (c->bounded_only) return cost_bounded(c, &p);
    le_params_normalize(&p);
    le_cost best = gb_none();
    /* min(..., key=dreg): the candidate replaces `best` only with a strictly smaller dreg */
    if (p.Xe.hi - p.Xe.lo < INFINITY) {
        le_cost cost = cost_bounded(c, &p);
        if (c->error) return best;
        if (cost.dreg >= 0 && (best.dreg < 0 || cost.dreg < best.dreg)) best = cost;
    }
    if (p.Xe.gaussian_like) {
        le_cost cost = cost_gaussian_like(c, &p);
        if (c->error) return best;
        if (cost.dreg >= 0 && (best.dreg < 0 || cost.dreg < best.dreg)) best = cost;
    }
    return best;
}

/* params.updated(n = n - zeta) */
static le_params with_dimension(const le_params *p, int64_t n)
{
    le_params r = *p;
    r.n = n;
    r.Xs = le_nd_resize(p->Xs, n);
    return r;
}

/* Cost.repeat(times) for an Arora-GB cost: rop and m scale, dreg, t and mem do not */
static le_cost repeated(le_cost c, double log2_times)
{
    c.rop += log2_times;
    c.m += log2_times;
    c.repetitions = log2_times;
    return c;
}

/* guess_composition.dense_solve */
static le_cost dense_solve(gb_ctx *c, const le_params *p)
{
    double base = p->Xs.hi - p->Xs.lo + 1;
    le_cost baseline = arora_gb(c, p);
    if (c->error || baseline.rop == INFINITY) return baseline;

    /* max_zeta = min(floor(log(rop, base)), n); log(rop, oo) is 0 */
    double max_zeta = isinf(base) ? 0 : fmin(floor(baseline.rop / le_log2(base)), (double)p->n);
    le_lm it;
    int64_t zeta;
    if (!le_lm_init(&it, 0, (int64_t)max_zeta, 1)) {
        c->error = "ValueError: Incorrect bounds";
        return le_cost_inf();
    }
    while (le_lm_next(&it, &zeta)) {
        le_params q = with_dimension(p, p->n - zeta);
        le_cost cost = arora_gb(c, &q);
        if (c->error || cost.rop == INFINITY) { le_lm_free(&it); return le_cost_inf(); }
        cost = repeated(cost, (double)zeta * le_log2(base));
        cost.zeta = zeta;
        le_lm_update(&it, cost);
    }
    le_cost best = it.has_best && it.best.rop < INFINITY ? it.best : le_cost_inf();
    le_lm_free(&it);
    return best;
}

/* guess_composition.gammaf: Hamming weight to guess, minimising repetitions x search space */
static void gammaf(int64_t n, int64_t h, int64_t zeta, double base, double *log2_repeat, double *log2_S, double *log2_prob)
{
    *log2_repeat = 0;
    *log2_S = -INFINITY;        /* the reference reports 0 guesses here */
    *log2_prob = 0;
    if (h == 0 || zeta == 0) return;

    double S = -INFINITY, prob = -INFINITY, best = NAN;
    double log2_all = log2_binomial((double)n, (double)zeta);
    int64_t limit = h < zeta ? h : zeta;
    for (int64_t gamma = 0; gamma < limit; gamma++) {
        /* zeta is a Sage Integer here, so the probability is an exact rational */
        prob = le_log2add(prob, log2_binomial((double)(n - h), (double)(zeta - gamma))
                                + log2_binomial((double)h, (double)gamma) - log2_all);
        S = le_log2add(S, log2_binomial((double)zeta, (double)gamma) + (double)gamma * le_log2(base));
        /* amplify() tests p == 0.0, which compares the rational as a double: below 2^-1075 it is 0 */
        double amp = (prob < -1075 && !le_corrected) ? INFINITY : le_amplify_from_log2(0.99, prob);
        double repeat = amp + S;
        if (!isnan(best) && repeat >= best) break;
        best = repeat;
        *log2_repeat = repeat;
        *log2_S = S;
        *log2_prob = prob;
    }
}

/* guess_composition.sparse_solve */
static le_cost sparse_solve(gb_ctx *c, const le_params *p)
{
    double base = p->Xs.hi - p->Xs.lo;          /* zero is excluded */
    int64_t h = le_nd_hamming_weight(&p->Xs);
    le_lm it;
    int64_t zeta;
    if (!le_lm_init(&it, 0, p->n - 40, 1)) {
        c->error = "ValueError: Incorrect bounds";
        return le_cost_inf();
    }
    while (le_lm_next(&it, &zeta)) {
        le_params q = with_dimension(p, p->n - zeta);
        le_cost single = arora_gb(c, &q);
        if (c->error || single.rop == INFINITY) { le_lm_free(&it); return le_cost_inf(); }
        double rep, S, prob;
        gammaf(p->n, h, zeta, base, &rep, &S, &prob);
        le_cost cost = repeated(single, rep);
        cost.zeta = zeta;
        cost.S = S;
        cost.prob = prob;
        le_lm_update(&it, cost);
    }
    le_cost best = it.has_best ? it.best : le_cost_inf();
    le_lm_free(&it);
    return best;
}

static le_result arora_gb_composed(const le_params *params, bool bounded_only)
{
    le_params p = *params;
    if (!le_params_normalize(&p)) return le_result_error("InsufficientSamplesError: m < 1");
    gb_ctx c = {NULL, ARORA_WORK_LIMIT, bounded_only};
    le_cost cost;
    if (bounded_only && !le_nd_is_sparse(&p.Xs))
        cost = arora_gb(&c, &p);            /* rough(): no guessing for dense secrets */
    else
        cost = le_nd_is_sparse(&p.Xs) ? sparse_solve(&c, &p) : dense_solve(&c, &p);
    if (c.error) return le_result_error(c.error);

    le_result r;
    r.cost = cost;
    r.error[0] = 0;
    r.status = cost.rop < INFINITY ? LE_OK : LE_INF;
    return r;
}

le_result le_arora_gb(const le_params *params)
{
    return arora_gb_composed(params, false);
}

le_result le_arora_gb_bounded(const le_params *params)
{
    return arora_gb_composed(params, true);
}
