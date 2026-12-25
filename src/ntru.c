/*
 * NTRU: estimator/ntru.py, ntru_parameters.py and ntru_primal.py.
 *
 * The primal attacks are the LWE ones on a homogeneous instance (no embedding row tau). The
 * dense sublattice attack (PrimalDSD, after NTRU Fatigue [AC:DucWoe21]) is new here; like the
 * reference it runs on the GSA shape.
 */
#include "internal.h"
#include "compat.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ntru_tables.h"

#define LE_MAX_N_CACHE 10000            /* estimator/conf.py: max_n_cache */

double le_gh_const(int64_t d) { return le_gh_constant[d]; }
double le_small_slope(int64_t beta) { return le_small_slope_t8[beta]; }
#define EULER_GAMMA 0.57721566490153286

le_ntru_params le_ntru_make(int64_t n, double lnq, le_nd Xs, le_nd Xe, double m, le_ntru_type type)
{
    /* LWEParameters.__post_init__ resizes Xs to n and Xe to m (if finite); then m = n */
    le_ntru_params r;
    r.p = le_params_make(n, lnq, Xs, Xe, m);
    r.p.m = n;
    r.p.homogeneous = true;
    r.type = type;
    return r;
}

const char *le_ntru_params_validate(const le_ntru_params *p)
{
    if (p->type != LE_NTRU_MATRIX && p->type != LE_NTRU_CIRCULANT && p->type != LE_NTRU_FIXED)
        return "ValueError: unknown NTRU type";
    return le_params_validate(&p->p);
}

/* le_ntru_params_validate followed by le_ntru_normalize */
static const char *ntru_prepare(le_ntru_params *p)
{
    const char *e = le_ntru_params_validate(p);
    if (e) return e;
    if (!le_ntru_normalize(p)) return "InsufficientSamplesError: m < 1";
    return NULL;
}

bool le_ntru_normalize(le_ntru_params *r)
{
    le_params *p = &r->p;
    if (p->m < 1) return false;
    /* swap secret and noise (m = n < 2n always holds) */
    if (p->Xe.stddev < p->Xs.stddev && p->m < 2 * p->n) {
        le_nd Xs = p->Xe, Xe = p->Xs;
        le_params_replace(p, Xs, Xe, p->n);
        p->homogeneous = true;
    }
    return true;
}

/* ---- the dense sublattice attack -------------------------------------------------------- */

static double ball_log_vol(double n)
{
    return (n / 2.0) * log(M_PI) - lgamma(n / 2.0 + 1);
}

static double log_gh(int64_t d, double logvol)
{
    if (d < 49) return le_gh_constant[d] + logvol / d;
    return (1.0 / d) * (logvol - ball_log_vol(d));
}

static double zeta_ratio(int64_t k)
{
    if (k <= LE_ZETA_LAST) return le_zeta_prime_tab[k] / le_zeta_tab[k];
    return le_zeta_prime_tail / le_zeta_tail;
}

/* PrimalDSD.DSL_logvol: log volume of the dense sublattice */
static double dsl_logvol(int64_t n, double sigmasq, le_ntru_type type)
{
    if (type == LE_NTRU_MATRIX) {
        double total = n * (log(sigmasq) + log(2.0) + le_digamma((double)n)) / 2.0;
        double sum = 0, dn = le_digamma((double)n);
        for (int64_t i = 0; i < n; i++) sum += le_digamma((2 * n - i) / 2.0) - dn;
        return total + sum / 2.0;
    }
    if (type == LE_NTRU_CIRCULANT) {
        double l0 = (log(2.0) - EULER_GAMMA + log((double)n) + log(sigmasq)) / 2.0;
        double li = (n - 1) * (1 - EULER_GAMMA + log((double)n) + log(sigmasq)) / 2.0;
        return l0 + li;
    }
    double R = sigmasq;
    double l0 = (-EULER_GAMMA + log(R)) / 2.0;
    double li = (n - 1) * (1 - EULER_GAMMA + log(R) - log(2.0)) / 2.0;
    return l0 + li;
}

static double proj_logloss(int64_t d, int64_t k)
{
    return (le_digamma((d - k) / 2.0) - le_digamma(d / 2.0)) / 2.0;
}

/* prob.conditional_chi_squared; false where the reference raises (underflow) */
static bool conditional_chi_squared(int64_t d1, int64_t d2, double lt, double l2, double *out)
{
    double PE2 = le_chi2_cdf(l2, d2);
    if (PE2 == 0) return false;
    int64_t steps = 5 * (d1 + d2);
    double proba = 0;
    /* D2 at l2_max of step i is D2 at l2_min of step i + 1 (the same expression): evaluate once */
    double hi = le_chi2_cdf(steps * l2 / steps, d2);
    for (int64_t i = steps - 1; i >= 0; i--) {
        double l2_min = i * l2 / steps;
        double l2_mid = (i + .5) * l2 / steps;
        double lo = le_chi2_cdf(l2_min, d2);
        double PC2 = (hi - lo) / PE2;
        double PE1 = le_chi2_cdf(lt - l2_mid, d1);
        proba += PC2 * PE1;
        hi = lo;
    }
    *out = proba;
    return true;
}

typedef struct {
    int64_t n, d;
    double *B;              /* ln of the basis profile (GSA), d entries */
    double *vols;           /* DSLI_vols, 2n + 1 entries */
    double *prob_pos;       /* 2n entries */
    double dsl;
} dsd_ctx;

/* PrimalDSD.prob_dsd for one block size; returns false where the reference raises */
static bool prob_dsd(dsd_ctx *c, const le_params *p, int64_t beta, double *out)
{
    int64_t n = c->n, d = c->d;
    /* GSA(d, n, q, beta, xi, tau=None) with xi = 1 (dsd requires equal distributions) */
    double xi = p->Xs.stddev < p->Xe.stddev ? p->Xe.stddev / p->Xs.stddev : 1.0;
    double log_vol = p->lnq / M_LN2 * (d - n) + le_log2(xi) * n;
    double log_delta = le_log2(le_delta(beta));
    for (int64_t i = 0; i < d; i++) {
        double r_log = (d - 1 - 2 * i) * log_delta + log_vol / d;
        c->B[i] = log(exp2(2 * r_log)) / 2;
    }
    /* DSLI_vols */
    double v = c->dsl;
    int64_t dim = n;
    c->vols[2 * n] = v;
    for (int64_t s = 2 * n - 1; s > n; s--) {
        double x = -c->B[s];
        x += proj_logloss(s + 1, n);
        x += zeta_ratio(dim);
        v += x;
        c->vols[s] = v;
        dim--;
    }

    for (int64_t i = 0; i < 2 * n; i++) c->prob_pos[i] = 0;
    double all_not = 1.0;
    for (int64_t i = 1; i <= n; i++) {
        int64_t s = n + i;
        double len = log_gh(i, c->vols[s]);
        double sigma_sq = exp(2 * len) / s;
        if (sigma_sq > 1e10) { c->prob_pos[s - beta] = 0; continue; }
        double threshold = exp(2 * c->B[s - beta]) / sigma_sq;
        double one = le_chi2_cdf(threshold, beta);
        if (one <= 10e-8) continue;
        if (beta <= 20) {
            /* account for pulling back the probability if beta is small */
            int64_t jmax = (int64_t)((double)s / beta + 1);
            for (int64_t j = 2; j < jmax; j++) {
                if (one < 1e-6) { one = 0; break; }
                int64_t ind = s - j * (beta - 1) - 1;
                int64_t i1 = ind < 0 ? ind + d : ind, i2 = ind + beta - 1 < 0 ? ind + beta - 1 + d : ind + beta - 1;
                double bt = exp(2 * c->B[i1]) / sigma_sq;
                double b2 = exp(2 * c->B[i2]) / sigma_sq;
                double cc;
                if (!conditional_chi_squared(beta - 1, s - ind - (beta - 1), bt, b2, &cc)) return false;
                one *= cc;
            }
        }
        c->prob_pos[s - beta] = one;
        all_not *= fmax(1.0 - one, 0.0);
    }
    *out = 1.0 - all_not;
    return true;
}

le_result le_ntru_dsd(const le_ntru_params *params, le_rc model)
{
    if (params->p.Xs.stddev != params->p.Xe.stddev)
        return le_result_error("NotImplementedError: Dense sublattice attack not supported for Xs != Xe");
    le_ntru_params np = *params;
    const char *bad = ntru_prepare(&np);
    if (bad) return le_result_error(bad);
    const le_params *p = &np.p;
    /* allow for a larger embedding lattice dimension: Bai and Galbraith */
    int64_t m = p->Xs.stddev <= p->Xe.stddev ? (int64_t)p->m + p->n : (int64_t)p->m;
    if (p->n > LE_MAX_N_CACHE)
        return le_result_error("ValueError: Please increase the hardcoded value of max_n_cache to run the "
                               "predictor for such large n");

    int64_t n = p->n;
    dsd_ctx c;
    c.n = n;
    c.d = m;
    c.B = malloc(sizeof(double) * (size_t)m);
    c.vols = malloc(sizeof(double) * (size_t)(2 * n + 1));
    c.prob_pos = malloc(sizeof(double) * (size_t)(2 * n));
    int64_t *nz = malloc(sizeof(int64_t) * (size_t)(2 * n));
    if (!c.B || !c.vols || !c.prob_pos || !nz) {
        free(c.B); free(c.vols); free(c.prob_pos); free(nz);
        return le_result_error("out of memory");
    }
    c.dsl = dsl_logvol(n, p->Xs.stddev * p->Xs.stddev, np.type);

    double remaining = 1.0, average_beta = 0.0;
    bool ok = true;
    for (int64_t beta = 2; beta < n; beta++) {
        double tours = floor((double)(n * n) / (double)(beta * beta)) + 3;
        double P;
        if (!prob_dsd(&c, p, beta, &P)) { ok = false; break; }
        if (P > 10e-8) {
            /* entries that are 0 change nothing (x + 0 = x, x * 1 = x) and are skipped */
            int64_t k = 0;
            for (int64_t i = 0; i < 2 * n; i++)
                if (c.prob_pos[i] != 0) nz[k++] = i;
            for (double t = 0; t < tours; t++)
                for (int64_t j = 0; j < k; j++) {
                    double pp = c.prob_pos[nz[j]];
                    average_beta += (double)beta * remaining * pp;
                    remaining *= 1.0 - pp;
                }
        }
        if (remaining < 0.001) {
            average_beta += beta * remaining;
            break;
        }
    }
    free(c.B); free(c.vols); free(c.prob_pos); free(nz);
    if (!ok) return le_result_error("ValueError: Numerical underflow in conditional_chi_squared");

    bool predicate = true;
    if (average_beta == 0) {
        average_beta = m;
        predicate = false;
    }
    le_cost cost = le_cost_inf();
    cost.rop = cost.red = predicate ? le_rc_log2(model, average_beta, m) : INFINITY;
    cost.delta = le_delta(average_beta);
    cost.beta_real = average_beta;
    cost.d = m;
    cost.dsd_remaining = remaining;                     /* for le_invariants, unused otherwise */
    if (cost.rop > 10000) cost.rop = INFINITY;          /* Cost.sanity_check */
    return le_result_from_cost(cost);
}

/* ---- NTRU.estimate() ------------------------------------------------------------------- */

typedef le_result (*ntru_fn)(const le_ntru_params *, le_rc);

static le_result usvp(const le_ntru_params *p, le_rc m) { return le_primal_usvp(&p->p, m); }
static le_result bdd(const le_ntru_params *p, le_rc m) { return le_primal_bdd(&p->p, m); }
static le_result bdd_hybrid(const le_ntru_params *p, le_rc m) { return le_primal_hybrid(&p->p, m, false, false); }
static le_result bdd_mitm_hybrid(const le_ntru_params *p, le_rc m) { return le_primal_hybrid(&p->p, m, true, true); }

static const struct { const char *name; ntru_fn fn; } ntru_attacks[] = {
    {"usvp", usvp}, {"dsd", le_ntru_dsd}, {"bdd", bdd}, {"bdd_hybrid", bdd_hybrid},
    {"bdd_mitm_hybrid", bdd_mitm_hybrid},
};

le_result le_ntru_attack(const le_ntru_params *params, const char *name, le_rc model)
{
    le_ntru_params p = *params;
    const char *bad = ntru_prepare(&p);
    if (bad) return le_result_error(bad);
    for (size_t i = 0; i < sizeof ntru_attacks / sizeof *ntru_attacks; i++)
        if (!strcmp(ntru_attacks[i].name, name)) return ntru_attacks[i].fn(&p, model);
    return le_result_error("unknown attack");
}

typedef struct {
    const le_ntru_params *p;
    le_rc model;
    le_estimate_result *out;
    ntru_fn fn[LE_MAX_ATTACKS];
    int next;
    le_mutex lock;
} job;

static void *worker(void *arg)
{
    job *j = arg;
    for (;;) {
        le_mutex_lock(&j->lock);
        int i = j->next++;
        le_mutex_unlock(&j->lock);
        if (i >= j->out->n) return NULL;
        double t0 = le_now();
        j->out->e[i].result = j->fn[i](j->p, j->model);
        j->out->e[i].seconds = le_now() - t0;
    }
}

static bool denied(const char *deny, const char *name)
{
    if (!deny) return false;
    size_t len = strlen(name);
    for (const char *s = deny; *s;) {
        const char *end = strchr(s, ',');
        size_t k = end ? (size_t)(end - s) : strlen(s);
        if (k == len && !strncmp(s, name, k)) return true;
        if (!end) break;
        s = end + 1;
    }
    return false;
}

int le_ntru_estimate(const le_ntru_params *params, const le_estimate_opts *opts, le_estimate_result *out)
{
    le_ntru_params p = *params;
    memset(out, 0, sizeof *out);
    const char *bad = ntru_prepare(&p);
    if (bad) {
        snprintf(out->error, sizeof out->error, "%s", bad);
        return -1;
    }

    job j;
    memset(&j, 0, sizeof j);
    j.p = &p;
    j.out = out;
    j.model = opts ? opts->model : LE_RC_MATZOV;
    for (size_t i = 0; i < sizeof ntru_attacks / sizeof *ntru_attacks; i++) {
        if (denied(opts ? opts->deny : NULL, ntru_attacks[i].name)) continue;
        int k = out->n++;
        out->e[k].name = ntru_attacks[i].name;
        j.fn[k] = ntru_attacks[i].fn;
    }

    int jobs = opts && opts->jobs > 1 ? opts->jobs : 1;
    if (jobs > out->n) jobs = out->n;
    le_mutex_init(&j.lock);
    if (jobs <= 1) {
        worker(&j);
    } else {
        le_thread th[LE_MAX_ATTACKS];
        int started = 0;
        /* index by `started`, so a failed create leaves no gap in the handles to join */
        for (int t = 0; t < jobs; t++)
            if (le_thread_create(&th[started], worker, &j) == 0) started++;
        if (started == 0) worker(&j);
        for (int t = 0; t < started; t++) le_thread_join(th[t]);
    }
    le_mutex_destroy(&j.lock);

    /*
     * What NTRU.estimate() prints: finite costs, and dsd only if it does not lose to usvp. (Its
     * rule for "hybrid" names no attack it runs, so bdd_hybrid is always printed.)
     */
    const le_result *usvp_r = NULL;
    for (int i = 0; i < out->n; i++)
        if (!strcmp(out->e[i].name, "usvp") && out->e[i].result.status != LE_ERROR) usvp_r = &out->e[i].result;
    out->best = -1;
    for (int i = 0; i < out->n; i++) {
        le_estimate_entry *e = &out->e[i];
        e->shown = e->result.status == LE_OK;
        if (e->shown && !strcmp(e->name, "dsd") && usvp_r && usvp_r->cost.rop < e->result.cost.rop)
            e->shown = false;
        if (e->result.status == LE_OK && (out->best < 0 || e->result.cost.rop < out->e[out->best].result.cost.rop))
            out->best = i;
    }
    return 0;
}
