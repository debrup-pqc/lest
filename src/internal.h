#ifndef LEST_INTERNAL_H
#define LEST_INTERNAL_H

#include <math.h>
#include "lest.h"

/* not in ISO C: glibc hides them in strict C11 mode, MSVC without _USE_MATH_DEFINES */
#ifndef M_E
#define M_E     2.71828182845904523536
#endif
#ifndef M_PI
#define M_PI    3.14159265358979323846
#endif
#ifndef M_LN2
#define M_LN2   0.69314718055994530942
#endif
#ifndef M_LN10
#define M_LN10  2.30258509299404568402
#endif

#define LE_MAX_BETA 1754        /* estimator/conf.py: max_beta */

static inline double le_log2(double x) { return log(x) / M_LN2; }

void le_params_replace(le_params *p, le_nd Xs, le_nd Xe, double m);
/* le_params_validate followed by le_params_normalize: NULL if the instance can be estimated,
 * else the message to report. Every attack entry point starts with this. */
const char *le_params_prepare(le_params *p);
double le_pow2_gap(const char *digits, int64_t *ceil_log2);

/* corrected mode (cost.c); read-only while estimates run */
extern bool le_corrected;

/* ln I_x(a, b), accurate also when it is tiny; no iteration limit (num.c) */
double le_ln_beta_inc(double x, double a, double b);

/* ReductionCost._delta: root-Hermite factor for a real block size, without rounding */
double le_delta_raw(double beta);

/* ---- cost helpers (cost.c) ------------------------------------------------------------ */

le_cost le_cost_inf(void);                       /* Cost(rop=oo) */
bool le_cost_le(const le_cost *a, const le_cost *b);
void le_cost_set_sum(le_cost *c, double a, double b);
/* reduction.cost(): cost dictionary for BKZ-beta in dimension d */
le_cost le_cost_reduction(le_rc model, int64_t beta, int64_t d, bool predicate);
/* Cost.sanity_check(); returns false and fills `err` where the reference raises */
bool le_cost_sanity_check(le_cost *c, char *err, size_t errlen);
le_result le_result_from_cost(le_cost c);
le_result le_result_error(const char *msg);

/* ---- local_minimum (search.c), a line-by-line port of estimator/util.py ---------------- */

#define LE_LM_SEEN 128          /* capacity of le_lm.seen; see the comment there */

typedef struct {
    int64_t start, stop;           /* current bounds (in units of `precision`) */
    int64_t init_lo, init_hi;
    int64_t orig_start, orig_stop, precision;
    int direction;
    int64_t last_x, next_x;
    bool has_next;
    bool has_best;
    le_cost best;
    int64_t best_x;
    /*
     * The points already visited. The search is a bisection over [init_lo, init_hi] (at most
     * 3 + log2 of the range steps, so under 40 for any range an int64 can hold) followed by a
     * neighbourhood of 2*precision points, so LE_LM_SEEN is far more than it can ever use and
     * the array needs no allocation. `overflow` would mean that bound is wrong: the search
     * stops rather than writing past the array.
     */
    int64_t seen[LE_LM_SEEN];
    int nseen;
    bool overflow;
    /* smallerf of the reference; NULL means Cost.__le__ */
    bool (*smaller)(const le_cost *x, const le_cost *best, void *ctx);
    void *smaller_ctx;
} le_lm;

/* returns false where the reference raises ValueError("Incorrect bounds") */
bool le_lm_init(le_lm *it, int64_t start, int64_t stop, int64_t precision);
bool le_lm_next(le_lm *it, int64_t *x);
/* True if the search visited more points than le_lm.seen can hold and stopped early, so `best`
 * is not the local minimum. Unreachable for the ranges the attacks search; checked, not assumed. */
bool le_lm_overflow(const le_lm *it);
void le_lm_update(le_lm *it, le_cost res);
/* neighbourhood of the best point: [*lo, *hi) */
void le_lm_neighborhood(const le_lm *it, int64_t *lo, int64_t *hi);
void le_lm_free(le_lm *it);

/* scipy.optimize.fminbound / minimize_scalar(method="bounded"); returns x, the value in *fval */
double le_fminbound(double (*f)(double, void *), void *ctx, double x1, double x2,
                    double xatol, int maxfun, double *fval);
/* scipy.optimize.brentq; *status is 0 on convergence, 1 on a sign error, 2 if not converged */
double le_brentq(double (*f)(double, void *), void *ctx, double xa, double xb,
                 double xtol, double rtol, int iter, int *status);

/* ---- probabilities (prob.c) ----------------------------------------------------------- */

/* prob.amplify(target, p): log2 of the number of trials; INFINITY if p == 0 */
double le_amplify_log2(double target, double p);
double le_amplify_from_log2(double target, double log2_p);
/* prob.amplify_sigma(target, sigma, q) with s = sigma/q: log2 of the number of samples */
double le_amplify_sigma_log2(double target, double s, double *linear);

/* ---- short vectors (reduction.c) ------------------------------------------------------ */

typedef struct {
    double rho;
    double cost;        /* log2 */
    double N;           /* log2 */
    int64_t sieve_dim;
    bool overflow;      /* N = None: floor(2 ** (0.2075 * dim)) overflows a Python float (dim >= 4935) */
} le_short_vectors;

/* red_cost_model.short_vectors(beta, d, N); pass log2N = NAN for N=None. `N_linear` is the
 * plain value of N when it fits a double (else NAN); it keeps ceil() exact for small counts. */
le_short_vectors le_rc_short_vectors(le_rc model, int64_t beta, int64_t d, double log2N, double N_linear);

/*
 * Degree of regularity (gb.c): the index of the first negative coefficient among the first
 * 2n of  (1 - z^d1)^m1 (1 - z^d2)^n / (1 - z)^n,  computed exactly.
 * d1 = 0 drops the first factor, d2 = 0 the second. m1 is the nearest integer to m1_value
 * (m1_value = INFINITY stands for an m1 larger than any coefficient involved).
 * `budget` (may be NULL) is the number of limb operations still allowed; it is decremented.
 * Returns the degree, -1 if no coefficient is negative, -2 if the budget ran out.
 */
/*
 * Degree of regularity: the index of the first negative coefficient of
 * (1 - z^d1)^m1 (1 - z^d2)^n / (1 - z)^n, or -1 if there is none, -2 if the exact expansion ran
 * past *budget.
 *
 * The series is expanded exactly, but the equation count m1_value arrives as a double, and the
 * reference's is an exact integer that can run past 2^53 (floor of a 256-bit real, for an
 * instance with unboundedly many samples). The first negative coefficient is then the same
 * unless some coefficient of the rest of the series falls within one unit in the last place of
 * m1 -- a few hundred, next to numbers of 2^60 -- of it. See docs/faithfulness.md, item 9.
 */
int64_t le_gb_dreg(int64_t n, int64_t d1, double m1_value, int64_t d2, double *budget);

/* sqrt of a Python int as Sage computes it, as log2 (primal.c); see the comment there */
#include <stdint.h>
double le_sage_sqrt_int_log2(uint64_t n);

/* tables of estimator/util.py (ntru.c): gh_constant[d] for d < 49, small_slope_t8[beta] for 2 <= beta <= 60 */
double le_gh_const(int64_t d);
double le_small_slope(int64_t beta);

/* log2 cost of short_vectors(beta, d, sieve_dim=...) with N = None (reduction.c) */
double le_rc_sieve_cost(le_rc model, int64_t beta, int64_t d, int64_t sieve_dim);

/* primal helper shared by usvp and the hybrids */
le_cost le_usvp_gsa(const le_params *params, le_rc model);

#endif
