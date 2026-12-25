/*
 * lest -- a C port of malb/lattice-estimator (LWE attacks).
 *
 * Conventions
 *   - Large quantities (costs, sample counts, memory) are held as log2 values in a double,
 *     so "oo" is INFINITY and there is no overflow for 2^1000-sized numbers.
 *   - Absent cost fields are NAN (doubles) or -1 (integers).
 *   - The number of samples m of an instance is a double so that it can be INFINITY.
 */
#ifndef LEST_H
#define LEST_H

#include <stdbool.h>
#include <stddef.h>
#include <inttypes.h>

#define LEST_VERSION "0.4.0"
/* the commit of malb/lattice-estimator that lest reproduces */
#define LEST_REFERENCE_COMMIT "53da5982597709ba0fdf94ea37a84d822310fd84"

/* ---- noise distributions (estimator/nd.py) ------------------------------------------- */

typedef struct {
    double stddev, mean, density;
    double lo, hi;          /* bounds; +-INFINITY for an unbounded Gaussian */
    int64_t n;                 /* dimension, -1 if unset */
    int64_t p, m;              /* sparse ternary: number of +1 / -1 entries */
    bool sparse_ternary;
    bool gaussian_like;
} le_nd;

le_nd le_nd_gaussian(double stddev);
le_nd le_nd_centered_binomial(int64_t eta);
le_nd le_nd_uniform(double a, double b);
le_nd le_nd_uniform_mod(double q);
le_nd le_nd_tuniform(int64_t b);
le_nd le_nd_sparse_ternary(int64_t p, int64_t m, int64_t n);
le_nd le_nd_resize(le_nd D, int64_t n);
bool le_nd_is_sparse(const le_nd *D);
int64_t le_nd_hamming_weight(const le_nd *D);

/* ---- LWE parameters (estimator/lwe_parameters.py) ------------------------------------- */

typedef struct {
    int64_t n;
    double lnq;             /* natural log of the modulus */
    double q;               /* the modulus rounded to a double (INFINITY above 2^1024) */
    double pow2_gap;        /* log2 of the relative distance of q to the nearest power of two;
                               -INFINITY if q is a power of two */
    int64_t ceil_log2q;        /* ceil(log2 q), exactly (0 if unknown) */
    le_nd Xs, Xe;
    double m;               /* number of samples, INFINITY allowed */
    bool homogeneous;       /* no embedding row tau (NTRU instances); false for LWE */
} le_params;

le_params le_params_make(int64_t n, double lnq, le_nd Xs, le_nd Xe, double m);
/* Sets lnq, q and pow2_gap from the decimal digits of the modulus. Does nothing and leaves the
 * fields untouched if the digits are not a usable decimal integer (le_modulus_digits_valid). */
void le_params_set_modulus(le_params *p, const char *digits);
/* Returns false if m < 1 (InsufficientSamplesError in the reference). */
bool le_params_normalize(le_params *p);

/* ---- validation ------------------------------------------------------------------------ */

/*
 * The estimator is a numerical port, not a parser: it assumes an instance that makes sense, and
 * on a degenerate one (a dimension of zero or NaN, a modulus below 2, a negative sample count)
 * it would report a confident but meaningless cost, or convert a non-representable double to an
 * integer, which is undefined behaviour. Every entry point below validates first and reports an
 * error instead; callers that build an le_params by hand can check it up front with these.
 *
 * Each returns NULL if the instance is usable, otherwise a message (a string literal, so it
 * stays valid) naming what is wrong.
 */
const char *le_params_validate(const le_params *p);

/* The largest dimension and sample count accepted: beyond this the per-instance arrays cannot
 * be sized without overflowing. Far above any realistic parameter set (the HE Standard stops
 * at n = 2^17). */
#define LE_MAX_N ((int64_t)1 << 30)

/*
 * True if `digits` is a usable modulus: a non-empty run of at most LE_MAX_Q_DIGITS decimal
 * digits, with no sign, point, exponent or space. le_params_set_modulus and le_ln_decimal
 * read the digits directly and have no way to signal a bad one, so check before calling them.
 */
#define LE_MAX_Q_DIGITS 8190
bool le_modulus_digits_valid(const char *digits);

/* Converts a double that is meant to be a dimension or sample count to an integer. Returns
 * false (leaving *out alone) for NaN, an infinity, a fractional value, or one outside
 * [-LE_MAX_N, LE_MAX_N]; a float-to-integer conversion out of range is undefined behaviour in C.
 * A negative value converts: the validators report it, which reads better than "cannot parse". */
bool le_to_index(double v, int64_t *out);

/* ---- lattice reduction cost models (estimator/reduction.py) --------------------------- */

typedef enum { LE_RC_MATZOV, LE_RC_ADPS16 } le_rc;

double le_delta(double beta);                    /* root-Hermite factor */
double le_rc_log2(le_rc model, double beta, double d);   /* log2 of the cost of BKZ-beta in dim d */

/* ---- costs --------------------------------------------------------------------------- */

typedef struct {
    double rop, red, svp, mem, m, repetitions;   /* log2 */
    double guess, N;                             /* log2 (dual hybrid) */
    double sieve;                                /* log2 (SIS, infinity norm) */
    double S, prob;                              /* log2 (primal hybrid): guesses made, and
                                                    success probability of one run */
    double delta;
    int64_t beta, d, eta;
    int64_t p, zeta, t, beta_;                      /* dual hybrid: FFT modulus, guessed and FFT
                                                    coordinates, sieving dimension */
    int64_t dreg;                                   /* Arora-GB: degree of regularity */
    int64_t b, t1, t2, ell, n_cod, n_top, n_test;   /* coded-BKW: table size q^b, plain and coded
                                                    steps, and how the n coordinates are split */
    double rop_low;                              /* log2 of a term of rop too small to show in
                                                    `rop`; orders costs whose rop is equal */
    double beta_real;                            /* NTRU dsd: an average block size, not an
                                                    integer (NAN otherwise; beta is then -1) */
    int64_t ell_q;                                  /* SIS large_norm: index of the projected
                                                    sublattice (number of q-vectors + 1) */
    double dsd_remaining;                        /* NTRU dsd: probability left unaccounted when
                                                    the block-size walk ended (NAN otherwise) */
} le_cost;

/* ---- invariant reporting (invariants.c) ----------------------------------------------- */

/*
 * The reference checks beta <= d and eta <= d in Cost.sanity_check, but only the primal attacks
 * and DualHybrid.__call__ call it: plain dual(), coded-BKW, Arora-GB and the dense sublattice
 * attack never do. Two further conditions have no check anywhere: coded-BKW clamps a negative
 * ntop to zero, hiding a split that covers more coordinates than the secret has, and the dense
 * sublattice attack averages block sizes over the cases where it succeeds without reporting the
 * probability it never accounted for.
 *
 * le_invariants reports which of these hold for a cost, as a bitmask. It changes nothing: lest
 * reproduces the reference including where the reference does not look, and this says where
 * that is. `lest --check-invariants` prints it.
 */
enum {
    LE_INV_BETA_GT_D    = 1u << 0,
    LE_INV_ETA_GT_D     = 1u << 1,
    LE_INV_BKW_COORDS   = 1u << 2,
    LE_INV_DSD_RESIDUAL = 1u << 3,
    LE_INV_COUNT        = 4
};

uint32_t le_invariants(const le_params *params, const le_cost *cost);
/* How many coordinates coded-BKW's split runs past n, or 0. The reference's ntest search aims
 * for ntop = 0 and takes the nearest integer either side, so a coordinate or two over is
 * inherent to it; the number is what tells a small overshoot from a real one. */
int64_t le_bkw_coords_over_n(const le_params *params, const le_cost *cost);
/* A description of one bit, or NULL if `bit` is not a single known flag. */
const char *le_invariant_text(uint32_t bit);

typedef enum { LE_OK = 0, LE_INF = 1, LE_ERROR = 2 } le_status;

typedef struct {
    le_status status;
    le_cost cost;
    char error[160];
} le_result;

/* ---- attacks -------------------------------------------------------------------------- */

le_result le_primal_usvp(const le_params *params, le_rc model);
le_result le_primal_bdd(const le_params *params, le_rc model);
/* primal hybrid: guess part of the secret, BDD on the rest. babai: use Babai's algorithm only
 * for the close vector; mitm: meet-in-the-middle over the guesses */
le_result le_primal_hybrid(const le_params *params, le_rc model, bool babai, bool mitm);
le_result le_dual(const le_params *params, le_rc model);
/* Arora-Ge with Groebner bases, composed with guessing part of the secret */
le_result le_arora_gb(const le_params *params);
/* the variant LWE.estimate.rough() uses: bounded noise only (AroraGB.cost_bounded) */
le_result le_arora_gb_bounded(const le_params *params);
/* coded-BKW [C:GuoJohSta15] */
le_result le_coded_bkw(const le_params *params);
/* the dual hybrid of [MATZOV22]; with LE_RC_ADPS16 this is the "rough" Core-SVP estimate */
le_result le_dual_hybrid(const le_params *params, le_rc model);

/* ---- LWE.estimate() (estimate.c) ----------------------------------------------------- */

#define LE_MAX_ATTACKS 10

typedef struct {
    const char *name;
    le_result result;
    double seconds;
    bool shown;             /* listed by the reference's LWE.estimate() */
} le_estimate_entry;

typedef struct {
    int n;
    le_estimate_entry e[LE_MAX_ATTACKS];
    int best;               /* index of the cheapest finite attack, -1 if none */
    char error[160];        /* why the parameters were rejected, when the call returns -1 */
} le_estimate_result;

typedef struct {
    bool rough;             /* LWE.estimate.rough(): Core-SVP model, usvp and dual_hybrid (+ arora-gb) */
    le_rc model;            /* red_cost_model of LWE.estimate() (ignored with rough) */
    const char *deny;       /* comma-separated attack names to skip, or NULL */
    int jobs;               /* attacks run in parallel threads */
} le_estimate_opts;

/* All attacks of LWE.estimate() (or .rough()) on one parameter set. Returns 0, or -1 if the
 * parameters are invalid (m < 1). */
int le_estimate(const le_params *params, const le_estimate_opts *opts, le_estimate_result *out);

/* ---- NTRU (estimator/ntru*.py) --------------------------------------------------------- */

typedef enum { LE_NTRU_MATRIX, LE_NTRU_CIRCULANT, LE_NTRU_FIXED } le_ntru_type;

/* NTRUParameters: LWE parameters with m = n, homogeneous, and the NTRU type (which matters to
 * the dense sublattice attack only). Set the modulus with le_params_set_modulus(&r.p, ...). */
typedef struct {
    le_params p;
    le_ntru_type type;
} le_ntru_params;

le_ntru_params le_ntru_make(int64_t n, double lnq, le_nd Xs, le_nd Xe, double m, le_ntru_type type);
/* NTRUParameters.normalize(): swap secret and noise if the noise is narrower; false if m < 1 */
bool le_ntru_normalize(le_ntru_params *p);
/* NULL if the instance is usable, else a message; see le_params_validate. */
const char *le_ntru_params_validate(const le_ntru_params *p);
/* the dense sublattice attack [AC:DucWoe21] (PrimalDSD); the cost has a real block size */
le_result le_ntru_dsd(const le_ntru_params *params, le_rc model);
/* one attack of NTRU.estimate() by name (usvp, dsd, bdd, bdd_hybrid, bdd_mitm_hybrid), on the
 * normalised parameters as NTRU.estimate() runs it */
le_result le_ntru_attack(const le_ntru_params *params, const char *name, le_rc model);
/* NTRU.estimate(): the five attacks (opts->rough is not supported and ignored) */
int le_ntru_estimate(const le_ntru_params *params, const le_estimate_opts *opts, le_estimate_result *out);

/* ---- SIS (estimator/sis*.py) ------------------------------------------------------------ */

typedef struct {
    int64_t n;                 /* SIS output length (rows) */
    double lnq;
    double q;
    double length_bound;    /* bound on a solution, in the chosen norm */
    double m;               /* SIS input length (columns) */
    bool infinity_norm;     /* l_inf if true, else Euclidean */
} le_sis_params;

/* NULL if the instance is usable, else a message; see le_params_validate. */
const char *le_sis_params_validate(const le_sis_params *p);

/* SIS.estimate()'s lattice attack (estimator/sis_lattice.py), GSA shape */
le_result le_sis_lattice(const le_sis_params *params, le_rc model);
/* SIS.estimate()'s large_norm attack [C:DucEspPos23] (estimator/sis_large_norm.py), ZGSA shape;
 * SIS.estimate() runs it for Euclidean instances with a bound above q (it is infinite otherwise) */
le_result le_sis_large_norm(const le_sis_params *params, le_rc model);

/* ---- modes ---------------------------------------------------------------------------- */

/*
 * Corrected mode: the reference's models and searches, with its numerical defects replaced by
 * accurate computation (see docs/reference-defects.md): exact amplification counts, Babai
 * probabilities from the incomplete beta function's upper tail without NaN, the dual hybrid's
 * constant in double precision, an exact ceil(log2 q), no underflow of tiny probabilities, and
 * coded-BKW without the float overflow for q >= 2^1024.
 * Off by default (faithful mode). Set before estimating; not to be changed while estimates run.
 */
void le_set_corrected(bool on);
bool le_get_corrected(void);

/* ---- numerics (num.c) ----------------------------------------------------------------- */

double le_log2add(double a, double b);           /* log2(2^a + 2^b) */
double le_ln_decimal(const char *digits);        /* ln of a (possibly huge) decimal integer */
double le_beta_cdf(double x, double a, double b);        /* regularised incomplete beta I_x(a,b) */
double le_chi2_cdf(double x, double k);                  /* chi-squared CDF, k degrees of freedom */
double le_digamma(double x);

#endif
