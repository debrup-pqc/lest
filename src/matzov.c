/* Dual hybrid attack of [MATZOV22] / [AC:GuoJoh21]: class MATZOV in estimator/lwe_dual.py */
#include "internal.h"

/* early_abort_range from estimator/util.py: linear search that stops at the first non-improvement */
typedef struct {
    int64_t next, stop, step;
    bool has_next, has_best;
    le_cost best;
} ear;

static void ear_init(ear *r, int64_t start, int64_t stop, int64_t step)
{
    r->next = start;
    r->stop = stop;
    r->step = step;
    r->has_next = true;
    r->has_best = false;
    r->best = le_cost_inf();
}

static bool ear_next(ear *r, int64_t *x)
{
    if (!r->has_next || r->next >= r->stop) return false;
    *x = r->next;
    r->next += r->step;
    return true;
}

static void ear_update(ear *r, le_cost res)
{
    if (!r->has_best) {
        r->has_best = true;
        r->best = res;
    } else if (le_cost_le(&res, &r->best)) {
        r->best = res;
    } else {
        r->has_next = false;
    }
}

/* round x to `bits` significant bits (the reference evaluates one constant with .n(30)) */
static double round_bits(double x, int bits)
{
    int e;
    if (x == 0 || !isfinite(x)) return x;
    double mant = frexp(x, &e);
    return ldexp(rint(ldexp(mant, bits)), e - bits);
}

/* the same for a number given by its log2 */
static double log2_round_bits(double l2, int bits)
{
    if (!isfinite(l2)) return l2;
    double e = floor(l2);
    double mant = exp2(l2 - e);                         /* in [1, 2) */
    mant = ldexp(rint(ldexp(mant, bits - 1)), 1 - bits);
    return e + le_log2(mant);
}

/*
 * tmp_a = exp(8 a exp(-2a) tanh(a)).n(30) with a = pi^2 stddev^2, as the reference gets it.
 *
 * Sage rewrites the expression as cosh(u) - sinh(u) with
 *     u = -c pi^2 cosh(2a) tanh(a) + c pi^2 sinh(2a) tanh(a),   c = 8 stddev^2,
 * and .n(30) evaluates that tree in 30-bit arithmetic. cosh(2a) - sinh(2a) = exp(-2a) then
 * cancels catastrophically: for stddev >~ 0.75 both terms round to the same number and the
 * result is exactly 1; for 0.65 <~ stddev <~ 0.75 only a few bits survive. We follow the same
 * steps with every operation rounded to 30 bits. The order in which Sage multiplies the four
 * factors is not fully pinned down, so in the range where few bits survive this can differ
 * from the reference in the last surviving bits (see docs/faithfulness.md, item 4).
 */
static double tmp_a_30bit(double sd)
{
    const int B = 30;
    /* For large stddev cosh(2a) and sinh(2a) overflow a double, though not a Sage real. Long
     * before that (stddev >~ 0.82) the two terms round to the same 30-bit number and the
     * reference gets exactly 1, so return that rather than inf - inf. */
    if (2 * M_PI * M_PI * sd * sd > 700) return 1.0;
    double pi30 = round_bits(M_PI, B);
    double pi2 = round_bits(pi30 * pi30, B);
    double s2 = sd * sd;
    double a2 = round_bits(round_bits(2 * s2, B) * pi2, B);
    double a1 = round_bits(round_bits(s2, B) * pi2, B);
    double C = round_bits(cosh(a2), B), S = round_bits(sinh(a2), B), T = round_bits(tanh(a1), B);
    double c = round_bits(round_bits(8 * s2, B) * pi2, B);
    double t1 = round_bits(round_bits(-c * T, B) * C, B);
    double t2 = round_bits(round_bits(c * T, B) * S, B);
    double u = round_bits(t1 + t2, B);
    return round_bits(round_bits(cosh(u), B) - round_bits(sinh(u), B), B);
}

/* quantities that depend on the secret distribution only */
typedef struct {
    double H;               /* MATZOV.Hf: entropy of the secret, in bits */
    double log2_coeff;
    double log2_enum_base;  /* log2(2 * tmp_a) */
} secret_consts;

static secret_consts secret_constants(const le_nd *Xs)
{
    secret_consts s;
    double sd = Xs->stddev;
    double alpha = M_PI * M_PI * sd * sd;
    s.H = (0.5 + log(sqrt(2 * M_PI) * sd) + log(1 / tanh(alpha))) / log(2.0);
    s.log2_coeff = le_log2(1 / (1 - exp(-1 / 2.0 / (sd * sd))));
    double tmp_a = le_corrected ? exp(8 * alpha * exp(-2 * alpha) * tanh(alpha)) : tmp_a_30bit(sd);
    s.log2_enum_base = le_log2(2 * tmp_a);
    return s;
}

/* MATZOV.cost (Theorem 7.6) with m = n and beta_sieve chosen by the cost model */
static le_cost matzov_cost(const le_params *P, const secret_consts *S, le_rc model,
                           int64_t beta, int64_t p, int64_t k_enum, int64_t k_fft)
{
    double n = P->n, m = P->n;
    double k_lat = n - k_fft - k_enum;
    double ss = P->Xs.stddev;

    /* MATZOV.Nf: number of samples needed to distinguish, with beta_sieve = beta */
    double ln_lsigma = (m / (m + k_lat)) * log(P->Xe.stddev)
                     + (k_lat / (m + k_lat)) * (log(ss) + P->lnq)
                     + 0.5 * log(4 / 3.0)
                     + 0.5 * log(beta / 2.0 / M_PI / M_E)
                     + (m + k_lat - beta) * log(le_delta(beta));
    double x = exp(ln_lsigma + log(M_PI) - P->lnq);
    double y = ss * M_PI / p;
    double ln_N = 4 * x * x + k_fft / 3.0 * y * y
                + log(k_enum * S->H + k_fft * log((double)p) + log(1 / 0.5));
    double log2_N = ln_N / M_LN2;
    double N_linear = log2_N < 1000 ? exp(ln_N) : NAN;

    le_short_vectors sv = le_rc_short_vectors(model, beta, (int64_t)(k_lat + m), log2_N, N_linear);
    double T_sample = sv.cost;

    /* T_fftf(k_fft, p) + T_tablef(N) = 32^2 k p^(k+1) + 4 (5*32) N */
    double T_fft = k_fft > 0 ? le_log2(1024.0 * k_fft) + (k_fft + 1) * le_log2((double)p) : -INFINITY;
    double T_table = le_log2(640.0) + log2_N;
    double T_guess = S->log2_coeff + k_enum * S->log2_enum_base + k_enum * S->H
                   + le_log2add(T_fft, T_table);
    double rop_low = -INFINITY;
    if (k_enum > 0) {
        /*
         * In the reference the 30-bit constant tmp_a drags the numeric part of T_guess down to
         * 30 bits, while the factor e^(-k_enum/2) stays symbolic. T_sample + T_guess is then a
         * symbolic sum that Sage compares exactly, however small T_guess is.
         */
        T_guess = (le_corrected ? T_guess : log2_round_bits(T_guess, 30)) - k_enum / 2.0 / M_LN2;
        rop_low = T_guess;
    } else if (isfinite(T_sample)) {
        /*
         * Plain 53-bit addition: the sum is T_sample plus a whole number of units in its last
         * place, and a T_guess below half a unit is absorbed (rop == T_sample exactly).
         */
        double ulp = floor(T_sample) - 52;
        if (T_guess - ulp < 60) {
            double k = rint(exp2(T_guess - ulp));
            if (k > 0) rop_low = ulp + le_log2(k);
        } else {
            rop_low = T_guess;
        }
    }
    double rop = le_log2add(T_sample, rop_low);

    le_cost c = le_cost_inf();
    c.rop = rop;
    /* an infinite rop is a symbolic +Infinity in the reference, and Sage cannot decide
     * +Infinity <= +Infinity: every comparison of two such costs is False */
    if (rop == INFINITY) rop_low = NAN;
    c.rop_low = rop_low;
    c.red = T_sample;
    c.guess = T_guess;
    c.beta = beta;
    c.p = p;
    c.zeta = k_enum;
    c.t = k_fft;
    c.beta_ = sv.sieve_dim;
    c.N = log2_N;
    c.m = le_log2(m);
    return c;
}

le_result le_dual_hybrid(const le_params *params, le_rc model)
{
    le_params P = *params;
    if (!le_params_normalize(&P)) return le_result_error("InsufficientSamplesError: m < 1");
    secret_consts S = secret_constants(&P.Xs);

    ear rp, re, rf;
    int64_t p, k_enum, k_fft, beta;
    /* p ranges over [2, q); for a huge q the loop ends by early abort long before */
    /*
     * llround() of a value of 2^63 or more is undefined in C; the stop is clamped to INT64_MAX
     * there (what arm64 does in hardware, on which the port was validated) so that every
     * platform searches the same range
     */
    double q = exp(P.lnq);
    int64_t p_stop = P.lnq >= 60 ? ((int64_t)1 << 62) : q >= 0x1p63 ? INT64_MAX : (int64_t)llround(q);
    ear_init(&rp, 2, p_stop, 1);
    while (ear_next(&rp, &p)) {
        ear_init(&re, 0, P.n, 10);
        while (ear_next(&re, &k_enum)) {
            ear_init(&rf, 0, P.n - k_enum, 10);
            while (ear_next(&rf, &k_fft)) {
                int64_t max_beta = (int64_t)fmax(fmin(P.m - k_enum - k_fft, LE_MAX_BETA), 40 + 1);
                le_lm it;
                le_lm_init(&it, 40, max_beta, 1);
                while (le_lm_next(&it, &beta))
                    le_lm_update(&it, matzov_cost(&P, &S, model, beta, p, k_enum, k_fft));
                ear_update(&rf, it.best);
                le_lm_free(&it);
            }
            ear_update(&re, rf.best);
        }
        ear_update(&rp, re.best);
        /* if t == 0 then p is irrelevant: stop once that has been seen for a second p */
        if (rp.best.t == 0 && p > 2) break;
    }

    le_result r;
    r.cost = rp.best;
    r.error[0] = 0;
    r.status = r.cost.rop < INFINITY ? LE_OK : LE_INF;
    return r;
}
