/* Noise distributions and LWE parameters: estimator/nd.py, estimator/lwe_parameters.py */
#include "internal.h"

#include <stdlib.h>

static le_nd nd_base(void)
{
    le_nd D = {0};
    D.n = -1;
    D.density = 1.0;
    D.lo = -INFINITY;
    D.hi = INFINITY;
    return D;
}

static double binomial(int64_t n, int64_t k)
{
    return exp(lgamma(n + 1.0) - lgamma(k + 1.0) - lgamma(n - k + 1.0));
}

le_nd le_nd_gaussian(double stddev)
{
    le_nd D = nd_base();
    D.stddev = stddev;
    D.density = fmax(0.0, 1 - 1 / (sqrt(2 * M_PI) * stddev));
    D.gaussian_like = true;
    return D;
}

le_nd le_nd_centered_binomial(int64_t eta)
{
    le_nd D = nd_base();
    D.stddev = sqrt(eta / 2.0);
    /*
     * density = 1 - C(2eta, eta) / 4^eta, the probability of a non-zero coefficient. The
     * reference evaluates it over the rationals; here the binomial coefficient passes through a
     * double, which it outgrows at eta ~ 512 (and the product then becomes inf or NaN, giving a
     * "density" of -inf where the true one is just under 1). Past that point the same quantity
     * is computed through its logarithm, which holds for any eta; below it the original
     * expression is kept, so the value does not move for any distribution in use.
     */
    double c = binomial(2 * eta, eta);
    if (isfinite(c)) {
        D.density = 1 - round(c) * exp2(-2.0 * eta);
    } else {
        double ln_p0 = lgamma(2.0 * eta + 1) - 2 * lgamma(eta + 1.0) - 2.0 * eta * M_LN2;
        D.density = -expm1(ln_p0);
    }
    D.lo = -eta;
    D.hi = eta;
    D.gaussian_like = true;
    return D;
}

le_nd le_nd_uniform(double a, double b)
{
    le_nd D = nd_base();
    a = ceil(a);
    b = floor(b);
    double m = b - a + 1;
    D.mean = (a + b) / 2;
    D.stddev = sqrt((m * m - 1) / 12);
    D.lo = a;
    D.hi = b;
    D.density = (a <= 0 && b >= 0) ? 1 - 1 / m : 1;
    return D;
}

le_nd le_nd_uniform_mod(double q)
{
    double a = -floor(q / 2);
    return le_nd_uniform(a, a + q - 1);
}

le_nd le_nd_tuniform(int64_t b)
{
    le_nd D = nd_base();
    /*
     * stddev = sqrt((2^(2b+1) + 1) / 6). The square overflows a double from b = 512 even though
     * its square root is representable to b = 1023, so above that the root is taken in the
     * exponent instead (where the + 1 is far below the last bit and drops out exactly).
     */
    double v = exp2(2.0 * b + 1);
    D.stddev = isfinite(v) ? sqrt((v + 1) / 6) : exp2((2.0 * b + 1 - le_log2(6.0)) / 2);
    D.lo = -exp2(b);
    D.hi = exp2(b);
    D.density = 1 - 1 / exp2(b + 1.0);
    return D;
}

le_nd le_nd_sparse_ternary(int64_t p, int64_t m, int64_t n)
{
    le_nd D = nd_base();
    if (n < 0) n = 0;
    D.sparse_ternary = true;
    D.p = p;
    D.m = m;
    D.n = n;
    D.mean = n == 0 ? 0 : (double)(p - m) / n;
    D.density = n == 0 ? 0 : (double)(p + m) / n;
    D.stddev = sqrt(D.density - D.mean * D.mean);
    D.lo = m == 0 ? 0 : -1;
    D.hi = p == 0 ? 0 : 1;
    return D;
}

le_nd le_nd_resize(le_nd D, int64_t n)
{
    if (D.sparse_ternary) return le_nd_sparse_ternary(D.p, D.m, n);
    D.n = n;
    return D;
}

bool le_nd_is_sparse(const le_nd *D)
{
    return D->sparse_ternary || D->density < 0.5;
}

int64_t le_nd_hamming_weight(const le_nd *D)
{
    if (D->sparse_ternary) return D->p + D->m;
    return lrint((double)D->n * D->density);    /* Python round(): ties to even */
}

le_params le_params_make(int64_t n, double lnq, le_nd Xs, le_nd Xe, double m)
{
    le_params p;
    p.n = n;
    p.lnq = lnq;
    p.q = exp(lnq);
    p.pow2_gap = 0;
    p.ceil_log2q = 0;
    p.m = m;
    p.Xs = le_nd_resize(Xs, n);
    /*
     * Xe is resized to the number of samples (LWEParameters.__post_init__). m is a double and
     * can be anything the caller passes, so it is only converted when the conversion is defined;
     * a value that is not a usable sample count is left for le_params_validate to reject, and
     * the dimension of Xe does not matter to any attack before that.
     */
    int64_t me;
    p.Xe = le_to_index(m, &me) ? le_nd_resize(Xe, me) : Xe;
    p.homogeneous = false;
    return p;
}

/* same instance with other distributions and sample count (keeps the modulus fields) */
void le_params_replace(le_params *p, le_nd Xs, le_nd Xe, double m)
{
    le_params r = le_params_make(p->n, p->lnq, Xs, Xe, m);
    r.q = p->q;
    r.pow2_gap = p->pow2_gap;
    r.ceil_log2q = p->ceil_log2q;
    *p = r;
}

bool le_modulus_digits_valid(const char *digits)
{
    if (!digits) return false;
    size_t len = 0;
    for (; digits[len]; len++)
        if (digits[len] < '0' || digits[len] > '9') return false;
    return len > 0 && len <= LE_MAX_Q_DIGITS;
}

bool le_to_index(double v, int64_t *out)
{
    if (isnan(v) || isinf(v)) return false;
    /* negatives pass: converting them is well defined in this range, and the validators give a
     * better message for a negative dimension than "cannot parse" would */
    if (v < -(double)LE_MAX_N || v > (double)LE_MAX_N) return false;
    if (v != floor(v)) return false;
    *out = (int64_t)v;
    return true;
}

void le_params_set_modulus(le_params *p, const char *digits)
{
    if (!le_modulus_digits_valid(digits)) return;
    p->lnq = le_ln_decimal(digits);
    p->q = strtod(digits, NULL);
    p->pow2_gap = le_pow2_gap(digits, &p->ceil_log2q);
}

/*
 * A distribution the attacks can work with. Both messages of each pair are spelled out so that
 * every message stays a string literal and needs no storage of its own.
 */
static const char *validate_nd(const le_nd *D, int64_t n, bool secret)
{
#define LE_ND_ERR(s, e) return secret ? "ValueError: Xs " s : "ValueError: Xe " e
    if (isnan(D->stddev) || isinf(D->stddev) || D->stddev < 0)
        LE_ND_ERR("has no finite non-negative standard deviation",
                  "has no finite non-negative standard deviation");
    if (isnan(D->mean) || isinf(D->mean)) LE_ND_ERR("has no finite mean", "has no finite mean");
    /* every distribution of nd.py has a density (the probability of a non-zero coefficient) in
     * [0, 1]; outside it the parameters it was built from were not the ones it takes */
    if (!(D->density >= 0 && D->density <= 1))
        LE_ND_ERR("has a density outside [0, 1]", "has a density outside [0, 1]");
    if (D->lo > D->hi) LE_ND_ERR("has an empty support", "has an empty support");
    if (D->sparse_ternary) {
        if (D->p < 0 || D->m < 0) LE_ND_ERR("needs p, m >= 0", "needs p, m >= 0");
        if (D->p + D->m > n) LE_ND_ERR("has p + m > n", "has p + m > n");
    }
#undef LE_ND_ERR
    return NULL;
}

const char *le_params_validate(const le_params *p)
{
    if (p->n < 1) return "ValueError: n < 1";
    if (p->n > LE_MAX_N) return "ValueError: n above LE_MAX_N";
    if (isnan(p->lnq)) return "ValueError: the modulus q is not a number";
    if (p->lnq < M_LN2) return "ValueError: q < 2";      /* -INFINITY for q = 0 */
    if (isinf(p->lnq)) return "ValueError: the modulus q is not finite";
    if (isnan(p->m) || p->m < 1) return "InsufficientSamplesError: m < 1";
    if (!isinf(p->m) && p->m > (double)LE_MAX_N) return "ValueError: m above LE_MAX_N";
    if (!isinf(p->m) && p->m != floor(p->m)) return "ValueError: m is not an integer";
    const char *e = validate_nd(&p->Xs, p->n, true);
    if (e) return e;
    return validate_nd(&p->Xe, p->n, false);
}

/* validate, then normalise as the reference does; NULL if the instance is ready to estimate */
const char *le_params_prepare(le_params *p)
{
    const char *e = le_params_validate(p);
    if (e) return e;
    if (!le_params_normalize(p)) return "InsufficientSamplesError: m < 1";
    return NULL;
}

bool le_params_normalize(le_params *p)
{
    if (p->m < 1) return false;
    if (p->Xe.stddev < p->Xs.stddev && p->m >= 2 * p->n)
        le_params_replace(p, p->Xe, p->Xe, p->m - p->n);
    else if (p->Xe.stddev < p->Xs.stddev && p->m == p->n)
        le_params_replace(p, p->Xe, p->Xs, p->n);
    return true;
}
