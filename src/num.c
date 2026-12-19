#include "internal.h"

#include <float.h>
#include <stdlib.h>
#include <string.h>

double le_log2add(double a, double b)
{
    if (isnan(a)) return b;
    if (isnan(b)) return a;
    if (a < b) { double t = a; a = b; b = t; }
    if (isinf(a) || b == -INFINITY) return a;
    return a + log1p(exp2(b - a)) / M_LN2;
}

double le_ln_decimal(const char *digits)
{
    size_t len = strlen(digits);
    if (len <= 15) return log(strtod(digits, NULL));
    /* d.ddd... x 10^(len-1): strtod rounds the mantissa correctly from as many digits as we give it */
    char buf[48];
    size_t k = len < 40 ? len : 40;
    buf[0] = digits[0];
    buf[1] = '.';
    memcpy(buf + 2, digits + 1, k - 1);
    buf[k + 1] = 0;
    return log(strtod(buf, NULL)) + (double)(len - 1) * M_LN10;
}

/* ln B(a, b) without the cancellation that lgamma(a) - lgamma(a+b) suffers for large a */
static double ln_beta(double a, double b)
{
    if (a < b) { double t = a; a = b; b = t; }
    if (a < 40) return lgamma(a) + lgamma(b) - lgamma(a + b);
    /* lgamma(a) - lgamma(a+b) by Stirling: (x-1/2)ln x - x + 1/(12x) - 1/(360x^3) + ... */
    double c = a + b;
    double s = -(a - 0.5) * log1p(b / a) - b * log(c) + b
             + (1 / a - 1 / c) / 12 - (1 / (a * a * a) - 1 / (c * c * c)) / 360
             + (1 / pow(a, 5) - 1 / pow(c, 5)) / 1260;
    return lgamma(b) + s;
}

/*
 * The reference evaluates the Beta CDF with GSL (gsl_cdf_beta_P, via Sage's RealDistribution).
 * GSL's continued fraction gives up after 512 iterations and returns NaN, which happens for
 * large a and makes the reference treat an attack configuration as infeasible. To take the same
 * decisions we port GSL 2.7's cdf/beta_inc.c operation for operation, NaN included.
 *
 * Where the convergence (and so the NaN) depends on it, the port also follows how the reference's
 * GSL was compiled: its build (clang, arm64) contracts `1.0 + coeff * den_term` and the prefactor
 * sum into fused multiply-adds. Those are written as fma() so that every platform takes the same
 * path; everything else is compiled without contraction, like the reference's Python arithmetic.
 */
static double gsl_beta_cont_frac(double a, double b, double x, double epsabs)
{
    const unsigned int max_iter = 512;
    const double cutoff = 2.0 * DBL_MIN;
    unsigned int iter_count = 0;
    double cf;

    double num_term = 1.0;
    double den_term = 1.0 - (a + b) * x / (a + 1.0);

    if (fabs(den_term) < cutoff) den_term = NAN;

    den_term = 1.0 / den_term;
    cf = den_term;

    while (iter_count < max_iter) {
        const int k = (int)iter_count + 1;
        double coeff = k * (b - k) * x / (((a - 1.0) + 2 * k) * (a + 2 * k));
        double delta_frac;

        /* first step */
        den_term = fma(coeff, den_term, 1.0);
        num_term = 1.0 + coeff / num_term;
        if (fabs(den_term) < cutoff) den_term = NAN;
        if (fabs(num_term) < cutoff) num_term = NAN;
        den_term = 1.0 / den_term;
        delta_frac = den_term * num_term;
        cf *= delta_frac;

        coeff = -(a + k) * (a + b + k) * x / ((a + 2 * k) * (a + 2 * k + 1.0));

        /* second step */
        den_term = fma(coeff, den_term, 1.0);
        num_term = 1.0 + coeff / num_term;
        if (fabs(den_term) < cutoff) den_term = NAN;
        if (fabs(num_term) < cutoff) num_term = NAN;
        den_term = 1.0 / den_term;
        delta_frac = den_term * num_term;
        cf *= delta_frac;

        if (fabs(delta_frac - 1.0) < 2.0 * DBL_EPSILON) break;
        if (cf * fabs(delta_frac - 1.0) < epsabs) break;

        ++iter_count;
    }

    if (iter_count >= max_iter) return NAN;
    return cf;
}

/* gsl_cdf_beta_P(x, a, b), i.e. beta_inc_AXPY(1, 0, a, b, x) */
double le_beta_cdf(double x, double a, double b)
{
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;

    if (a > 1e5 && b == 0.5 && x > a / (a + b)) {
        /* asymptotic regime, large a, small b, x > peak [AS 26.5.17]: Q(b, -N log x).
         * The callers only use b = 1/2, where Q(1/2, y) = erfc(sqrt(y)). */
        double N = a + (b - 1.0) / 2.0;
        return erfc(sqrt(-N * log(x)));
    }

    double ln_pre = fma(b, log1p(-x), fma(a, log(x), -ln_beta(a, b)));
    double prefactor = exp(ln_pre);

    if (x < (a + 1.0) / (a + b + 2.0)) {
        /* continued fraction applied directly */
        double cf = gsl_beta_cont_frac(a, b, x, 0.0);
        return prefactor * cf / a;
    }
    /* continued fraction after the hypergeometric transformation */
    double epsabs = fabs(1.0 / (prefactor / b)) * DBL_EPSILON;
    double cf = gsl_beta_cont_frac(b, a, 1.0 - x, epsabs);
    double term = prefactor * cf / b;
    return 1 - term;
}

/*
 * log2 of the relative distance between the decimal integer q and the nearest power of two
 * (-INFINITY if q is one). Sage gives up on ceil(log(q)/log(2)) when q is so close to a power
 * of two that 256 bits cannot tell on which side it lies.
 */
double le_pow2_gap(const char *digits, int64_t *ceil_log2)
{
    size_t len = strlen(digits);
    size_t cap = len / 9 + 2, n = 1;
    unsigned int *w = calloc(cap, sizeof *w);      /* little-endian base 2^32 */
    if (!w) return 0;
    for (size_t k = 0; k < len; k++) {
        unsigned long long carry = (unsigned long long)(digits[k] - '0');
        for (size_t i = 0; i < n; i++) {
            unsigned long long v = (unsigned long long)w[i] * 10 + carry;
            w[i] = (unsigned int)v;
            carry = v >> 32;
        }
        if (carry) w[n++] = (unsigned int)carry;
    }
    int64_t bits = 0;                                  /* bit length of q */
    for (int k = 31; k >= 0; k--)
        if (w[n - 1] >> k & 1) { bits = (int64_t)(n - 1) * 32 + k + 1; break; }
    /* r1 = q - 2^(bits-1): highest set bit below the top one */
    int64_t hi1 = -1, hi2 = -1;
    for (int64_t k = bits - 2; k >= 0; k--)
        if (w[k / 32] >> (k % 32) & 1) { hi1 = k; break; }
    /* r2 = 2^bits - q: its top bit is at the highest zero bit of q - 1 (two's complement) */
    if (hi1 >= 0) {
        int64_t low = 0;                               /* lowest set bit of q */
        while (!(w[low / 32] >> (low % 32) & 1)) low++;
        for (int64_t k = bits - 1; k >= 0; k--) {
            int bit = (int)(w[k / 32] >> (k % 32) & 1);
            int neg = k > low ? !bit : bit;         /* bit k of 2^bits - q */
            if (neg) { hi2 = k; break; }
        }
    }
    free(w);
    if (ceil_log2) *ceil_log2 = hi1 < 0 ? bits - 1 : bits;     /* = (q - 1).bit_length() */
    if (hi1 < 0) return -INFINITY;
    double g1 = (double)(hi1 + 1 - (bits - 1)), g2 = (double)(hi2 + 1 - bits);
    return g1 < g2 ? g1 : g2;
}

/* continued fraction for I_x(a, b) (modified Lentz), run to convergence */
static double beta_cf_full(double x, double a, double b)
{
    const double tiny = 1e-300;
    double qab = a + b, qap = a + 1, qam = a - 1;
    double c = 1, d = 1 - qab * x / qap;
    if (fabs(d) < tiny) d = tiny;
    d = 1 / d;
    double h = d;
    for (int64_t m = 1; m <= 10000000; m++) {
        double m2 = 2.0 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1 + aa * d; if (fabs(d) < tiny) d = tiny;
        c = 1 + aa / c; if (fabs(c) < tiny) c = tiny;
        d = 1 / d;
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1 + aa * d; if (fabs(d) < tiny) d = tiny;
        c = 1 + aa / c; if (fabs(c) < tiny) c = tiny;
        d = 1 / d;
        double del = d * c;
        h *= del;
        if (fabs(del - 1) < 1e-16) break;
    }
    return h;
}

double le_ln_beta_inc(double x, double a, double b)
{
    if (x <= 0) return -INFINITY;
    if (x >= 1) return 0;
    double ln_front = a * log(x) + b * log1p(-x) - ln_beta(a, b);
    if (x < (a + 1) / (a + b + 2)) return ln_front + log(beta_cf_full(x, a, b)) - log(a);
    /* I_x(a, b) = 1 - I_(1-x)(b, a), the latter small */
    return log1p(-exp(ln_front) * beta_cf_full(1 - x, b, a) / b);
}

/* ---- chi-squared CDF and digamma (NTRU dense sublattice attack) ------------------------- */

/* log(1 + t) - t, accurately also for small t */
static double log1pmx(double t)
{
    if (fabs(t) > 0.1) return log1p(t) - t;
    /* -t^2/2 + t^3/3 - ... */
    double s = 0, p = -t;
    for (int k = 2; k < 60; k++) {
        p *= -t;
        double term = -p / k;
        s += term;
        if (fabs(term) < 1e-18 * fabs(s)) break;
    }
    return s;
}

/* ln of D(a, x) = x^a e^-x / Gamma(a + 1), without the cancellation of a ln x - lgamma(a+1) */
static double ln_gamma_D(double a, double x)
{
    if (a < 10) return a * log(x) - x - lgamma(a + 1);
    double t = (x - a) / a;
    double corr = 1 / (12 * a) - 1 / (360 * a * a * a) + 1 / (1260 * pow(a, 5)) - 1 / (1680 * pow(a, 7));
    /* a ln(x/a) - (x - a); near x = a through log1p, where the two terms cancel */
    double main = fabs(t) < 0.5 ? a * log1pmx(t) : a * log(x / a) - (x - a);
    return main - 0.5 * log(2 * M_PI * a) - corr;
}

/* regularised lower incomplete gamma P(a, x) for x < a, by its series */
static double gamma_P_series(double a, double x)
{
    double sum = 1, term = 1;
    for (int k = 1; k < 100000; k++) {
        term *= x / (a + k);
        sum += term;
        if (term < sum * DBL_EPSILON * 0.25) break;
    }
    return exp(ln_gamma_D(a, x)) * sum;
}

/* regularised upper incomplete gamma Q(a, x) for x >= a, by its continued fraction (Lentz) */
static double gamma_Q_cf(double a, double x)
{
    const double tiny = 1e-300;
    double b = x + 1 - a, c = 1 / tiny, d = 1 / b, h = d;
    for (int i = 1; i < 100000; i++) {
        double an = -i * (i - a);
        b += 2;
        d = an * d + b;
        if (fabs(d) < tiny) d = tiny;
        c = b + an / c;
        if (fabs(c) < tiny) c = tiny;
        d = 1 / d;
        double del = d * c;
        h *= del;
        if (fabs(del - 1) < DBL_EPSILON * 0.25) break;
    }
    return exp(ln_gamma_D(a, x)) * a * h;      /* x^a e^-x / Gamma(a) times the fraction */
}

/*
 * The chi-squared CDF with k degrees of freedom, as Sage's RealDistribution('chisquared', k)
 * evaluates it (GSL gsl_cdf_chisq_P: P(k/2, x/2), or 1 - Q(k/2, x/2) at or above the mean).
 * Relative accuracy about 1e-14 (tests/test_chi2.c against Sage).
 */
double le_chi2_cdf(double x, double k)
{
    if (!(x > 0)) return 0;
    double a = k / 2, y = x / 2;
    /* GSL's choice of branch: the series below the mean, except within a standard deviation of
     * it (and from x = 20 up), where it takes 1 - Q from the continued fraction */
    if (y < a && (y < 20 || y < 0.5 * a || (y - a) * (y - a) >= a)) return gamma_P_series(a, y);
    if (k <= 200 && k == floor(k) && y >= a) {
        /* integer k at or above the mean: Q is a finite sum of positive terms (and erfc for odd k),
         * much cheaper than the continued fraction and as accurate */
        double Q, term;
        int64_t kk = (int64_t)k;
        if (kk % 2 == 0) {
            term = exp(-y);
            Q = term;
            for (int64_t j = 1; j < kk / 2; j++) { term *= y / j; Q += term; }
        } else {
            double sy = sqrt(y);
            Q = erfc(sy);
            term = exp(-y) * sy / sqrt(M_PI) * 2;      /* y^(1/2) e^-y / Gamma(3/2) */
            for (int64_t j = 1; j <= kk / 2; j++) {
                Q += term;
                term *= y / (j + 0.5);
            }
        }
        return 1 - Q;
    }
    return 1 - gamma_Q_cf(a, y);
}

/* scipy.special.digamma for x > 0 */
double le_digamma(double x)
{
    double r = 0;
    while (x < 10) { r -= 1 / x; x += 1; }
    double x2 = 1 / (x * x);
    /* ln x - 1/(2x) - sum B_2k / (2k x^2k) */
    double s = x2 * (1.0 / 12 - x2 * (1.0 / 120 - x2 * (1.0 / 252 - x2 * (1.0 / 240 - x2 * (1.0 / 132
             - x2 * (691.0 / 32760 - x2 / 12))))));
    return r + log(x) - 0.5 / x - s;
}
