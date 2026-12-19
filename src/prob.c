/* Success-probability amplification: estimator/prob.py */
#include "internal.h"

/*
 * prob.amplify works in RealField(prec) with prec = max(53, 2*ceil(|log2 p|), ...) capped at
 * 2048 bits. That is only just enough to see the leading bits of a tiny p next to 1, so
 * "1 - y" is rounded coarsely and the returned count is quantised. We reproduce that rounding
 * rather than the mathematically exact value.
 */
static int amplify_prec(double p, double target)
{
    double prec = 53;
    prec = fmax(prec, 2 * ceil(fabs(le_log2(p))));
    prec = fmax(prec, 2 * ceil(fabs(le_log2(1 - p))));
    prec = fmax(prec, 2 * ceil(fabs(le_log2(target))));
    prec = fmax(prec, 2 * ceil(fabs(le_log2(1 - target))));
    return (int)fmin(prec, 2048);
}

/* log(1 - y) as computed in RealField(prec), for y = mant * 2^exp2 with 0 < y < 1 */
static double log_one_minus(double mant, int exp2, int prec)
{
    if (prec == 53) return log(1 - ldexp(mant, exp2));
    double scaled = ldexp(mant, exp2 + prec);       /* y in units of the last place of 1 - y */
    if (scaled < 0x1p53) return log1p(-ldexp(rint(scaled), -prec));
    return log1p(-ldexp(mant, exp2));               /* y is exactly representable */
}

/* the exact count ceil(log(1 - target) / log(1 - p)), as log2 */
static double amplify_exact(double target, double p)
{
    double l = log1p(-p);
    double trials = log(1 - target) / l;
    if (isinf(trials)) return le_log2(-log(1 - target)) - le_log2(-l);
    if (trials < 0x1p53) trials = ceil(trials);
    return le_log2(trials);
}

double le_amplify_log2(double target, double p)
{
    if (target < p) return 0;
    if (p == 0.0) return INFINITY;
    if (le_corrected) return amplify_exact(target, p);
    /* ceil(log(1 - target) / log(1 - p)) */
    double l = log_one_minus(p, 0, amplify_prec(p, target));
    double trials = log(1 - target) / l;
    if (isinf(trials) && l != 0)        /* beyond double range for a subnormal p */
        return le_log2(-log(1 - target)) - le_log2(-l);
    if (trials < 0x1p53) trials = ceil(trials);
    return le_log2(trials);
}

double le_amplify_sigma_log2(double target, double s, double *linear)
{
    *linear = NAN;
    if (s > 16) return INFINITY;
    if (le_corrected) {
        /* ceil(2 log(2 - 2 target) / log(1 - adv^2)), adv = exp(-pi s^2), without a precision cut */
        double log2_adv = -M_PI * s * s / M_LN2;
        if (target < exp2(log2_adv)) { *linear = 1; return 0; }
        double num = 2 * log(2 - 2 * target);
        if (log2_adv > -500) {
            double a2 = exp2(2 * log2_adv);
            double m = num / log1p(-a2);
            if (m < 0x1p53) { m = ceil(m); *linear = m; }
            else if (m < 0x1p1000) *linear = m;
            return le_log2(m);
        }
        return le_log2(-num) - 2 * log2_adv;
    }
    double advantage = exp(-M_PI * s * s);
    /* amplify(target, advantage, majority=True): ceil(2 log(2 - 2 target) / log(1 - advantage^2)) */
    if (target < advantage) { *linear = 1; return 0; }
    if (advantage == 0.0) return INFINITY;
    int prec = amplify_prec(advantage, target);
    double num = 2 * log(2 - 2 * target);       /* negative */

    int e;
    double mant = frexp(advantage, &e);
    double scaled = ldexp(mant * mant, 2 * e + prec);
    if (prec == 53 || scaled >= 0x1p53) {
        double m = ceil(num / log_one_minus(mant * mant, 2 * e, prec));
        *linear = m;
        return le_log2(m);
    }
    double j = rint(scaled);
    if (j == 0) return INFINITY;                /* 1 - advantage^2 rounds to 1: division by zero */
    /* log(1 - j 2^-prec) = -j 2^-prec to far more digits than a double holds */
    double log2m = le_log2(-num) + prec - le_log2(j);
    if (log2m < 1000) {
        double m = -num * ldexp(1 / j, prec);
        if (m < 0x1p53) m = ceil(m);
        *linear = m;
        return le_log2(m);
    }
    return log2m;
}

/* prob.amplify(target, p) for a probability given by its log2 (it may be far below DBL_MIN) */
double le_amplify_from_log2(double target, double log2_p)
{
    if (log2_p > -1000) return le_amplify_log2(target, exp2(log2_p));
    double log2_num = le_log2(-log(1 - target));
    if (le_corrected) return log2_num - log2_p;
    /* the reference works with at most 2048 bits: 1 - p keeps p only in units of 2^-2048 */
    double bits = 2048 + log2_p;
    if (2 * ceil(-log2_p) <= 2048 || bits >= 53) return log2_num - log2_p;
    double j = rint(exp2(bits));
    if (j == 0) return INFINITY;
    return log2_num + 2048 - le_log2(j);
}
