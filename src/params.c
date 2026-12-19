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
    D.density = 1 - round(binomial(2 * eta, eta)) * exp2(-2.0 * eta);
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
    D.stddev = sqrt((exp2(2.0 * b + 1) + 1) / 6);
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
    p.Xe = isinf(m) ? Xe : le_nd_resize(Xe, (int64_t)m);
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

void le_params_set_modulus(le_params *p, const char *digits)
{
    p->lnq = le_ln_decimal(digits);
    p->q = strtod(digits, NULL);
    p->pow2_gap = le_pow2_gap(digits, &p->ceil_log2q);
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
