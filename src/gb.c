/*
 * Degree of regularity for Arora-GB: estimator/gb.py, gb_cost().
 *
 * The reference expands the Hilbert series
 *     s(z) = (1 - z^d1)^m1 (1 - z^d2)^n / (1 - z)^n
 * as a power series over QQ up to z^(2n) and reports the first negative coefficient. The
 * coefficients are integers with thousands of bits, and their sign cannot be had from floating
 * point, so we compute them exactly too, but with a recurrence instead of series products:
 * with D(z) = (1 - z)(1 - z^d1)(1 - z^d2) the logarithmic derivative gives D z s' = N s for a
 * polynomial N with a handful of terms, i.e.
 *     k s[k] = sum_{e >= 1} (N_e - D_e (k - e)) s[k - e].
 */
#include "internal.h"

#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* ---- signed big integers, just enough for the recurrence ------------------------------- */

typedef struct {
    uint32_t *w;            /* magnitude, little endian */
    size_t n, cap;
    int neg;
} big;

static bool big_reserve(big *a, size_t n)
{
    if (n <= a->cap) return true;
    size_t cap = a->cap ? a->cap : 8;
    while (cap < n) cap *= 2;
    uint32_t *w = realloc(a->w, cap * sizeof *w);
    if (!w) return false;
    a->w = w;
    a->cap = cap;
    return true;
}

static void big_trim(big *a)
{
    while (a->n > 0 && a->w[a->n - 1] == 0) a->n--;
    if (a->n == 0) a->neg = 0;
}

static int mag_cmp(const uint32_t *a, size_t an, const uint32_t *b, size_t bn)
{
    if (an != bn) return an < bn ? -1 : 1;
    for (size_t i = an; i-- > 0;)
        if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    return 0;
}

/* acc += (neg ? -1 : 1) * |b|, with b given as a magnitude */
static bool big_add_mag(big *acc, const uint32_t *b, size_t bn, int neg)
{
    if (bn == 0) return true;
    if (acc->n == 0 || acc->neg == neg) {
        size_t n = (acc->n > bn ? acc->n : bn) + 1;
        if (!big_reserve(acc, n)) return false;
        for (size_t i = acc->n; i < n; i++) acc->w[i] = 0;
        uint64_t carry = 0;
        for (size_t i = 0; i < n; i++) {
            uint64_t v = (uint64_t)acc->w[i] + (i < bn ? b[i] : 0) + carry;
            acc->w[i] = (uint32_t)v;
            carry = v >> 32;
        }
        acc->n = n;
        acc->neg = neg;
    } else if (mag_cmp(acc->w, acc->n, b, bn) >= 0) {
        int64_t borrow = 0;
        for (size_t i = 0; i < acc->n; i++) {
            int64_t v = (int64_t)acc->w[i] - (i < bn ? b[i] : 0) - borrow;
            borrow = v < 0;
            acc->w[i] = (uint32_t)(v + (borrow << 32));
        }
    } else {
        if (!big_reserve(acc, bn)) return false;
        for (size_t i = acc->n; i < bn; i++) acc->w[i] = 0;
        int64_t borrow = 0;
        for (size_t i = 0; i < bn; i++) {
            int64_t v = (int64_t)b[i] - acc->w[i] - borrow;
            borrow = v < 0;
            acc->w[i] = (uint32_t)(v + (borrow << 32));
        }
        acc->n = bn;
        acc->neg = neg;
    }
    big_trim(acc);
    return true;
}

/* acc += sign * a * |c|, where c is a short magnitude; tmp is scratch space */
static bool big_addmul(big *acc, const big *a, const uint32_t *c, size_t cn, int cneg, big *tmp)
{
    while (cn > 0 && c[cn - 1] == 0) cn--;
    if (a->n == 0 || cn == 0) return true;
    size_t n = a->n + cn;
    if (!big_reserve(tmp, n)) return false;
    memset(tmp->w, 0, n * sizeof *tmp->w);
    for (size_t j = 0; j < cn; j++) {
        uint64_t carry = 0, cj = c[j];
        for (size_t i = 0; i < a->n; i++) {
            uint64_t v = (uint64_t)a->w[i] * cj + tmp->w[i + j] + carry;
            tmp->w[i + j] = (uint32_t)v;
            carry = v >> 32;
        }
        tmp->w[a->n + j] = (uint32_t)carry;
    }
    while (n > 0 && tmp->w[n - 1] == 0) n--;
    return big_add_mag(acc, tmp->w, n, a->neg ^ cneg);
}

/* a /= k, where the division is known to be exact */
static void big_divexact(big *a, uint32_t k)
{
    uint64_t rem = 0;
    for (size_t i = a->n; i-- > 0;) {
        uint64_t v = (rem << 32) | a->w[i];
        a->w[i] = (uint32_t)(v / k);
        rem = v % k;
    }
    big_trim(a);
}

/* ---- sparse polynomials with small integer coefficients -------------------------------- */

#define SP_MAX 24
typedef struct {
    int64_t e[SP_MAX];
    long long c[SP_MAX];
    int n;
} sp;

static void sp_add(sp *p, int64_t e, long long c)
{
    for (int i = 0; i < p->n; i++)
        if (p->e[i] == e) { p->c[i] += c; return; }
    p->e[p->n] = e;
    p->c[p->n] = c;
    p->n++;
}

/* p *= (1 - z^d) */
static void sp_mul_1mzd(sp *p, int64_t d)
{
    sp r = {{0}, {0}, 0};
    for (int i = 0; i < p->n; i++) {
        sp_add(&r, p->e[i], p->c[i]);
        sp_add(&r, p->e[i] + d, -p->c[i]);
    }
    *p = r;
}

static long long sp_coef(const sp *p, int64_t e)
{
    for (int i = 0; i < p->n; i++)
        if (p->e[i] == e) return p->c[i];
    return 0;
}

/* ---- the recurrence -------------------------------------------------------------------- */

int64_t le_gb_dreg(int64_t n, int64_t d1, double m1_value, int64_t d2, double *budget)
{
    int64_t prec = 2 * n;
    /* z^d = 0 in the truncated series: such a factor is 1 */
    if (d1 >= prec || m1_value == 0) d1 = 0;
    if (d2 >= prec) d2 = 0;
    /* without the first factor every coefficient is a count of monomials, hence >= 0 */
    if (d1 == 0) return -1;
    /* s[k] >= 0 for k < d1 and s[d1] = (coefficient of the rest) - m1, at most binomial(n+d1-1, d1) - m1 */
    double log2_bound = (lgamma((double)(n + d1)) - lgamma(d1 + 1.0) - lgamma((double)n)) / M_LN2;
    if (isinf(m1_value) || le_log2(m1_value) > log2_bound + 1) return d1;

    /* D = (1 - z)(1 - z^d1)(1 - z^d2);  N = Na + m1 Nb */
    sp D = {{0}, {1}, 1}, Na = {{1}, {n}, 1}, Nb = {{d1}, {-d1}, 1};
    sp_mul_1mzd(&D, 1);
    sp_mul_1mzd(&D, d1);
    sp_mul_1mzd(&Na, d1);           /* n z (1 - z^d1)(1 - z^d2) */
    sp_mul_1mzd(&Nb, 1);            /* -d1 z^d1 (1 - z)(1 - z^d2) */
    if (d2) {
        sp_mul_1mzd(&D, d2);
        sp_mul_1mzd(&Na, d2);
        sp_mul_1mzd(&Nb, d2);
        sp sec = {{d2}, {-(long long)n * d2}, 1};   /* -n d2 z^d2 (1 - z)(1 - z^d1) */
        sp_mul_1mzd(&sec, 1);
        sp_mul_1mzd(&sec, d1);
        for (int i = 0; i < sec.n; i++) sp_add(&Na, sec.e[i], sec.c[i]);
    }

    /* the exponents that occur, each with D_e, Na_e, Nb_e */
    int64_t ex[3 * SP_MAX];
    int nex = 0;
    const sp *polys[3] = {&D, &Na, &Nb};
    for (int q = 0; q < 3; q++)
        for (int i = 0; i < polys[q]->n; i++) {
            int64_t e = polys[q]->e[i];
            bool seen = e == 0;
            for (int j = 0; j < nex; j++) seen = seen || ex[j] == e;
            if (!seen) ex[nex++] = e;
        }
    int64_t deg = 0;
    for (int j = 0; j < nex; j++)
        if (ex[j] > deg) deg = ex[j];

    /* m1 as a magnitude (m1_value is an integer-valued double) */
    uint32_t m1[40] = {0};
    size_t m1n = 0;
    {
        int e2;
        double mant = frexp(m1_value, &e2);         /* m1 = mant * 2^e2, mant in [0.5, 1) */
        uint64_t mi = (uint64_t)ldexp(mant, 53);
        int shift = e2 - 53;
        if (shift < 0) { mi >>= -shift; shift = 0; }
        size_t limb = (size_t)shift / 32;
        int off = shift % 32;
        if (limb + 3 > sizeof m1 / sizeof *m1) return -2;
        m1[limb] = (uint32_t)(mi << off);
        m1[limb + 1] = (uint32_t)((mi << off) >> 32);
        m1[limb + 2] = off ? (uint32_t)(mi >> (64 - off)) : 0;
        m1n = limb + 3;
    }

    size_t W = (size_t)deg + 1;
    big *s = calloc(W, sizeof *s);
    big acc = {0}, tmp = {0}, bm = {0};
    int64_t result = -1;
    if (!s) return -2;
    if (!big_reserve(&s[0], 1)) { free(s); return -2; }
    s[0].w[0] = 1;
    s[0].n = 1;

    for (int64_t k = 1; k < prec; k++) {
        acc.n = 0;
        acc.neg = 0;
        bool ok = true;
        for (int j = 0; j < nex && ok; j++) {
            int64_t e = ex[j];
            if (e > k) continue;
            const big *prev = &s[(size_t)(k - e) % W];
            if (prev->n == 0) continue;
            long long small = sp_coef(&Na, e) - sp_coef(&D, e) * (long long)(k - e);
            long long beta = sp_coef(&Nb, e);
            if (small) {
                uint64_t mag = small < 0 ? (uint64_t)(-small) : (uint64_t)small;
                uint32_t c[2] = {(uint32_t)mag, (uint32_t)(mag >> 32)};
                ok = big_addmul(&acc, prev, c, 2, small < 0, &tmp);
            }
            if (beta && ok) {
                /* beta * m1 * prev, as (m1 * prev) * |beta| */
                uint64_t mag = beta < 0 ? (uint64_t)(-beta) : (uint64_t)beta;
                uint32_t c[2] = {(uint32_t)mag, (uint32_t)(mag >> 32)};
                bm.n = 0;
                bm.neg = 0;
                ok = big_addmul(&bm, prev, m1, m1n, 0, &tmp) && big_addmul(&acc, &bm, c, 2, beta < 0, &tmp);
            }
            if (budget) *budget -= (double)prev->n * (double)(2 + m1n);
        }
        if (!ok || (budget && *budget < 0)) { result = -2; break; }
        big_divexact(&acc, (uint32_t)k);
        if (acc.neg) { result = k; break; }
        /* store s[k] */
        big *slot = &s[(size_t)k % W];
        big t = *slot;
        *slot = acc;
        acc = t;
    }

    for (size_t i = 0; i < W; i++) free(s[i].w);
    free(s);
    free(acc.w);
    free(tmp.w);
    free(bm.w);
    return result;
}
