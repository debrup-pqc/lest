/* Cost records: estimator/cost.py and reduction.cost() */
#include "internal.h"

#include <stdio.h>
#include <string.h>

bool le_corrected = false;

void le_set_corrected(bool on) { le_corrected = on; }
bool le_get_corrected(void) { return le_corrected; }

le_cost le_cost_inf(void)
{
    le_cost c;
    c.rop = INFINITY;
    c.red = c.svp = c.mem = c.m = c.repetitions = c.guess = c.N = c.S = c.prob = c.sieve = c.delta = NAN;
    c.beta = c.d = c.eta = c.p = c.zeta = c.t = c.beta_ = -1;
    c.dreg = -1;
    c.b = c.t1 = c.t2 = c.ell = c.n_cod = c.n_top = c.n_test = -1;
    c.rop_low = -INFINITY;
    c.beta_real = NAN;
    c.ell_q = -1;
    c.dsd_remaining = NAN;
    return c;
}

/*
 * rop = 2^a + 2^b as the reference's 53-bit addition sees it. Next to a much larger term the
 * smaller one moves the sum by a whole number of units in its last place, or not at all.
 * Costs kept as log2 values cannot resolve that (near 2^500 a double log2 resolves about
 * 2^-44), so the smaller term is kept in rop_low, quantised to those units, to break ties.
 */
void le_cost_set_sum(le_cost *c, double a, double b)
{
    double big = fmax(a, b), small = fmin(a, b);
    c->rop = le_log2add(a, b);
    c->rop_low = -INFINITY;
    if (!isfinite(big) || small == -INFINITY || isnan(small)) return;
    double ulp = floor(big) - 52;
    if (small - ulp >= 60) {
        c->rop_low = small;
    } else {
        double k = rint(exp2(small - ulp));
        if (k > 0) c->rop_low = ulp + le_log2(k);
    }
}

/* a <= b as the reference's searches see it (Cost.__le__ compares rop) */
bool le_cost_le(const le_cost *a, const le_cost *b)
{
    if (a->rop != b->rop) return a->rop < b->rop;
    return a->rop_low <= b->rop_low;
}

le_cost le_cost_reduction(le_rc model, int64_t beta, int64_t d, bool predicate)
{
    le_cost c = le_cost_inf();
    c.rop = c.red = predicate ? le_rc_log2(model, beta, d) : INFINITY;
    c.delta = le_delta(beta);
    c.beta = beta;
    c.d = d;
    return c;
}

bool le_cost_sanity_check(le_cost *c, char *err, size_t errlen)
{
    if (c->rop > 10000) c->rop = INFINITY;
    int64_t beta = c->beta < 0 ? 0 : c->beta, d = c->d < 0 ? 0 : c->d, eta = c->eta < 0 ? 0 : c->eta;
    if (beta > d) {
        snprintf(err, errlen, "RuntimeError: beta = %" PRId64 " > d = %" PRId64, beta, d);
        return false;
    }
    if (eta > d) {
        snprintf(err, errlen, "RuntimeError: eta = %" PRId64 " > d = %" PRId64, eta, d);
        return false;
    }
    return true;
}

le_result le_result_from_cost(le_cost c)
{
    le_result r;
    r.cost = c;
    r.error[0] = 0;
    r.status = LE_OK;
    if (!le_cost_sanity_check(&r.cost, r.error, sizeof r.error))
        r.status = LE_ERROR;
    else if (!(r.cost.rop < INFINITY))
        r.status = LE_INF;
    return r;
}

le_result le_result_error(const char *msg)
{
    le_result r;
    r.cost = le_cost_inf();
    r.status = LE_ERROR;
    snprintf(r.error, sizeof r.error, "%s", msg);
    return r;
}
