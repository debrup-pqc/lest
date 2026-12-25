/*
 * local_minimum: a line-by-line port of estimator/util.py (local_minimum_base / local_minimum).
 * The visiting order decides which point is reported, so it must not be "improved".
 */
#include "internal.h"

#include <stdlib.h>

static int64_t floor_div(int64_t a, int64_t b) { int64_t q = a / b; return (a % b != 0 && (a < 0) != (b < 0)) ? q - 1 : q; }
static int64_t ceil_div(int64_t a, int64_t b) { return -floor_div(-a, b); }

bool le_lm_init(le_lm *it, int64_t start, int64_t stop, int64_t precision)
{
    it->precision = precision;
    it->orig_start = start;
    it->orig_stop = stop;
    start = ceil_div(start, precision);
    stop = floor_div(stop, precision);
    it->nseen = 0;
    it->overflow = false;
    it->smaller = NULL;
    it->smaller_ctx = NULL;
    if (stop < start) return false;
    it->start = start;
    it->stop = stop - 1;
    it->init_lo = start;
    it->init_hi = stop - 1;
    it->direction = -1;
    it->last_x = 0;
    it->next_x = it->stop;
    it->has_next = true;
    it->has_best = false;
    it->best = le_cost_inf();
    it->best_x = 0;
    return true;
}

static bool seen(const le_lm *it, int64_t x)
{
    for (int i = 0; i < it->nseen; i++)
        if (it->seen[i] == x) return true;
    return false;
}

bool le_lm_overflow(const le_lm *it) { return it->overflow; }

bool le_lm_next(le_lm *it, int64_t *x)
{
    if (it->overflow) return false;
    if (it->has_next && !seen(it, it->next_x) && it->init_lo <= it->next_x && it->next_x <= it->init_hi) {
        it->last_x = it->next_x;
        it->has_next = false;
        *x = it->last_x * it->precision;
        return true;
    }
    return false;
}

void le_lm_update(le_lm *it, le_cost res)
{
    if (!seen(it, it->last_x)) {
        if (it->nseen == LE_LM_SEEN) {  /* cannot happen; stop rather than overrun the array */
            it->overflow = true;
            return;
        }
        it->seen[it->nseen++] = it->last_x;
    }

    if (!it->has_best) {
        it->has_best = true;
        it->best = res;
        it->best_x = it->last_x;
    }

    if (it->smaller ? it->smaller(&res, &it->best, it->smaller_ctx) : le_cost_le(&res, &it->best)) {
        it->best = res;
        it->best_x = it->last_x;
        if (it->direction != 1 && it->direction != -1) {
            /* result of a long jump: figure out the next direction */
            it->direction = -1;
            it->next_x = it->last_x - 1;
        } else if (it->direction == -1) {
            /* going down worked, keep doing that */
            it->direction = -2;
            it->stop = it->last_x;
            it->next_x = ceil_div(it->start + it->stop, 2);
        } else {
            /* going up worked, keep doing that */
            it->direction = 2;
            it->start = it->last_x;
            it->next_x = floor_div(it->start + it->stop, 2);
        }
        it->has_next = true;
    } else {
        it->has_next = true;
        if (it->direction == -1) {
            it->direction = 1;
            it->next_x = it->last_x + 2;
        } else if (it->direction == 1) {
            it->has_next = false;
        } else if (it->direction == -2) {
            it->start = it->last_x;
            it->next_x = ceil_div(it->start + it->stop, 2);
        } else {
            it->stop = it->last_x;
            it->next_x = floor_div(it->start + it->stop, 2);
        }
    }

    if (it->has_next && it->next_x == it->last_x) it->has_next = false;
}

void le_lm_neighborhood(const le_lm *it, int64_t *lo, int64_t *hi)
{
    int64_t x = it->best_x * it->precision;
    *lo = x - it->precision > it->orig_start ? x - it->precision : it->orig_start;
    *hi = x + it->precision < it->orig_stop ? x + it->precision : it->orig_stop;
}

/* kept so that callers need not change; le_lm owns no memory */
void le_lm_free(le_lm *it) { (void)it; }

double le_fminbound(double (*f)(double, void *), void *ctx, double x1, double x2,
                    double xatol, int maxfun, double *fval)
{
    const double sqrt_eps = sqrt(2.2e-16);
    const double golden_mean = 0.5 * (3.0 - sqrt(5.0));
    double a = x1, b = x2;
    double fulc = a + golden_mean * (b - a);
    double nfc = fulc, xf = fulc;
    double rat = 0.0, e = 0.0;
    double x = xf;
    double fx = f(x, ctx);
    int num = 1;
    double ffulc = fx, fnfc = fx;
    double xm = 0.5 * (a + b);
    double tol1 = sqrt_eps * fabs(xf) + xatol / 3.0;
    double tol2 = 2.0 * tol1;

    while (fabs(xf - xm) > (tol2 - 0.5 * (b - a))) {
        bool golden = true;
        if (fabs(e) > tol1) {
            golden = false;
            double r = (xf - nfc) * (fx - ffulc);
            double q = (xf - fulc) * (fx - fnfc);
            double p = (xf - fulc) * q - (xf - nfc) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) p = -p;
            q = fabs(q);
            r = e;
            e = rat;
            if (fabs(p) < fabs(0.5 * q * r) && p > q * (a - xf) && p < q * (b - xf)) {
                /* parabolic step */
                rat = (p + 0.0) / q;
                x = xf + rat;
                if ((x - a) < tol2 || (b - x) < tol2) {
                    double si = (xm - xf > 0) - (xm - xf < 0) + ((xm - xf) == 0);
                    rat = tol1 * si;
                }
            } else {
                golden = true;
            }
        }
        if (golden) {
            e = xf >= xm ? a - xf : b - xf;
            rat = golden_mean * e;
        }

        double si = (rat > 0) - (rat < 0) + (rat == 0);
        x = xf + si * fmax(fabs(rat), tol1);
        double fu = f(x, ctx);
        num += 1;

        if (fu <= fx) {
            if (x >= xf) a = xf; else b = xf;
            fulc = nfc; ffulc = fnfc;
            nfc = xf; fnfc = fx;
            xf = x; fx = fu;
        } else {
            if (x < xf) a = x; else b = x;
            if (fu <= fnfc || nfc == xf) {
                fulc = nfc; ffulc = fnfc;
                nfc = x; fnfc = fu;
            } else if (fu <= ffulc || fulc == xf || fulc == nfc) {
                fulc = x; ffulc = fu;
            }
        }

        xm = 0.5 * (a + b);
        tol1 = sqrt_eps * fabs(xf) + xatol / 3.0;
        tol2 = 2.0 * tol1;
        if (num >= maxfun) break;
    }
    if (fval) *fval = fx;
    return xf;
}

double le_brentq(double (*f)(double, void *), void *ctx, double xa, double xb,
                 double xtol, double rtol, int iter, int *status)
{
    double xpre = xa, xcur = xb;
    double xblk = 0., fpre, fcur, fblk = 0., spre = 0., scur = 0., sbis;
    double delta, stry, dpre, dblk;

    *status = 0;
    fpre = f(xpre, ctx);
    fcur = f(xcur, ctx);
    if (fpre == 0) return xpre;
    if (fcur == 0) return xcur;
    if (signbit(fpre) == signbit(fcur)) { *status = 1; return 0.; }
    for (int i = 0; i < iter; i++) {
        if (fpre != 0 && fcur != 0 && (signbit(fpre) != signbit(fcur))) {
            xblk = xpre;
            fblk = fpre;
            spre = scur = xcur - xpre;
        }
        if (fabs(fblk) < fabs(fcur)) {
            xpre = xcur; xcur = xblk; xblk = xpre;
            fpre = fcur; fcur = fblk; fblk = fpre;
        }
        delta = (xtol + rtol * fabs(xcur)) / 2;
        sbis = (xblk - xcur) / 2;
        if (fcur == 0 || fabs(sbis) < delta) return xcur;
        if (fabs(spre) > delta && fabs(fcur) < fabs(fpre)) {
            if (xpre == xblk) {
                /* interpolate */
                stry = -fcur * (xcur - xpre) / (fcur - fpre);
            } else {
                /* extrapolate */
                dpre = (fpre - fcur) / (xpre - xcur);
                dblk = (fblk - fcur) / (xblk - xcur);
                stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre));
            }
            if (2 * fabs(stry) < fmin(fabs(spre), 3 * fabs(sbis) - delta)) {
                spre = scur;        /* good short step */
                scur = stry;
            } else {
                spre = sbis;        /* bisect */
                scur = sbis;
            }
        } else {
            spre = sbis;            /* bisect */
            scur = sbis;
        }
        xpre = xcur;
        fpre = fcur;
        if (fabs(scur) > delta) xcur += scur;
        else xcur += (sbis > 0 ? delta : -delta);
        fcur = f(xcur, ctx);
    }
    *status = 2;
    return xcur;
}
