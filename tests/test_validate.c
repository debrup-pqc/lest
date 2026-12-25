/*
 * Input validation at the library boundary: every case here used to be accepted and answered
 * with a confident cost, an undefined float-to-integer conversion, or a heap overflow.
 * No reference data: these are invariants of lest's own API, not of the estimator.
 */
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "lest.h"

static int fails = 0;

static void check(bool ok, const char *what)
{
    if (!ok) {
        printf("FAIL: %s\n", what);
        fails++;
    }
}

/* le_cost_inf() is internal; an absent field is NAN for a double and -1 for an integer */
static le_cost empty_cost(void)
{
    le_cost c;
    c.rop = INFINITY;
    c.red = c.svp = c.mem = c.m = c.repetitions = c.guess = c.N = c.S = c.prob = c.sieve
          = c.delta = NAN;
    c.beta = c.d = c.eta = c.p = c.zeta = c.t = c.beta_ = -1;
    c.dreg = -1;
    c.b = c.t1 = c.t2 = c.ell = c.n_cod = c.n_top = c.n_test = -1;
    c.rop_low = -INFINITY;
    c.beta_real = NAN;
    c.ell_q = -1;
    c.dsd_remaining = NAN;
    return c;
}

/* a parameter set that is fine, as a starting point to break in one place at a time */
static le_params good(void)
{
    le_params p = le_params_make(512, log(3329.0), le_nd_centered_binomial(3),
                                 le_nd_centered_binomial(3), INFINITY);
    le_params_set_modulus(&p, "3329");
    return p;
}

static void expect_rejected(le_params p, const char *what)
{
    const char *msg = le_params_validate(&p);
    check(msg != NULL, what);
    /* and every attack must refuse it rather than report a cost */
    le_result r = le_primal_usvp(&p, LE_RC_MATZOV);
    check(r.status == LE_ERROR, what);
    le_estimate_result e;
    check(le_estimate(&p, NULL, &e) != 0 && e.error[0] != 0, what);
}

int main(void)
{
    /* ---- the modulus is read digit by digit, so it must be digits ---- */
    check(le_modulus_digits_valid("3329"), "digits: plain");
    check(le_modulus_digits_valid("1"), "digits: one digit");
    check(!le_modulus_digits_valid(""), "digits: empty");
    check(!le_modulus_digits_valid("-3329"), "digits: sign");          /* heap overflow before */
    check(!le_modulus_digits_valid("33.29"), "digits: point");
    check(!le_modulus_digits_valid("3e9"), "digits: exponent");
    check(!le_modulus_digits_valid(" 3329"), "digits: space");
    check(!le_modulus_digits_valid("3329 "), "digits: trailing space");
    check(!le_modulus_digits_valid(NULL), "digits: null");
    {
        char many[LE_MAX_Q_DIGITS + 2];
        memset(many, '7', sizeof many - 1);
        many[sizeof many - 1] = 0;
        check(!le_modulus_digits_valid(many), "digits: too many");
        many[LE_MAX_Q_DIGITS] = 0;
        check(le_modulus_digits_valid(many), "digits: at the limit");
    }

    /* a rejected modulus leaves the fields alone instead of reading past the digits */
    {
        le_params p = good();
        double lnq = p.lnq;
        le_params_set_modulus(&p, "-33291234567890123456789012345678901234567890");
        check(p.lnq == lnq, "set_modulus: keeps the old modulus");
    }

    /* ---- float to integer, which is undefined outside the integer's range ---- */
    {
        int64_t v = -1;
        check(le_to_index(512, &v) && v == 512, "to_index: plain");
        check(le_to_index(0, &v) && v == 0, "to_index: zero");
        check(!le_to_index(NAN, &v), "to_index: NaN");
        check(!le_to_index(INFINITY, &v), "to_index: infinity");
        check(!le_to_index(-INFINITY, &v), "to_index: -infinity");
        check(!le_to_index(1e30, &v), "to_index: too large");
        check(!le_to_index(512.7, &v), "to_index: fractional");
        check(!le_to_index((double)LE_MAX_N + 1, &v), "to_index: above the cap");
        check(le_to_index(-5, &v) && v == -5, "to_index: negative passes to the validator");
    }

    /* ---- degenerate instances ---- */
    check(le_params_validate(&(le_params){.n = 0}) != NULL, "validate: zeroed struct");
    {
        le_params p = good();
        check(le_params_validate(&p) == NULL, "validate: a good set is accepted");
    }
    { le_params p = good(); p.n = 0;   expect_rejected(p, "n = 0"); }
    { le_params p = good(); p.n = -5;  expect_rejected(p, "n < 0"); }
    { le_params p = good(); p.n = LE_MAX_N + 1; expect_rejected(p, "n above the cap"); }
    { le_params p = good(); p.lnq = NAN;  expect_rejected(p, "q is NaN"); }
    { le_params p = good(); p.lnq = -INFINITY; expect_rejected(p, "q = 0"); }
    { le_params p = good(); p.lnq = log(1.0);  expect_rejected(p, "q = 1"); }
    { le_params p = good(); p.m = 0;      expect_rejected(p, "m = 0"); }
    { le_params p = good(); p.m = -1;     expect_rejected(p, "m < 0"); }
    { le_params p = good(); p.m = NAN;    expect_rejected(p, "m is NaN"); }
    { le_params p = good(); p.m = 512.5;  expect_rejected(p, "m is fractional"); }
    { le_params p = good(); p.m = 1e30;   expect_rejected(p, "m above the cap"); }
    { le_params p = good(); p.Xs.stddev = NAN;       expect_rejected(p, "Xs stddev is NaN"); }
    { le_params p = good(); p.Xs.stddev = -1;        expect_rejected(p, "Xs stddev < 0"); }
    { le_params p = good(); p.Xe.stddev = INFINITY;  expect_rejected(p, "Xe stddev is infinite"); }
    { le_params p = good(); p.Xs.lo = 1; p.Xs.hi = -1; expect_rejected(p, "Xs support is empty"); }
    { le_params p = good(); p.Xs.mean = NAN;    expect_rejected(p, "Xs mean is NaN"); }
    { le_params p = good(); p.Xe.density = 1.5; expect_rejected(p, "Xe density above 1"); }
    { le_params p = good(); p.Xe.density = -1;  expect_rejected(p, "Xe density below 0"); }
    { le_params p = good(); p.Xe.density = NAN; expect_rejected(p, "Xe density is NaN"); }
    {   /* more non-zero coordinates than there are coordinates */
        le_params p = le_params_make(64, log(3329.0), le_nd_sparse_ternary(40, 40, 64),
                                     le_nd_centered_binomial(3), INFINITY);
        le_params_set_modulus(&p, "3329");
        expect_rejected(p, "sparse ternary with p + m > n");
    }
    {   /* m = +oo is the default and must stay valid */
        le_params p = good();
        p.m = INFINITY;
        check(le_params_validate(&p) == NULL, "validate: m = oo is accepted");
    }

    /* ---- NTRU ---- */
    {
        le_ntru_params t = le_ntru_make(509, log(2048.0), le_nd_centered_binomial(2),
                                        le_nd_centered_binomial(2), 509, LE_NTRU_MATRIX);
        le_params_set_modulus(&t.p, "2048");
        check(le_ntru_params_validate(&t) == NULL, "ntru: a good set is accepted");
        le_ntru_params b = t;
        b.p.n = 0;
        check(le_ntru_params_validate(&b) != NULL, "ntru: n = 0");
        check(le_ntru_dsd(&b, LE_RC_MATZOV).status == LE_ERROR, "ntru: dsd refuses n = 0");
        check(le_ntru_attack(&b, "usvp", LE_RC_MATZOV).status == LE_ERROR, "ntru: usvp refuses n = 0");
        le_estimate_result e;
        check(le_ntru_estimate(&b, NULL, &e) != 0 && e.error[0] != 0, "ntru: estimate refuses n = 0");
        le_ntru_params ty = t;
        ty.type = (le_ntru_type)42;
        check(le_ntru_params_validate(&ty) != NULL, "ntru: unknown type");
    }

    /* ---- SIS ---- */
    {
        le_sis_params s = {.n = 512, .lnq = log(3329.0), .q = 3329, .length_bound = 100,
                           .m = 1024, .infinity_norm = false};
        check(le_sis_params_validate(&s) == NULL, "sis: a good set is accepted");
        le_sis_params b;
        b = s; b.n = 0;              check(le_sis_params_validate(&b) != NULL, "sis: n = 0");
        b = s; b.m = 0;              check(le_sis_params_validate(&b) != NULL, "sis: m = 0");
        b = s; b.m = INFINITY;       check(le_sis_params_validate(&b) != NULL, "sis: m = oo");
        b = s; b.m = 1024.5;         check(le_sis_params_validate(&b) != NULL, "sis: m fractional");
        b = s; b.m = 256;            check(le_sis_params_validate(&b) != NULL, "sis: m < n");
        b = s; b.length_bound = 0;   check(le_sis_params_validate(&b) != NULL, "sis: bound = 0");
        b = s; b.length_bound = -1;  check(le_sis_params_validate(&b) != NULL, "sis: bound < 0");
        b = s; b.length_bound = NAN; check(le_sis_params_validate(&b) != NULL, "sis: bound is NaN");
        b = s; b.lnq = -INFINITY;    check(le_sis_params_validate(&b) != NULL, "sis: q = 0");
        b = s; b.n = 0;
        check(le_sis_lattice(&b, LE_RC_MATZOV).status == LE_ERROR, "sis: lattice refuses n = 0");
        check(le_sis_large_norm(&b, LE_RC_MATZOV).status == LE_ERROR, "sis: large_norm refuses n = 0");
    }

    /*
     * ---- the distributions stay usable over the whole range the API accepts ----
     * Their constants passed through a double where the reference has exact integers, so the
     * central binomial coefficient overflowed at eta ~ 512 (leaving a "density" of -inf, then
     * NaN) and TUniform's variance at b = 512 (leaving an infinite standard deviation), both
     * for parameters whose true values are perfectly ordinary. Checked as a property rather
     * than at the two boundaries, so the next such cliff is caught wherever it is.
     */
    for (int64_t eta = 1; eta <= 1000; eta++) {
        le_nd D = le_nd_centered_binomial(eta);
        if (!(isfinite(D.stddev) && D.stddev > 0 && D.density > 0 && D.density < 1)) {
            printf("FAIL: CenteredBinomial(%" PRId64 "): stddev %g, density %g\n",
                   eta, D.stddev, D.density);
            fails++;
            break;
        }
    }
    /* the density is 1 to the last bit well before b = 1000, so it is only bounded above */
    for (int64_t b = 0; b <= 1000; b++) {
        le_nd D = le_nd_tuniform(b);
        if (!(isfinite(D.stddev) && D.stddev > 0 && D.density > 0 && D.density <= 1)) {
            printf("FAIL: TUniform(%" PRId64 "): stddev %g, density %g\n", b, D.stddev, D.density);
            fails++;
            break;
        }
    }
    /* the value below each cliff must not have moved: these come from the unchanged branch */
    check(le_nd_centered_binomial(500).density == 0.97477498182164413, "CenteredBinomial(500) unchanged");
    check(le_nd_tuniform(511).stddev == 3.8705007587975785e+153, "TUniform(511) unchanged");
    /* and the values above it are the true ones, to the accuracy of the path below it */
    check(fabs(le_nd_centered_binomial(515).density - 0.97514487006342554) < 1e-13,
          "CenteredBinomial(515) is the true density");
    check(fabs(le_nd_tuniform(512).stddev / 7.741001517595157e+153 - 1) < 1e-13,
          "TUniform(512) is the true standard deviation");

    /*
     * ---- the invariants --check-invariants reports (src/invariants.c) ----
     * A cost built by hand for each condition, so the logic is pinned here rather than by
     * whichever parameter sets happen to trip it. These never change an estimate.
     */
    {
        le_params p = good();
        p.n = 512;
        p.m = 4096;
        le_cost c = empty_cost();

        /* an attack that does not apply has no configuration to be wrong */
        check(le_invariants(&p, &c) == 0, "an infinite cost reports nothing");

        c.rop = 128;
        check(le_invariants(&p, &c) == 0, "a plain cost reports nothing");

        c.beta = 400; c.d = 300;
        check(le_invariants(&p, &c) == LE_INV_BETA_GT_D, "beta > d");
        c.beta = 300;
        check(le_invariants(&p, &c) == 0, "beta == d is not a violation");

        c.eta = 301;
        check(le_invariants(&p, &c) == LE_INV_ETA_GT_D, "eta > d");
        c.eta = -1;

        /* the dense sublattice attack's average block size is a double and leaves beta unset */
        c.beta = -1; c.beta_real = 400.5;
        check(le_invariants(&p, &c) == LE_INV_BETA_GT_D, "an average block size over d");
        c.beta_real = NAN; c.beta = 100;

        /* coded-BKW: 4 steps of 8 coordinates, 200 coded, 300 tested = 532 > 512 */
        c.b = 8; c.t1 = 4; c.n_cod = 200; c.n_test = 300;
        check(le_invariants(&p, &c) == LE_INV_BKW_COORDS, "coded-BKW splits past n");
        /* the amount is reported too: a coordinate or two is the ntest search, 20 is not */
        check(le_bkw_coords_over_n(&p, &c) == 20, "the size of the overshoot");
        c.n_test = 280;                               /* exactly 512 */
        check(le_invariants(&p, &c) == 0, "a split that exactly covers n is not a violation");
        check(le_bkw_coords_over_n(&p, &c) == 0, "and overshoots by nothing");
        c.b = c.t1 = c.n_cod = c.n_test = -1;

        /*
         * A cost's m is the oracle calls the attack makes in total, not a simultaneous demand:
         * coded-BKW amplifies the instance until its requirement fits and Arora-GB multiplies
         * by its repetitions, so both pass params.m legitimately. There is deliberately no
         * check for it; an earlier one reported hundreds of rows that were not wrong.
         */
        c.m = 13;                                     /* 2^13 = 8192, against params.m = 4096 */
        check(le_invariants(&p, &c) == 0, "samples past params.m are not a violation");
        c.m = NAN;

        /* the dense sublattice walk's unaccounted probability */
        c.dsd_remaining = 0.0005;
        check(le_invariants(&p, &c) == 0, "a walk that ran to the 0.001 cut-off");
        c.dsd_remaining = 0.9998;
        check(le_invariants(&p, &c) == LE_INV_DSD_RESIDUAL, "a walk that left the attack unaccounted");

        /* several at once, and every bit has a description */
        c.beta = 400;
        check(le_invariants(&p, &c) == (LE_INV_BETA_GT_D | LE_INV_DSD_RESIDUAL), "two at once");
        for (int i = 0; i < LE_INV_COUNT; i++)
            check(le_invariant_text(1u << i) != NULL, "every flag has a description");
        check(le_invariant_text(1u << LE_INV_COUNT) == NULL, "an unknown flag has none");

        /* SIS has no LWE instance: the checks that need one are skipped, the rest still apply */
        le_cost sc = empty_cost();
        sc.rop = 64; sc.beta = 400; sc.d = 300;
        check(le_invariants(NULL, &sc) == LE_INV_BETA_GT_D, "beta > d without an instance");
        sc.m = 13;
        check(le_invariants(NULL, &sc) == LE_INV_BETA_GT_D, "the sample check needs an instance");
        check(le_invariants(&p, NULL) == 0, "no cost, nothing to report");
    }

    printf("validate: %s\n", fails ? "FAILED" : "all input checks pass");
    return fails != 0;
}
