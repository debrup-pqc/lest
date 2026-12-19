/* Lattice reduction cost models: estimator/reduction.py */
#include "internal.h"

/* nearest-neighbour constants "list_decoding-classical" of the MATZOV model */
static const double NN_A = 0.29613500308205365;
static const double NN_B = 20.387885985467914;

double le_delta_raw(double beta)
{
    static const struct { double beta, delta; } small[] = {
        {2, 1.02190}, {5, 1.01862}, {10, 1.01616}, {15, 1.01485},
        {20, 1.01420}, {25, 1.01342}, {28, 1.01331}, {40, 1.01295},
    };
    if (beta <= 2) return 1.0219;
    if (beta < 40) {
        for (int i = 1; i < 8; i++)
            if (small[i].beta > beta) return small[i - 1].delta;
    }
    if (beta == 40) return 1.01295;
    return pow(beta / (2 * M_PI * M_E) * pow(M_PI * beta, 1 / beta), 1 / (2 * (beta - 1)));
}

double le_delta(double beta)
{
    return le_delta_raw(round(beta));
}

static double lll_log2(double d) { return 3 * le_log2(d); }

static double svp_repeat(double beta, double d) { return beta < d ? 8 * d : 1; }

static double chengu12_log2(double beta, double d)
{
    double cost = 0.270188776350190 * beta * log(beta) - 1.0192050451318417 * beta
                + 16.10253135200765 + le_log2(100);
    return le_log2add(lll_log2(d), le_log2(svp_repeat(beta, d)) + cost);
}

/* dimensions for free */
static double d4f(double beta)
{
    return fmax(beta * log(4 / 3.0) / log(beta / (2 * M_PI * M_E)), 0.0);
}

static double kyber_log2(double beta, double d)
{
    if (beta < 20) return chengu12_log2(beta, d);
    double C = 1.0 / (1.0 - exp2(-NN_A));
    double svp_calls = C * fmax(d - beta, 1);
    double beta_ = beta - d4f(beta);
    double gate_count = le_log2(C) + NN_A * beta_ + NN_B;
    return le_log2add(lll_log2(d), le_log2(svp_calls) + gate_count);
}

double le_rc_log2(le_rc model, double beta, double d)
{
    if (model == LE_RC_ADPS16) return 0.2920 * beta;
    return kyber_log2(beta, d);
}

/* log2(ceil(c)) for c = N / denom, exact where the reference's ceil() can matter */
static double log2_ceil_ratio(double log2N, double N_linear, double denom)
{
    if (!isnan(N_linear) && isfinite(denom)) return le_log2(ceil(N_linear / denom));
    double lc = log2N - le_log2(denom);
    if (lc <= 0) return 0;
    if (lc < 52) return le_log2(ceil(exp2(lc)));
    return lc;
}

le_short_vectors le_rc_short_vectors(le_rc model, int64_t beta, int64_t d, double log2N, double N_linear)
{
    le_short_vectors r;
    r.overflow = false;
    bool one = !isnan(log2N) && log2N == 0;

    if (model == LE_RC_ADPS16) {
        /* ReductionCost._short_vectors_sieve with sieve_dim = beta */
        r.sieve_dim = beta;
        if (one) {
            r.rho = 1.0; r.cost = le_rc_log2(model, beta, d); r.N = 0;
            return r;
        }
        double c1 = exp2(0.2075 * beta);
        if (isnan(log2N) && 0.2075 * beta >= 1024) r.overflow = true;
        if (isnan(log2N)) { N_linear = floor(c1); log2N = le_log2(N_linear); }
        r.rho = sqrt(4 / 3.0);
        if (log2N - le_log2(c1) > 1000) { r.cost = r.N = INFINITY; return r; }
        double lc = log2_ceil_ratio(log2N, N_linear, c1);
        r.cost = lc + le_rc_log2(model, beta, d);
        r.N = lc + le_log2(floor(c1));
        return r;
    }

    /* GJ21.short_vectors (MATZOV inherits it) */
    double C = 1.0 / (1.0 - exp2(-NN_A));
    int64_t beta_ = beta - (int64_t)floor(d4f(beta));
    int64_t sieve_dim = beta_;
    if (beta < d) {
        int64_t s = (int64_t)floor(beta_ + le_log2((d - beta) * C) / NN_A);
        sieve_dim = s < d ? s : d;
    }
    r.sieve_dim = sieve_dim;
    r.rho = sqrt(4 / 3.0) * (pow(le_delta(sieve_dim), sieve_dim - 1) * pow(le_delta(beta), 1 - sieve_dim));
    if (one) {
        r.rho = 1.0; r.cost = le_rc_log2(model, beta, d); r.N = 0; r.sieve_dim = beta;
        return r;
    }
    double c1 = floor(exp2(0.2075 * sieve_dim));
    if (isnan(log2N) && 0.2075 * sieve_dim >= 1024) r.overflow = true;
    if (isnan(log2N)) { N_linear = c1; log2N = le_log2(c1); }
    if (log2N - le_log2(c1) > 1000) { r.cost = r.N = INFINITY; return r; }
    double sieve_cost = le_log2(C) + NN_A * sieve_dim + NN_B;
    double lc = log2_ceil_ratio(log2N, N_linear, c1);
    r.cost = lc + le_log2add(le_rc_log2(model, beta, d), sieve_cost);
    r.N = lc + le_log2(c1);
    return r;
}

/*
 * short_vectors(beta, d, sieve_dim=k) with N = None: the cost of one sieve in dimension k after
 * BKZ-beta. ADPS16 (ReductionCost._short_vectors_sieve) derives N and its ratio from beta, so the
 * sieve costs nothing beyond BKZ-beta; GJ21/MATZOV adds C 2^(a k + b). (ceil(c) = 1 in both.)
 */
double le_rc_sieve_cost(le_rc model, int64_t beta, int64_t d, int64_t sieve_dim)
{
    if (model == LE_RC_ADPS16) return le_rc_log2(model, beta, d);
    double C = 1.0 / (1.0 - exp2(-NN_A));
    return le_log2add(le_rc_log2(model, beta, d), le_log2(C) + NN_A * sieve_dim + NN_B);
}
