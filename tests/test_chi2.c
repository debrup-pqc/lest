/* le_chi2_cdf against Sage/GSL (tests/data/chi2_cdf.tsv; the two differ by up to ~1e-11 relative near the
 * mean for large k, where GSL's prefactor and ours are computed differently) and le_digamma against scipy (tests/data/digamma.tsv) */
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

double le_chi2_cdf(double x, double k);
double le_digamma(double x);

int main(void)
{
    FILE *f = fopen("tests/data/chi2_cdf.tsv", "r");
    if (!f) { perror("chi2_cdf.tsv"); return 2; }
    char sk[64], sx[64], sv[64];
    int64_t rows = 0, bad = 0;
    double worst = 0;
    while (fscanf(f, "%63s %63s %63s", sk, sx, sv) == 3) {
        double k = strtod(sk, NULL), x = strtod(sx, NULL), want = strtod(sv, NULL);
        double got = le_chi2_cdf(x, k);
        /* relative error, or absolute where the value is below 1e-300 */
        double err = fabs(got - want) / fmax(1e-300, fabs(want));
        rows++;
        if (!(err <= worst)) worst = err;
        if (!(err < 1e-10)) { bad++; if (bad <= 5) printf("k=%g x=%.17g want %.17g got %.17g\n", k, x, want, got); }
    }
    fclose(f);
    printf("chi2: %" PRId64 " rows, %" PRId64 " mismatches, worst relative error %.2e\n", rows, bad, worst);

    f = fopen("tests/data/digamma.tsv", "r");
    if (!f) { perror("digamma.tsv"); return 2; }
    int64_t drows = 0, dbad = 0;
    double dworst = 0;
    while (fscanf(f, "%63s %63s", sx, sv) == 2) {
        double x = strtod(sx, NULL), want = strtod(sv, NULL);
        double err = fabs(le_digamma(x) - want) / fmax(1, fabs(want));
        drows++;
        if (!(err <= dworst)) dworst = err;
        if (!(err < 1e-14)) { dbad++; if (dbad <= 5) printf("x=%.17g want %.17g got %.17g\n", x, want, le_digamma(x)); }
    }
    fclose(f);
    printf("digamma: %" PRId64 " rows, %" PRId64 " mismatches, worst error %.2e (relative, or absolute below 1)\n", drows, dbad, dworst);
    return rows == 0 || drows == 0 || bad || dbad;
}
