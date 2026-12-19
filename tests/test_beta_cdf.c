/*
 * le_beta_cdf against GSL (via Sage) on tests/data/beta_cdf.tsv: NaN must agree exactly,
 * finite values to a small tolerance in the quantity the estimator uses, 1 - cdf.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "lest.h"

int main(int argc, char **argv)
{
    const char *path = argc > 1 ? argv[1] : "tests/data/beta_cdf.tsv";
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); return 2; }

    char sa[64], sx[64], sc[64];
    int64_t rows = 0, nan_ref = 0, nan_mismatch = 0, bad = 0;
    double worst = 0;
    while (fscanf(f, "%63s %63s %63s", sa, sx, sc) == 3) {
        double a = strtod(sa, NULL), x = strtod(sx, NULL);
        double got = le_beta_cdf(x, a, 0.5);
        rows++;
        if (!strcmp(sc, "nan")) {
            nan_ref++;
            if (!isnan(got)) { nan_mismatch++; if (nan_mismatch <= 5) printf("want NaN: a=%g x=%.17g got %g\n", a, x, got); }
            continue;
        }
        if (isnan(got)) { nan_mismatch++; if (nan_mismatch <= 5) printf("spurious NaN: a=%g x=%.17g\n", a, x); continue; }
        double want = strtod(sc, NULL);
        /* error relative to the scale of both the value and its complement */
        double err = fabs(got - want) / fmax(fmin(want, 1 - want), 1e-300);
        if (fabs(got - want) < 4e-16) err = 0;      /* within rounding of a double near 1 */
        if (err > worst) worst = err;
        if (err > 1e-9) { bad++; if (bad <= 5) printf("a=%g x=%.17g want %.17g got %.17g\n", a, x, want, got); }
    }
    fclose(f);
    printf("%" PRId64 " rows, %" PRId64 " reference NaN, %" PRId64 " NaN mismatches, %" PRId64 " value mismatches, worst rel err %.2e\n",
           rows, nan_ref, nan_mismatch, bad, worst);
    return rows == 0 || nan_mismatch || bad;
}
