/* le_ln_beta_inc(t, 1/2, a) against mpmath (tests/data/beta_tail.tsv) */
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

double le_ln_beta_inc(double x, double a, double b);

int main(int argc, char **argv)
{
    const char *path = argc > 1 ? argv[1] : "tests/data/beta_tail.tsv";
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); return 2; }
    char sa[64], st[64], sv[64];
    int64_t rows = 0, bad = 0;
    double worst = 0;
    while (fscanf(f, "%63s %63s %63s", sa, st, sv) == 3) {
        double a = strtod(sa, NULL), t = strtod(st, NULL), want = strtod(sv, NULL);
        double got = le_ln_beta_inc(t, 0.5, a);
        double err = fabs(got - want) / fmax(1, fabs(want));
        rows++;
        if (!(err <= worst)) worst = err;
        if (!(err < 1e-10)) { bad++; if (bad <= 5) printf("a=%g t=%g want %.17g got %.17g\n", a, t, want, got); }
    }
    fclose(f);
    printf("%" PRId64 " rows, %" PRId64 " mismatches, worst error %.2e (relative, or absolute below 1)\n", rows, bad, worst);
    return rows == 0 || bad;
}
