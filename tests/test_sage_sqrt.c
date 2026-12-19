/* le_sage_sqrt_int_log2 against Sage's RR(sqrt(int)) (tests/data/sage_sqrt.tsv) */
#include <math.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

double le_sage_sqrt_int_log2(uint64_t n);

int main(int argc, char **argv)
{
    const char *path = argc > 1 ? argv[1] : "tests/data/sage_sqrt.tsv";
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); return 2; }
    char sn[64];
    double want;
    int64_t rows = 0, bad = 0, wrong_in_sage = 0;
    while (fscanf(f, "%63s %lf", sn, &want) == 2) {
        uint64_t n = strtoull(sn, NULL, 10);
        double got = le_sage_sqrt_int_log2(n);
        rows++;
        if (fabs(want - 0.5 * log2((double)n)) > 1e-6) wrong_in_sage++;
        if (fabs(got - want) > 1e-9) { bad++; if (bad <= 5) printf("n=%s want %.12f got %.12f\n", sn, want, got); }
    }
    fclose(f);
    printf("%" PRId64 " values (%" PRId64 " where Sage's sqrt is wrong), %" PRId64 " mismatches\n", rows, wrong_in_sage, bad);
    return rows == 0 || bad;
}
