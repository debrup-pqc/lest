/* le_gb_dreg against the reference's gb_cost() on tests/data/gb_dreg.tsv */
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int64_t le_gb_dreg(int64_t n, int64_t d1, double m1_value, int64_t d2, double *budget);

int main(int argc, char **argv)
{
    const char *path = argc > 1 ? argv[1] : "tests/data/gb_dreg.tsv";
    FILE *f = fopen(path, "r");
    if (!f) { perror(path); return 2; }
    int64_t n, d1, d2, want, rows = 0, bad = 0;
    char m1[128];
    while (fscanf(f, "%" SCNd64 " %" SCNd64 " %127s %" SCNd64 " %" SCNd64, &n, &d1, m1, &d2, &want) == 5) {
        int64_t got = le_gb_dreg(n, d1, strtod(m1, NULL), d2, NULL);
        rows++;
        if (got != want) {
            bad++;
            if (bad <= 10) printf("n=%" PRId64 " d1=%" PRId64 " m1=%s d2=%" PRId64 ": want %" PRId64 " got %" PRId64 "\n", n, d1, m1, d2, want, got);
        }
    }
    fclose(f);
    printf("%" PRId64 " rows, %" PRId64 " mismatches\n", rows, bad);
    return rows == 0 || bad;
}
