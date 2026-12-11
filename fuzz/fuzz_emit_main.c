/* Roda o código gerado por fuzz_emit sobre os dados e compara bit a bit. */
#include <stdio.h>
#include <stdint.h>
#include <string.h>

void fz(const int64_t *restrict in, double *restrict out);

int main(int argc, char **argv) {
    FILE *d = argc > 1 ? fopen(argv[1], "r") : NULL;
    if (!d) return 2;
    int nin, nout, bad = 0, n = 0;
    if (fscanf(d, "%d %d", &nin, &nout) != 2) return 2;
    for (;;) {
        int64_t in[2];
        long long v;
        unsigned long long e[3];
        int ok = 1;
        for (int i = 0; i < nin && ok; i++) { ok = fscanf(d, "%lld", &v) == 1; in[i] = v; }
        for (int k = 0; k < nout && ok; k++) ok = fscanf(d, "%llx", &e[k]) == 1;
        if (!ok) break;
        double out[3];
        fz(in, out);
        for (int k = 0; k < nout; k++) {
            uint64_t b;
            memcpy(&b, &out[k], sizeof b);
            if (b != e[k]) {
                if (bad < 5) fprintf(stderr, "entrada %lld %lld saída %d: %a, esperado %016llx\n",
                                     (long long)in[0], nin > 1 ? (long long)in[1] : 0LL, k, out[k], e[k]);
                bad++;
            }
        }
        n++;
    }
    fclose(d);
    if (bad) { fprintf(stderr, "%d divergências em %d casos\n", bad, n); return 1; }
    return 0;
}
