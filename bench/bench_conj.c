/*
 * Benchmark do teste dos conjugados: ns por expressão, lote de 2048 entradas,
 * mediana de 7 amostras. Também conta acertos bit a bit contra o valor exato.
 *
 *   ingênuo  C à mão: aproxima √2 em double e multiplica (x·(3+2√2)(3−2√2) + 1/3)
 *   estrito  código gerado pelo SNAM, f64 estrito (o IR já eliminou o produto)
 *   racional código gerado pelo SNAM, numerador inteiro e um arredondamento
 *
 *   bench_conj [--small]   --small usa |n| < 2^53 (x exato em double)
 */
#define _POSIX_C_SOURCE 199309L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "snam/snam.h"

void snam_conj(const double *restrict in, double *restrict out);
void snam_conj_ratio(const int64_t *restrict in, double *restrict out);

#define N 2048
static int64_t ns[N];
static double xs[N], out[N], ref[N];
static volatile double v_sqrt2 = 1.4142135623730951;

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}
static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

__attribute__((noinline)) static void run_naive(void) {
    const double s = v_sqrt2;
    for (int i = 0; i < N; i++) out[i] = xs[i] * ((3.0 + 2.0 * s) * (3.0 - 2.0 * s)) + 1.0 / 3.0;
}
__attribute__((noinline)) static void run_strict(void) {
    for (int i = 0; i < N; i++) snam_conj(&xs[i], &out[i]);
}
__attribute__((noinline)) static void run_ratio(void) {
    for (int i = 0; i < N; i++) snam_conj_ratio(&ns[i], &out[i]);
}

static void measure(const char *name, void (*fn)(void)) {
    double s[7];
    for (int w = 0; w < 50; w++) fn();
    for (int r = 0; r < 7; r++) {
        double t0 = now_ns();
        for (int rep = 0; rep < 200; rep++) fn();
        s[r] = (now_ns() - t0) / (200.0 * N);
    }
    qsort(s, 7, sizeof *s, cmpd);
    int same = 0;
    for (int i = 0; i < N; i++) same += out[i] == ref[i];
    printf("%-9s %7.3f ns/expr   bit a bit %4d/%d\n", name, s[3], same, N);
}

int main(int argc, char **argv) {
    int small = argc > 1 && strcmp(argv[1], "--small") == 0;
    uint64_t lcg = 42;
    snam_num t;
    snam_num_init(&t);
    mpq_t q;
    mpq_init(q);
    for (int i = 0; i < N; i++) {
        lcg = lcg * 6364136223846793005ull + 1442695040888963407ull;
        int64_t n = small ? (int64_t)(lcg >> 11) - (int64_t)(1ull << 52)
                          : (int64_t)(lcg >> 1) * ((lcg >> 7) & 1 ? 1 : -1);
        ns[i] = n;
        xs[i] = ldexp((double)n, -27);
        mpz_set_si(mpq_numref(q), (long)n);
        mpz_mul_ui(mpq_numref(q), mpq_numref(q), 3);
        mpz_add_ui(mpq_numref(q), mpq_numref(q), 1ul << 27);
        mpz_set_ui(mpq_denref(q), 3ul << 27);
        mpq_canonicalize(q);
        snam_num_set_mpq(&t, q);
        snam_num_to_double(&ref[i], &t);
    }
    printf("conjugados, %s\n", small ? "|n| < 2^53" : "n de 64 bits");
    measure("ingenuo", run_naive);
    measure("estrito", run_strict);
    measure("racional", run_ratio);
    mpq_clear(q);
    snam_num_clear(&t);
    return 0;
}
