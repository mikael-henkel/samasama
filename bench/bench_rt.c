/*
 * Microbenchmark de snam_rt_q_to_f64 num laço com a função inline (vazão).
 * Denominador constante, como no código gerado. Mediana de 7 amostras.
 */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "snam/rt.h"

#define N 4096
static snam_i128 num[N];
static double out[N];

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}
static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

#define DEN ((snam_u128)UINT64_C(402653184))   /* 3·2^27, o do teste dos conjugados */

__attribute__((noinline)) static void run(void) {
    for (int i = 0; i < N; i++) out[i] = snam_rt_q_to_f64(num[i], DEN);
}

static void measure(const char *name) {
    double s[7];
    for (int w = 0; w < 20; w++) run();
    for (int r = 0; r < 7; r++) {
        double t0 = now_ns();
        for (int k = 0; k < 100; k++) run();
        s[r] = (now_ns() - t0) / (100.0 * N);
    }
    qsort(s, 7, sizeof *s, cmpd);
    double sum = 0;
    for (int i = 0; i < N; i++) sum += out[i];
    printf("%-24s %6.2f ns/conversão  (soma %g)\n", name, s[3], sum);
}

int main(void) {
    uint64_t l = 7;
    for (int i = 0; i < N; i++) { l = l * 6364136223846793005ull + 1442695040888963407ull;
        num[i] = (snam_i128)(int64_t)(l >> 1) * ((l >> 9) & 1 ? 3 : -3) + (1 << 27); }
    measure("n de 64 bits (~2^65)");
    for (int i = 0; i < N; i++) { l = l * 6364136223846793005ull + 1442695040888963407ull;
        num[i] = (snam_i128)((int64_t)(l >> 11) - (int64_t)(1ull << 52)) * 3 + (1 << 27); }
    measure("|n| < 2^53 (~2^54)");
    for (int i = 0; i < N; i++) { l = l * 6364136223846793005ull + 1442695040888963407ull;
        int sh = (int)(l % 60); num[i] = (snam_i128)(int64_t)((l >> 3) >> sh) * ((l >> 7) & 1 ? 1 : -1); }
    measure("magnitudes misturadas");
    for (int i = 0; i < N; i++) { l = l * 6364136223846793005ull + 1442695040888963407ull;
        num[i] = (snam_i128)((int64_t)(l >> 13) - (int64_t)(1ull << 50)) * 3 + (1 << 27); }
    measure("|n| < 2^50 (num < 2^53)");
    return 0;
}
