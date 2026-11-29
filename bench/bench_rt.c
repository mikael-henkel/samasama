/*
 * Vazão da projeção racional em f64 com denominador constante, como no
 * código gerado. As duas rotas usam os mesmos buffers, e a ordem das
 * medições se alterna a cada uma das sete amostras.
 */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "snam/rt_simd.h"

#define N 4096
enum { SAMPLES = 7, REPEATS = 100 };
static snam_i128 num[N];
static double out[N];
static volatile double output_sum;

typedef void (*project_batch)(void);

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

__attribute__((noinline)) static void run_scalar(void) {
    for (int i = 0; i < N; i++) out[i] = snam_rt_q_to_f64(num[i], DEN);
}

#ifdef SNAM_RT_HAS_SIMD4
SNAM_RT_TARGET_SIMD4 __attribute__((noinline)) static void run_simd4(void) {
    int i = 0;
    for (; N - i >= 4; i += 4) snam_rt_q_to_f64x4(num + i, DEN, out + i);
    for (; i < N; i++) out[i] = snam_rt_q_to_f64(num[i], DEN);
}
#endif

static double sample(project_batch run) {
    double start = now_ns();
    for (int k = 0; k < REPEATS; k++) run();
    return (now_ns() - start) / ((double)REPEATS * N);
}

static int measure(const char *name, project_batch simd4) {
    double scalar[SAMPLES], simd[SAMPLES];
    if (simd4) {
        double reference[N];
        run_scalar();
        memcpy(reference, out, sizeof reference);
        simd4();
        if (memcmp(reference, out, sizeof reference) != 0) {
            fprintf(stderr, "%s: SIMD4 divergiu do escalar bit a bit\n", name);
            return 0;
        }
    }

    for (int w = 0; w < 20; w++) {
        run_scalar();
        if (simd4) simd4();
    }
    for (int r = 0; r < SAMPLES; r++) {
        if (simd4 && r % 2 != 0) simd[r] = sample(simd4);
        scalar[r] = sample(run_scalar);
        if (simd4 && r % 2 == 0) simd[r] = sample(simd4);
    }
    double sum = 0.0;
    for (int i = 0; i < N; i++) sum += out[i];
    output_sum = sum;
    qsort(scalar, SAMPLES, sizeof scalar[0], cmpd);
    double middle = scalar[SAMPLES / 2];
    printf("%-24s escalar %6.2f ns/conversão", name, middle);
    if (simd4) {
        qsort(simd, SAMPLES, sizeof simd[0], cmpd);
        double middle_simd = simd[SAMPLES / 2];
        printf("  SIMD4 %6.2f ns/conversão  %5.2fx", middle_simd, middle / middle_simd);
    }
    putchar('\n');
    return 1;
}

int main(void) {
    project_batch simd4 = NULL;
#ifdef SNAM_RT_HAS_SIMD4
    if (snam_rt_has_simd4()) simd4 = run_simd4;
#endif
    if (!simd4) puts("SIMD4 indisponível. Medição escalar.");

    uint64_t l = 7;
    for (int i = 0; i < N; i++) { l = l * 6364136223846793005ull + 1442695040888963407ull;
        num[i] = (snam_i128)(int64_t)(l >> 1) * ((l >> 9) & 1 ? 3 : -3) + (1 << 27); }
    if (!measure("n de 64 bits (~2^65)", simd4)) return EXIT_FAILURE;
    for (int i = 0; i < N; i++) { l = l * 6364136223846793005ull + 1442695040888963407ull;
        num[i] = (snam_i128)((int64_t)(l >> 11) - (int64_t)(1ull << 52)) * 3 + (1 << 27); }
    if (!measure("|n| ≤ 2^52 (~2^54)", simd4)) return EXIT_FAILURE;
    for (int i = 0; i < N; i++) { l = l * 6364136223846793005ull + 1442695040888963407ull;
        int sh = (int)(l % 60); num[i] = (snam_i128)(int64_t)((l >> 3) >> sh) * ((l >> 7) & 1 ? 1 : -1); }
    if (!measure("magnitudes misturadas", simd4)) return EXIT_FAILURE;
    for (int i = 0; i < N; i++) { l = l * 6364136223846793005ull + 1442695040888963407ull;
        num[i] = (snam_i128)((int64_t)(l >> 13) - (int64_t)(1ull << 50)) * 3 + (1 << 27); }
    if (!measure("|n| ≤ 2^50 (num < 2^53)", simd4)) return EXIT_FAILURE;
    return EXIT_SUCCESS;
}
