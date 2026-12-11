/*
 * Benchmark do modo algébrico: grade equilátera girada 15°.
 * Ponto (i, j) da rede triangular: X = i + j/2, Y = j·√3/2, girado por 15°.
 * ns por ponto (as duas coordenadas), lote de 4096, mediana de 7 amostras,
 * e acertos bit a bit contra o valor exato (arredondamento correto).
 *
 *   ingenuo    C à mão: cos/sin de π/12 e √3/2 em double
 *   estrito    código gerado pelo SNAM, f64 estrito (constantes arredondadas);
 *              é o que a versão anterior consegue gerar para este programa
 *   algebrico  código gerado pelo SNAM, coordenadas inteiras na base
 *              {1, √2, √3, √6} e uma projeção exata por saída
 *
 *   bench_alg [limite]   |i|, |j| ≤ limite (padrão 2^20)
 */
#define _POSIX_C_SOURCE 199309L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "snam/snam.h"
#include "alg_progs.h"

void snam_alg_rot_n(const int64_t *restrict in, double *restrict out, size_t count);
void snam_alg_rot_strict_n(const double *restrict in, double *restrict out, size_t count);

#define N 4096
static int64_t ins[2 * N];
static double dins[2 * N], out[2 * N], ref[2 * N];
static volatile double v_pi = 3.14159265358979323846;

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}
static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static __attribute__((noinline)) void naive_n(const double *restrict in, double *restrict o, size_t n) {
    const double c = cos(v_pi / 12), s = sin(v_pi / 12), h = sqrt(3.0) / 2;
    for (size_t k = 0; k < n; k++) {
        const double X = in[2 * k] + 0.5 * in[2 * k + 1], Y = h * in[2 * k + 1];
        o[2 * k] = c * X - s * Y;
        o[2 * k + 1] = s * X + c * Y;
    }
}

static int exact_hits(void) {
    int h = 0;
    for (int k = 0; k < 2 * N; k++) h += memcmp(&out[k], &ref[k], sizeof(double)) == 0;
    return h;
}

typedef void (*run_fn)(void);
static void r_naive(void) { naive_n(dins, out, N); }
static void r_strict(void) { snam_alg_rot_strict_n(dins, out, N); }
static void r_alg(void) { snam_alg_rot_n(ins, out, N); }

static double measure(run_fn f) {
    double t[7];
    for (int w = 0; w < 3; w++) f();
    for (int r = 0; r < 7; r++) {
        int reps = 50;
        double t0 = now_ns();
        for (int q = 0; q < reps; q++) f();
        t[r] = (now_ns() - t0) / ((double)reps * N);
    }
    qsort(t, 7, sizeof *t, cmpd);
    return t[3];
}

int main(int argc, char **argv) {
    const int64_t lim = argc > 1 ? atoll(argv[1]) : (1 << 20);
    if (lim < 1 || lim > (1 << 20)) { fprintf(stderr, "limite em [1, 2^20]\n"); return 2; }
    uint64_t r = 0x2545F4914F6CDD1Dull;
    for (int k = 0; k < 2 * N; k++) {
        r ^= r << 13; r ^= r >> 7; r ^= r << 17;
        ins[k] = (int64_t)(r % (uint64_t)(2 * lim + 1)) - lim;
        dins[k] = (double)ins[k];
    }
    /* referência exata pela biblioteca */
    snam_ir ir;
    snam_ir_init(&ir);
    alg_build_rot(&ir, 1);
    snam_num vi[2], vo[2];
    for (int q = 0; q < 2; q++) { snam_num_init(&vi[q]); snam_num_init(&vo[q]); }
    for (int k = 0; k < N; k++) {
        snam_num_set_si(&vi[0], ins[2 * k]);
        snam_num_set_si(&vi[1], ins[2 * k + 1]);
        if (snam_ir_eval(&ir, vi, vo) || snam_num_to_double(&ref[2 * k], &vo[0]) ||
            snam_num_to_double(&ref[2 * k + 1], &vo[1])) { fprintf(stderr, "referência falhou\n"); return 1; }
    }
    printf("grade equilátera girada 15°, |i|,|j| ≤ %lld, %d pontos\n", (long long)lim, N);
    const struct { const char *name; run_fn f; } runs[] = {{"ingenuo", r_naive}, {"estrito", r_strict}, {"algebrico", r_alg}};
    for (int q = 0; q < 3; q++) {
        const double ns = measure(runs[q].f);
        runs[q].f();
        printf("%-10s %7.2f ns/ponto   bit a bit %4d/%d\n", runs[q].name, ns, exact_hits(), 2 * N);
    }
    for (int q = 0; q < 2; q++) { snam_num_clear(&vi[q]); snam_num_clear(&vo[q]); }
    snam_ir_clear(&ir);
    return 0;
}
