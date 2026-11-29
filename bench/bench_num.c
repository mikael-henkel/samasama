/*
 * Benchmark do núcleo exato. Cada carga roda 7 vezes após aquecimento;
 * imprime a mediana em ns por operação.
 *
 *   bench_num            tabela legível
 *   bench_num --json     uma linha JSON por carga
 */
#define _POSIX_C_SOURCE 199309L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "snam/snam.h"

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static volatile size_t sink;

/* (3 + 2√2)(3 − 2√2) */
static long w_conj(long reps) {
    snam_num a, b, s2, k, r;
    snam_num_init(&a); snam_num_init(&b); snam_num_init(&s2); snam_num_init(&k); snam_num_init(&r);
    snam_num_set_sqrt2(&s2); snam_num_set_si(&k, 2); snam_num_mul(&s2, &s2, &k);
    snam_num_set_si(&k, 3);
    for (long i = 0; i < reps; i++) {
        snam_num_add(&a, &k, &s2);
        snam_num_sub(&b, &k, &s2);
        snam_num_mul(&r, &a, &b);
        sink += r.n;
    }
    snam_num_clear(&a); snam_num_clear(&b); snam_num_clear(&s2); snam_num_clear(&k); snam_num_clear(&r);
    return reps * 3;
}

/* 1/(1 + √2 + √3) */
static long w_inv(long reps) {
    snam_num x, t, r;
    snam_num_init(&x); snam_num_init(&t); snam_num_init(&r);
    snam_num_set_si(&x, 1);
    snam_num_set_sqrt2(&t); snam_num_add(&x, &x, &t);
    snam_num_set_sqrt3(&t); snam_num_add(&x, &x, &t);
    for (long i = 0; i < reps; i++) { snam_num_inv(&r, &x); sink += r.n; }
    snam_num_clear(&x); snam_num_clear(&t); snam_num_clear(&r);
    return reps;
}

/* vértices exatos de um triângulo equilátero, nível 5 (561 vértices) */
static long w_grid(long reps) {
    snam_num one;
    snam_num_init(&one);
    snam_num_set_si(&one, 1);
    snam_pt tri[3], p;
    for (int k = 0; k < 3; k++) snam_pt_init(&tri[k]);
    snam_pt_init(&p);
    snam_tri_equilateral(tri, &one);
    long ops = 0;
    for (long r = 0; r < reps; r++)
        for (uint64_t i = 0; i <= 32; i++)
            for (uint64_t j = 0; j <= i; j++) { snam_tri_vertex_exact(&p, tri, 5, i, j); sink += p.y.n; ops++; }
    for (int k = 0; k < 3; k++) snam_pt_clear(&tri[k]);
    snam_pt_clear(&p);
    snam_num_clear(&one);
    return ops;
}

/* pior caso: (1 + √2 + √3 + π + e)^12, termos e coeficientes crescem */
static long w_blowup(long reps) {
    snam_num x, t, r;
    snam_num_init(&x); snam_num_init(&t); snam_num_init(&r);
    snam_num_set_si(&x, 1);
    snam_num_set_sqrt2(&t); snam_num_add(&x, &x, &t);
    snam_num_set_sqrt3(&t); snam_num_add(&x, &x, &t);
    snam_num_set_pi(&t); snam_num_add(&x, &x, &t);
    snam_num_set_e(&t); snam_num_add(&x, &x, &t);
    for (long i = 0; i < reps; i++) {
        snam_num_set_si(&r, 1);
        for (int k = 0; k < 12; k++) snam_num_mul(&r, &r, &x);
        sink += r.n;
    }
    snam_num_clear(&x); snam_num_clear(&t); snam_num_clear(&r);
    return reps * 12;
}

/* projeção correta para f64 de 1/3 + √2·π */
static long w_round(long reps) {
    snam_num x, t;
    snam_num_init(&x); snam_num_init(&t);
    snam_num_set_sqrt2(&x); snam_num_set_pi(&t); snam_num_mul(&x, &x, &t);
    snam_num_set_q(&t, 1, 3); snam_num_add(&x, &x, &t);
    double d = 0;
    for (long i = 0; i < reps; i++) { snam_num_to_double(&d, &x); sink += (size_t)(d > 0); }
    snam_num_clear(&x); snam_num_clear(&t);
    return reps;
}

typedef struct { const char *name; long (*fn)(long); long reps; } load;

int main(int argc, char **argv) {
    int json = argc > 1 && strcmp(argv[1], "--json") == 0;
    const load loads[] = {
        {"conjugados", w_conj, 200000},
        {"inverso", w_inv, 50000},
        {"grade_exata_n5", w_grid, 20},
        {"explosao_12", w_blowup, 20},
        {"arredonda_f64", w_round, 20000},
    };
    for (size_t l = 0; l < sizeof loads / sizeof *loads; l++) {
        double s[7];
        loads[l].fn(loads[l].reps / 10 + 1);
        for (int r = 0; r < 7; r++) {
            double t0 = now_ns();
            long ops = loads[l].fn(loads[l].reps);
            s[r] = (now_ns() - t0) / (double)ops;
        }
        qsort(s, 7, sizeof *s, cmpd);
        if (json) printf("{\"carga\":\"%s\",\"ns_por_op\":%.1f,\"min\":%.1f,\"max\":%.1f}\n", loads[l].name, s[3], s[0], s[6]);
        else printf("%-16s %10.1f ns/op  (min %.1f, max %.1f)\n", loads[l].name, s[3], s[0], s[6]);
    }
    return 0;
}
