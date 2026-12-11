/*
 * SNAM contra o MPFR: ponto flutuante de precisão arbitrária com
 * arredondamento correto em cada operação. É a referência mais usada para
 * contas de precisão em C (o GCC depende dele, o BigFloat do Julia é ele,
 * o SageMath usa).
 *
 *  A. confere as respostas exatas do SNAM com o MPFR a milhares de bits
 *  B. repete os testes de bench_padrao com o MPFR em várias precisões
 *
 *   bench_mpfr
 */
#define _POSIX_C_SOURCE 199309L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#include <mpfr.h>
#include "snam/snam.h"
#include "alg_progs.h"

void snam_alg_rot_n(const int64_t *restrict in, double *restrict out, size_t count);

#define CK(x) do {                                                                 \
        snam_status s_ = (x);                                                      \
        if (s_) {                                                                  \
            fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, snam_status_str(s_)); \
            exit(1);                                                               \
        }                                                                          \
    } while (0)

static double now_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}
static uint64_t xs(uint64_t *r) {
    *r ^= *r << 13;
    *r ^= *r >> 7;
    *r ^= *r << 17;
    return *r;
}
static long rnd_in(uint64_t *r, long lo, long hi) { return lo + (long)(xs(r) % (uint64_t)(hi - lo + 1)); }

static const mpfr_prec_t precs[] = {53, 113, 256, 1024, 4096};
#define NP ((int)(sizeof precs / sizeof *precs))

/* ------------------------------------------------------------------------ */
/* grade de bench_padrao (mesmas entradas)                                  */

#define NG 4096
static int64_t g_in[2 * NG];
static double g_ref[2 * NG], g_out[2 * NG];

static void grade_init(void) {
    uint64_t r = 0x2545F4914F6CDD1Dull;
    const int64_t lim = 1 << 20;
    for (int k = 0; k < 2 * NG; k++) g_in[k] = (int64_t)(xs(&r) % (uint64_t)(2 * lim + 1)) - lim;
    snam_ir ir;
    snam_ir_init(&ir);
    alg_build_rot(&ir, 1);
    snam_num vi[2], vo[2];
    for (int q = 0; q < 2; q++) { snam_num_init(&vi[q]); snam_num_init(&vo[q]); }
    for (int k = 0; k < NG; k++) {
        CK(snam_num_set_si(&vi[0], g_in[2 * k]));
        CK(snam_num_set_si(&vi[1], g_in[2 * k + 1]));
        CK(snam_ir_eval(&ir, vi, vo));
        for (int q = 0; q < 2; q++) CK(snam_num_to_double(&g_ref[2 * k + q], &vo[q]));
    }
    for (int q = 0; q < 2; q++) { snam_num_clear(&vi[q]); snam_num_clear(&vo[q]); }
    snam_ir_clear(&ir);
}

/* rotação da grade com o MPFR a p bits; devolve ns por ponto */
static double grade_mpfr(mpfr_prec_t p) {
    mpfr_t c, s, h, X, Y, a, b;
    mpfr_inits2(p, c, s, h, X, Y, a, b, (mpfr_ptr)0);
    const double t0 = now_ns();
    mpfr_const_pi(a, MPFR_RNDN);
    mpfr_div_ui(a, a, 12, MPFR_RNDN);
    mpfr_cos(c, a, MPFR_RNDN);
    mpfr_sin(s, a, MPFR_RNDN);
    mpfr_sqrt_ui(h, 3, MPFR_RNDN);
    mpfr_div_2ui(h, h, 1, MPFR_RNDN);
    for (int k = 0; k < NG; k++) {
        mpfr_set_si(X, (long)g_in[2 * k + 1], MPFR_RNDN);
        mpfr_div_2ui(X, X, 1, MPFR_RNDN);
        mpfr_add_si(X, X, (long)g_in[2 * k], MPFR_RNDN);
        mpfr_mul_si(Y, h, (long)g_in[2 * k + 1], MPFR_RNDN);
        mpfr_mul(a, c, X, MPFR_RNDN);
        mpfr_mul(b, s, Y, MPFR_RNDN);
        mpfr_sub(a, a, b, MPFR_RNDN);
        g_out[2 * k] = mpfr_get_d(a, MPFR_RNDN);
        mpfr_mul(a, s, X, MPFR_RNDN);
        mpfr_mul(b, c, Y, MPFR_RNDN);
        mpfr_add(a, a, b, MPFR_RNDN);
        g_out[2 * k + 1] = mpfr_get_d(a, MPFR_RNDN);
    }
    const double ns = (now_ns() - t0) / NG;
    mpfr_clears(c, s, h, X, Y, a, b, (mpfr_ptr)0);
    return ns;
}

static int grade_hits(void) {
    int h = 0;
    for (int k = 0; k < 2 * NG; k++) h += memcmp(&g_out[k], &g_ref[k], sizeof(double)) == 0;
    return h;
}

/* ------------------------------------------------------------------------ */
/* A. conferência                                                           */

static void parte_a(void) {
    printf("== A. As respostas do SNAM conferidas com o MPFR a milhares de bits ==\n\n");
    /* (√2 − 1)^k, k = 1..400 */
    enum { K = 400 };
    mpfr_t a, b, c;
    mpfr_inits2(20000, a, b, c, (mpfr_ptr)0);
    mpfr_set_ui(a, 1, MPFR_RNDN);
    mpfr_sqrt_ui(b, 2, MPFR_RNDN);
    mpfr_sub_ui(b, b, 1, MPFR_RNDN);
    snam_num x, base;
    snam_num_init(&x);
    snam_num_init(&base);
    CK(snam_num_set_sqrt2(&base));
    CK(snam_num_set_si(&x, 1));
    CK(snam_num_sub(&base, &base, &x));
    int ok = 0;
    for (int k = 1; k <= K; k++) {
        CK(snam_num_mul(&x, &x, &base));
        double d;
        CK(snam_num_to_double(&d, &x));
        ok += d == mpfr_get_d(b, MPFR_RNDN);
        mpfr_mul_2ui(c, b, 1, MPFR_RNDN);
        mpfr_sub(c, a, c, MPFR_RNDN);
        mpfr_swap(a, b);
        mpfr_swap(b, c);
    }
    printf("(√2 − 1)^k, k de 1 a %d: SNAM igual ao MPFR (20000 bits) em %d de %d\n", K, ok, K);
    /* grade */
    grade_mpfr(400);
    printf("grade girada 15°: SNAM igual ao MPFR (400 bits) em %d de %d coordenadas\n", grade_hits(), 2 * NG);
    /* cancelamento extremo: (√2 − 1)^30000 · 2^38146 */
    const long k = 30000, m = (long)floor((double)k * 1.2715533631889809);
    mpfr_set_prec(a, 200000);
    mpfr_sqrt_ui(a, 2, MPFR_RNDN);
    mpfr_sub_ui(a, a, 1, MPFR_RNDN);
    mpfr_pow_ui(a, a, (unsigned long)k, MPFR_RNDN);
    mpfr_mul_2si(a, a, m, MPFR_RNDN);
    snam_num two;
    snam_num_init(&two);
    CK(snam_num_pow_si(&x, &base, k));
    CK(snam_num_set_si(&two, 2));
    CK(snam_num_pow_si(&two, &two, m));
    CK(snam_num_mul(&x, &x, &two));
    double d;
    const double t0 = now_ns();
    CK(snam_num_to_double(&d, &x));
    const double t1 = now_ns();
    printf("(√2 − 1)^%ld · 2^%ld: SNAM %a em %.1f ms, MPFR (200000 bits) %a: %s\n\n", k, m, d, (t1 - t0) / 1e6,
           mpfr_get_d(a, MPFR_RNDN), d == mpfr_get_d(a, MPFR_RNDN) ? "iguais" : "DIFERENTES");
    snam_num_clear(&two);
    snam_num_clear(&x);
    snam_num_clear(&base);
    mpfr_clears(a, b, c, (mpfr_ptr)0);
}

/* ------------------------------------------------------------------------ */
/* B. o MPFR nos mesmos testes                                              */

static int ident_mpfr(mpfr_prec_t p) {
    mpfr_t one, two, s2, s3, s6, c2, h, meio, phi, a, b, t;
    mpfr_inits2(p, one, two, s2, s3, s6, c2, h, meio, phi, a, b, t, (mpfr_ptr)0);
    const mpfr_rnd_t R = MPFR_RNDN;
    int ok = 0;
    mpfr_set_ui(one, 1, R);
    mpfr_set_ui(two, 2, R);
    mpfr_ui_div(a, 1, (mpfr_set_ui(t, 10, R), t), R);
    mpfr_ui_div(b, 2, t, R);
    mpfr_add(b, a, b, R);
    mpfr_ui_div(a, 3, t, R);
    ok += mpfr_equal_p(a, b);
    mpfr_sqrt_ui(s2, 2, R);
    mpfr_sqr(t, s2, R);
    ok += mpfr_equal_p(t, two);
    mpfr_sqrt_ui(s3, 3, R);
    mpfr_sqrt_ui(s6, 6, R);
    mpfr_mul(t, s2, s3, R);
    ok += mpfr_equal_p(t, s6);
    mpfr_add_ui(a, s2, 1, R);
    mpfr_sub_ui(b, s2, 1, R);
    mpfr_mul(t, a, b, R);
    ok += mpfr_equal_p(t, one);
    mpfr_cbrt(c2, two, R);
    mpfr_sqr(t, c2, R);
    mpfr_mul(t, t, c2, R);
    ok += mpfr_equal_p(t, two);
    mpfr_set_d(meio, 0.5, R);
    mpfr_div_2ui(h, s3, 1, R);
    mpfr_sqr(a, meio, R);
    mpfr_sqr(b, h, R);
    mpfr_add(t, a, b, R);
    ok += mpfr_equal_p(t, one);
    mpfr_const_pi(t, R);
    mpfr_div_ui(t, t, 12, R);
    mpfr_cos(a, t, R);
    mpfr_sin(b, t, R);
    mpfr_sqr(a, a, R);
    mpfr_sqr(b, b, R);
    mpfr_add(t, a, b, R);
    ok += mpfr_equal_p(t, one);
    mpfr_sqrt_ui(a, 8, R);
    mpfr_mul_2ui(b, s2, 1, R);
    ok += mpfr_equal_p(a, b);
    mpfr_sqrt_ui(phi, 5, R);
    mpfr_add_ui(phi, phi, 1, R);
    mpfr_div_2ui(phi, phi, 1, R);
    mpfr_sqr(a, phi, R);
    mpfr_add_ui(b, phi, 1, R);
    ok += mpfr_equal_p(a, b);
    mpfr_sub_ui(a, s2, 1, R);
    mpfr_ui_div(a, 1, a, R);
    mpfr_add_ui(b, s2, 1, R);
    ok += mpfr_equal_p(a, b);
    mpfr_clears(one, two, s2, s3, s6, c2, h, meio, phi, a, b, t, (mpfr_ptr)0);
    return ok;
}

/* recorrência x(k+1) = x(k−1) − 2·x(k) a p bits, contra a verdade a 20000 bits:
   primeiro k com erro relativo ≥ 1 (até kmax) */
static int rec_mpfr(mpfr_prec_t p, int kmax) {
    mpfr_t a, b, c, ta, tb, tc, e;
    mpfr_inits2(p, a, b, c, (mpfr_ptr)0);
    mpfr_inits2(20000, ta, tb, tc, (mpfr_ptr)0);
    mpfr_init2(e, 64);
    mpfr_set_ui(a, 1, MPFR_RNDN);
    mpfr_sqrt_ui(b, 2, MPFR_RNDN);
    mpfr_sub_ui(b, b, 1, MPFR_RNDN);
    mpfr_set_ui(ta, 1, MPFR_RNDN);
    mpfr_sqrt_ui(tb, 2, MPFR_RNDN);
    mpfr_sub_ui(tb, tb, 1, MPFR_RNDN);
    int lixo = -1;
    for (int k = 1; k < kmax && lixo < 0; k++) {
        mpfr_mul_2ui(c, b, 1, MPFR_RNDN);
        mpfr_sub(c, a, c, MPFR_RNDN);
        mpfr_swap(a, b);
        mpfr_swap(b, c);
        mpfr_mul_2ui(tc, tb, 1, MPFR_RNDN);
        mpfr_sub(tc, ta, tc, MPFR_RNDN);
        mpfr_swap(ta, tb);
        mpfr_swap(tb, tc);
        mpfr_sub(e, b, tb, MPFR_RNDN);
        mpfr_div(e, e, tb, MPFR_RNDN);
        if (mpfr_cmpabs_ui(e, 1) >= 0) lixo = k + 1;
    }
    mpfr_clears(a, b, c, ta, tb, tc, e, (mpfr_ptr)0);
    return lixo;
}

/* colinearidade de (k, k·√2): fração que o MPFR diz alinhados; ns por teste */
static double colin_mpfr(mpfr_prec_t p, long n, double *ns) {
    mpfr_t s2, X[3], Y[3], d, e, f;
    mpfr_inits2(p, s2, d, e, f, X[0], X[1], X[2], Y[0], Y[1], Y[2], (mpfr_ptr)0);
    mpfr_sqrt_ui(s2, 2, MPFR_RNDN);
    uint64_t r = 777;
    long zero = 0;
    const double t0 = now_ns();
    for (long q = 0; q < n; q++) {
        for (int i = 0; i < 3; i++) {
            mpfr_set_si(X[i], rnd_in(&r, -1000000, 1000000), MPFR_RNDN);
            mpfr_mul(Y[i], X[i], s2, MPFR_RNDN);
        }
        mpfr_sub(d, X[1], X[0], MPFR_RNDN);
        mpfr_sub(e, Y[2], Y[0], MPFR_RNDN);
        mpfr_mul(d, d, e, MPFR_RNDN);
        mpfr_sub(e, Y[1], Y[0], MPFR_RNDN);
        mpfr_sub(f, X[2], X[0], MPFR_RNDN);
        mpfr_mul(e, e, f, MPFR_RNDN);
        mpfr_sub(d, d, e, MPFR_RNDN);
        zero += mpfr_zero_p(d) != 0;
    }
    *ns = (now_ns() - t0) / (double)n;
    mpfr_clears(s2, d, e, f, X[0], X[1], X[2], Y[0], Y[1], Y[2], (mpfr_ptr)0);
    return 100.0 * (double)zero / (double)n;
}

static void parte_b(void) {
    printf("== B. O MPFR nos mesmos testes, em várias precisões ==\n\n");
    printf("%-44s", "precisão (bits)");
    for (int i = 0; i < NP; i++) printf(" %9ld", (long)precs[i]);
    printf(" %9s\n", "SNAM");
    printf("%-44s", "1. igualdades verdadeiras que ele confirma");
    for (int i = 0; i < NP; i++) printf(" %6d/10", ident_mpfr(precs[i]));
    printf(" %6d/10\n", 10);
    printf("%-44s", "2. recorrência: passo em que vira lixo");
    for (int i = 0; i < NP; i++) printf(" %9d", rec_mpfr(precs[i], 8000));
    printf(" %9s\n", "nunca");
    double ns[NP];
    printf("%-44s", "4. colinearidade: diz alinhados");
    for (int i = 0; i < NP; i++) printf(" %8.1f%%", colin_mpfr(precs[i], 100000, &ns[i]));
    printf(" %8.1f%%\n", 100.0);
    printf("%-44s", "   ns por teste");
    for (int i = 0; i < NP; i++) printf(" %9.0f", ns[i]);
    printf(" %9s\n", "(ver bench_padrao)");
    printf("\n5. grade girada 15°: arredondando para double no fim\n");
    printf("%-26s %9s %15s\n", "", "ns/ponto", "acertos");
    static const mpfr_prec_t gp[] = {53, 64, 113, 256, 1024};
    for (size_t i = 0; i < sizeof gp / sizeof *gp; i++) {
        double t[5];
        for (int r = 0; r < 5; r++) t[r] = grade_mpfr(gp[i]);
        double best = t[0];
        for (int r = 1; r < 5; r++) best = t[r] < best ? t[r] : best;
        char nome[32];
        snprintf(nome, sizeof nome, "MPFR %ld bits", (long)gp[i]);
        printf("%-26s %9.1f %10d/%d\n", nome, best, grade_hits(), 2 * NG);
    }
    double best = 1e30;
    for (int r = 0; r < 50; r++) {
        const double t0 = now_ns();
        snam_alg_rot_n(g_in, g_out, NG);
        const double t = (now_ns() - t0) / NG;
        best = t < best ? t : best;
    }
    printf("%-26s %9.1f %10d/%d\n", "SNAM (código gerado)", best, grade_hits(), 2 * NG);
}

int main(void) {
    printf("SNAM contra MPFR %s (precisão arbitrária, arredondamento correto)\n\n", mpfr_get_version());
    grade_init();
    parte_a();
    parte_b();
    mpfr_free_cache();
    snam_free_cache();
    return 0;
}
