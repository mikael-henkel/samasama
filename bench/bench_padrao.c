/*
 * SNAM contra o padrão de hoje: ponto flutuante IEEE 754 (float, double,
 * long double de 80 bits e, se o compilador tiver, __float128 em software).
 * Todos os testes têm resposta certa conhecida:
 *
 *  1. igualdades verdadeiras da matemática (√2·√2 = 2, cos²15° + sen²15° = 1…)
 *  2. recorrência que cancela: x(k+1) = x(k−1) − 2·x(k), com x(0) = 1 e
 *     x(1) = √2 − 1. A resposta exata é (√2 − 1)^k, mas qualquer erro de
 *     arredondamento cresce como (1 + √2)^k
 *  3. girar um ponto 15° muitas vezes: a cada 24 passos ele volta ao início
 *  4. colinearidade: três pontos sobre a reta y = √2·x
 *  5. girar uma grade 15°: último bit e velocidade
 *
 * O erro do ponto flutuante é medido exatamente pelo próprio SNAM: cada
 * resultado vira um racional exato e é comparado com o valor exato.
 *
 *   bench_padrao [--csv arquivo]   grava também o erro do teste 2 passo a passo
 */
#define _POSIX_C_SOURCE 199309L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#include "snam/snam.h"
#include "alg_progs.h"
#ifdef SNAM_HAVE_QUADMATH
#include <quadmath.h>
__extension__ typedef __float128 wide_t;
#define W_FREXP frexpq
#define W_LDEXP ldexpq
#define W_FLOOR floorq
#else
typedef long double wide_t;
#define W_FREXP frexpl
#define W_LDEXP ldexpl
#define W_FLOOR floorl
#endif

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

/* ------------------------------------------------------------------------ */
/* o mesmo código para cada tipo de ponto flutuante                         */

#define NID 10
static const char *const ident_txt[NID] = {
    "0,1 + 0,2 = 0,3",
    "√2 · √2 = 2",
    "√2 · √3 = √6",
    "(√2 + 1)·(√2 − 1) = 1",
    "∛2 · ∛2 · ∛2 = 2",
    "(1/2)² + (√3/2)² = 1",
    "cos²15° + sen²15° = 1",
    "√8 = 2·√2",
    "φ² = φ + 1, φ = (1 + √5)/2",
    "1/(√2 − 1) = √2 + 1",
};

#define DEF_TIPO(T, N, SQRT, CBRT, COS, SIN, ACOS)                                    \
    static void ident_##N(int *r) {                                                   \
        volatile T v1 = 1, v2 = 2, v3 = 3, v5 = 5, v6 = 6, v8 = 8, v10 = 10, vm1 = -1; \
        const T one = v1, two = v2, three = v3, ten = v10, pi = ACOS(vm1);             \
        const T s2 = SQRT(two), s3 = SQRT(three), s6 = SQRT(v6), c2 = CBRT(two);       \
        const T c15 = COS(pi / 12), s15 = SIN(pi / 12), h = s3 / 2, meio = one / 2;    \
        const T phi = (one + SQRT(v5)) / 2;                                            \
        r[0] = one / ten + two / ten == three / ten;                                   \
        r[1] = s2 * s2 == two;                                                         \
        r[2] = s2 * s3 == s6;                                                          \
        r[3] = (s2 + one) * (s2 - one) == one;                                         \
        r[4] = c2 * c2 * c2 == two;                                                    \
        r[5] = meio * meio + h * h == one;                                             \
        r[6] = c15 * c15 + s15 * s15 == one;                                           \
        r[7] = SQRT(v8) == two * s2;                                                   \
        r[8] = phi * phi == phi + one;                                                 \
        r[9] = one / (s2 - one) == s2 + one;                                           \
    }                                                                                 \
    /* (a + b√2)(a − b√2) = a² − 2b² para a, b inteiros sorteados em [1, 1000] */     \
    static long aleat_##N(long n) {                                                   \
        volatile T v2 = 2;                                                            \
        const T s2 = SQRT(v2);                                                        \
        uint64_t r = 12345;                                                           \
        long falhas = 0;                                                              \
        for (long q = 0; q < n; q++) {                                                \
            const T a = (T)rnd_in(&r, 1, 1000);                                       \
            const T b = (T)rnd_in(&r, 1, 1000);                                       \
            falhas += (a + b * s2) * (a - b * s2) != a * a - 2 * b * b;               \
        }                                                                             \
        return falhas;                                                                \
    }                                                                                 \
    static void rec_##N(wide_t *out, int kmax) {                                      \
        volatile T v1 = 1, v2 = 2;                                                    \
        T a = v1, b = SQRT(v2) - v1;                                                  \
        out[0] = (wide_t)a;                                                           \
        out[1] = (wide_t)b;                                                           \
        for (int k = 1; k < kmax; k++) {                                              \
            const T c = a - 2 * b;                                                    \
            a = b;                                                                    \
            b = c;                                                                    \
            out[k + 1] = (wide_t)b;                                                   \
        }                                                                             \
    }                                                                                 \
    static void gira_##N(const long *marcas, int nm, double *dist) {                  \
        volatile T vm1 = -1;                                                          \
        const T pi = ACOS(vm1), c = COS(pi / 12), s = SIN(pi / 12);                   \
        T x = 1, y = 0;                                                               \
        long v = 0;                                                                   \
        for (int m = 0; m < nm; m++) {                                                \
            for (; v < marcas[m]; v++)                                                \
                for (int k = 0; k < 24; k++) {                                        \
                    const T nx = c * x - s * y;                                       \
                    y = s * x + c * y;                                                \
                    x = nx;                                                           \
                }                                                                     \
            dist[m] = (double)SQRT((x - 1) * (x - 1) + y * y);                        \
        }                                                                             \
    }                                                                                 \
    static void colin_##N(long n, long *cont) {                                       \
        volatile T v2 = 2;                                                            \
        const T s2 = SQRT(v2);                                                        \
        uint64_t r = 777;                                                             \
        for (long q = 0; q < n; q++) {                                                \
            const T x1 = (T)rnd_in(&r, -1000000, 1000000);                            \
            const T x2 = (T)rnd_in(&r, -1000000, 1000000);                            \
            const T x3 = (T)rnd_in(&r, -1000000, 1000000);                            \
            const T y1 = x1 * s2, y2 = x2 * s2, y3 = x3 * s2;                         \
            const T d = (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1);                \
            cont[d < 0 ? 0 : d == 0 ? 1 : 2]++;                                       \
        }                                                                             \
    }                                                                                 \
    static __attribute__((noinline)) void grade_##N(const int64_t *in, double *o, size_t n) { \
        volatile T vm1 = -1, v3 = 3;                                                  \
        const T pi = ACOS(vm1), c = COS(pi / 12), s = SIN(pi / 12), h = SQRT(v3) / 2; \
        for (size_t k = 0; k < n; k++) {                                              \
            const T i = (T)in[2 * k], j = (T)in[2 * k + 1];                           \
            const T X = i + j / 2, Y = h * j;                                         \
            o[2 * k] = (double)(c * X - s * Y);                                       \
            o[2 * k + 1] = (double)(s * X + c * Y);                                   \
        }                                                                             \
    }

DEF_TIPO(float, f32, sqrtf, cbrtf, cosf, sinf, acosf)
DEF_TIPO(double, f64, sqrt, cbrt, cos, sin, acos)
DEF_TIPO(long double, f80, sqrtl, cbrtl, cosl, sinl, acosl)
#ifdef SNAM_HAVE_QUADMATH
DEF_TIPO(wide_t, f128, sqrtq, cbrtq, cosq, sinq, acosq)
#endif

typedef struct {
    const char *nome;
    void (*ident)(int *);
    long (*aleat)(long);
    void (*rec)(wide_t *, int);
    void (*gira)(const long *, int, double *);
    void (*colin)(long, long *);
    void (*grade)(const int64_t *, double *, size_t);
} tipo;

static const tipo tipos[] = {
    {"float", ident_f32, aleat_f32, rec_f32, gira_f32, colin_f32, grade_f32},
    {"double", ident_f64, aleat_f64, rec_f64, gira_f64, colin_f64, grade_f64},
    {"long double", ident_f80, aleat_f80, rec_f80, gira_f80, colin_f80, grade_f80},
#ifdef SNAM_HAVE_QUADMATH
    {"__float128", ident_f128, aleat_f128, rec_f128, gira_f128, colin_f128, grade_f128},
#endif
};
#define NT ((int)(sizeof tipos / sizeof *tipos))

/* ------------------------------------------------------------------------ */
/* o lado exato                                                             */

static snam_num one, two, s2, s3, s5, s6, c2, c15, s15, h, meio, phi;

static void consts_init(void) {
    snam_num *all[] = {&one, &two, &s2, &s3, &s5, &s6, &c2, &c15, &s15, &h, &meio, &phi};
    for (size_t i = 0; i < sizeof all / sizeof *all; i++) snam_num_init(all[i]);
    snam_num q4;
    snam_num_init(&q4);
    CK(snam_num_set_si(&one, 1));
    CK(snam_num_set_si(&two, 2));
    CK(snam_num_set_sqrt2(&s2));
    CK(snam_num_set_sqrt3(&s3));
    CK(snam_num_set_root_q(&s5, 5, 1, 2));
    CK(snam_num_set_root_q(&s6, 6, 1, 2));
    CK(snam_num_set_root_q(&c2, 2, 1, 3));
    CK(snam_num_set_q(&q4, 1, 4));
    CK(snam_num_set_q(&meio, 1, 2));
    /* cos 15° = (√6 + √2)/4 e sen 15° = (√6 − √2)/4, exatos */
    CK(snam_num_add(&c15, &s6, &s2));
    CK(snam_num_mul(&c15, &c15, &q4));
    CK(snam_num_sub(&s15, &s6, &s2));
    CK(snam_num_mul(&s15, &s15, &q4));
    CK(snam_num_mul(&h, &s3, &meio));
    CK(snam_num_add(&phi, &one, &s5));
    CK(snam_num_mul(&phi, &phi, &meio));
    snam_num_clear(&q4);
}

static void ident_snam(int *r) {
    snam_num a, b, t;
    snam_num_init(&a);
    snam_num_init(&b);
    snam_num_init(&t);
    CK(snam_num_set_q(&a, 1, 10));
    CK(snam_num_set_q(&b, 2, 10));
    CK(snam_num_add(&t, &a, &b));
    CK(snam_num_set_q(&a, 3, 10));
    r[0] = snam_num_equal(&t, &a);
    CK(snam_num_mul(&t, &s2, &s2));
    r[1] = snam_num_equal(&t, &two);
    CK(snam_num_mul(&t, &s2, &s3));
    r[2] = snam_num_equal(&t, &s6);
    CK(snam_num_add(&a, &s2, &one));
    CK(snam_num_sub(&b, &s2, &one));
    CK(snam_num_mul(&t, &a, &b));
    r[3] = snam_num_equal(&t, &one);
    CK(snam_num_mul(&t, &c2, &c2));
    CK(snam_num_mul(&t, &t, &c2));
    r[4] = snam_num_equal(&t, &two);
    CK(snam_num_mul(&a, &meio, &meio));
    CK(snam_num_mul(&b, &h, &h));
    CK(snam_num_add(&t, &a, &b));
    r[5] = snam_num_equal(&t, &one);
    CK(snam_num_mul(&a, &c15, &c15));
    CK(snam_num_mul(&b, &s15, &s15));
    CK(snam_num_add(&t, &a, &b));
    r[6] = snam_num_equal(&t, &one);
    CK(snam_num_set_root_q(&a, 8, 1, 2));
    CK(snam_num_mul(&b, &two, &s2));
    r[7] = snam_num_equal(&a, &b);
    CK(snam_num_mul(&a, &phi, &phi));
    CK(snam_num_add(&b, &phi, &one));
    r[8] = snam_num_equal(&a, &b);
    CK(snam_num_sub(&a, &s2, &one));
    CK(snam_num_inv(&a, &a));
    CK(snam_num_add(&b, &s2, &one));
    r[9] = snam_num_equal(&a, &b);
    snam_num_clear(&a);
    snam_num_clear(&b);
    snam_num_clear(&t);
}

static long aleat_snam(long n) {
    uint64_t r = 12345;
    long falhas = 0;
    snam_num a, b, bs, p, m, t, u;
    snam_num *all[] = {&a, &b, &bs, &p, &m, &t, &u};
    for (int i = 0; i < 7; i++) snam_num_init(all[i]);
    for (long q = 0; q < n; q++) {
        const long ai = rnd_in(&r, 1, 1000), bi = rnd_in(&r, 1, 1000);
        CK(snam_num_set_si(&a, ai));
        CK(snam_num_set_si(&b, bi));
        CK(snam_num_mul(&bs, &b, &s2));
        CK(snam_num_add(&p, &a, &bs));
        CK(snam_num_sub(&m, &a, &bs));
        CK(snam_num_mul(&t, &p, &m));
        CK(snam_num_set_si(&u, ai * ai - 2 * bi * bi));
        falhas += !snam_num_equal(&t, &u);
    }
    for (int i = 0; i < 7; i++) snam_num_clear(all[i]);
    return falhas;
}

/* valor exato de um número de ponto flutuante, como racional */
static void wide_to_q(mpq_t q, wide_t v) {
    if (v == 0) { mpq_set_ui(q, 0, 1); return; }
    int e;
    wide_t m = W_FREXP(v, &e);
    const int neg = m < 0;
    if (neg) m = -m;
    m = W_LDEXP(m, 64);
    const wide_t hi = W_FLOOR(m);
    const wide_t lo = W_LDEXP(m - hi, 64);
    mpz_t z;
    mpz_init(z);
    mpz_set_ui(z, (unsigned long)hi);
    mpz_mul_2exp(z, z, 64);
    mpz_add_ui(z, z, (unsigned long)lo);
    if (neg) mpz_neg(z, z);
    mpq_set_z(q, z);
    if (e >= 128) mpq_mul_2exp(q, q, (mp_bitcnt_t)(e - 128));
    else mpq_div_2exp(q, q, (mp_bitcnt_t)(128 - e));
    mpz_clear(z);
}

/* |v − x| / |x|, calculado exatamente e arredondado uma vez */
static double rel_err(const snam_num *x, wide_t v) {
    mpq_t q;
    mpq_init(q);
    wide_to_q(q, v);
    snam_num c;
    snam_num_init(&c);
    CK(snam_num_set_mpq(&c, q));
    CK(snam_num_sub(&c, &c, x));
    CK(snam_num_div(&c, &c, x));
    double r;
    CK(snam_num_to_double(&r, &c));
    snam_num_clear(&c);
    mpq_clear(q);
    return fabs(r);
}

static const char *fmt_err(char *buf, size_t n, double e) {
    if (e == 0) snprintf(buf, n, "0");
    else if (e >= 1) snprintf(buf, n, "%.0e LIXO", e);
    else snprintf(buf, n, "%.0e", e);
    return buf;
}

static int64_t ord(double x) {
    int64_t b;
    memcpy(&b, &x, sizeof b);
    return b < 0 ? -(b & INT64_MAX) : b;
}

/* ------------------------------------------------------------------------ */

static void teste1(void) {
    printf("\n== 1. Igualdades que são verdadeiras na matemática ==\n");
    printf("   (V = o sistema diz que é igual; F = diz que é diferente)\n\n");
    printf("%-30s", "");
    for (int t = 0; t < NT; t++) printf(" %11s", tipos[t].nome);
    printf(" %11s\n", "SNAM");
    int r[NT + 1][NID], ok[NT + 1];
    for (int t = 0; t < NT; t++) tipos[t].ident(r[t]);
    ident_snam(r[NT]);
    for (int t = 0; t <= NT; t++) {
        ok[t] = 0;
        for (int i = 0; i < NID; i++) ok[t] += r[t][i];
    }
    for (int i = 0; i < NID; i++) {
        /* alinhamento: a largura conta bytes, os símbolos ocupam mais de um */
        const char *s = ident_txt[i];
        int vis = 0;
        for (const char *p = s; *p; p++) vis += ((unsigned char)*p & 0xC0) != 0x80;
        printf("%s%*s", s, 30 - vis, "");
        for (int t = 0; t <= NT; t++) printf(" %11s", r[t][i] ? "V" : "F");
        printf("\n");
    }
    printf("%-30s", "acertos");
    for (int t = 0; t <= NT; t++) printf(" %8d/%d", ok[t], NID);
    printf("\n\n");
    const long n = 1000000;
    printf("(a + b√2)·(a − b√2) = a² − 2b², a e b inteiros sorteados de 1 a 1000, %ld sorteios:\n", n);
    for (int t = 0; t < NT; t++) {
        const long f = tipos[t].aleat(n);
        printf("   %-12s diz que é diferente em %7ld casos (%5.1f%%)\n", tipos[t].nome, f, 100.0 * (double)f / (double)n);
    }
    const double t0 = now_ns();
    const long f = aleat_snam(n);
    const double t1 = now_ns();
    printf("   %-12s diz que é diferente em %7ld casos (%5.1f%%)   [%.0f ns por conferência]\n", "SNAM", f,
           100.0 * (double)f / (double)n, (t1 - t0) / (double)n);
}

#define KMAX 200
static void teste2(const char *csv) {
    printf("\n== 2. Recorrência que cancela: x(k+1) = x(k−1) − 2·x(k), resposta exata (√2 − 1)^k ==\n");
    printf("   (erro relativo; LIXO = erro maior que o próprio valor)\n\n");
    static wide_t v[NT][KMAX + 1];
    for (int t = 0; t < NT; t++) tipos[t].rec(v[t], KMAX);
    snam_num x[KMAX + 1], ref;
    for (int k = 0; k <= KMAX; k++) snam_num_init(&x[k]);
    snam_num_init(&ref);
    CK(snam_num_set_si(&x[0], 1));
    CK(snam_num_sub(&x[1], &s2, &one));
    const double t0 = now_ns();
    for (int k = 1; k < KMAX; k++) {
        CK(snam_num_mul(&x[k + 1], &x[k], &two));
        CK(snam_num_sub(&x[k + 1], &x[k - 1], &x[k + 1]));
    }
    const double t1 = now_ns();
    CK(snam_num_pow_si(&ref, &x[1], KMAX));
    const int confere = snam_num_equal(&ref, &x[KMAX]);
    double err[NT][KMAX + 1];
    int lixo[NT];
    for (int t = 0; t < NT; t++) {
        lixo[t] = -1;
        for (int k = 0; k <= KMAX; k++) {
            err[t][k] = rel_err(&x[k], v[t][k]);
            if (lixo[t] < 0 && err[t][k] >= 1) lixo[t] = k;
        }
    }
    printf("%5s %12s %14s", "k", "valor certo", "double calcula");
    for (int t = 0; t < NT; t++) printf(" %14s", tipos[t].nome);
    printf(" %8s\n", "SNAM");
    static const int ks[] = {5, 10, 15, 20, 30, 40, 50, 60, 80, 100, 150, 200};
    for (size_t i = 0; i < sizeof ks / sizeof *ks; i++) {
        const int k = ks[i];
        double xd;
        CK(snam_num_to_double(&xd, &x[k]));
        printf("%5d %12.3e %14.3e", k, xd, (double)v[1][k]);
        char b[32];
        for (int t = 0; t < NT; t++) printf(" %14s", fmt_err(b, sizeof b, err[t][k]));
        printf(" %8s\n", "0");
    }
    printf("\nprimeiro passo em que vira LIXO:");
    for (int t = 0; t < NT; t++) printf("  %s k=%d", tipos[t].nome, lixo[t]);
    printf("  SNAM nunca\n");
    printf("SNAM: %d passos em %.1f µs; x(%d) confere com (√2 − 1)^%d calculado direto: %s\n", KMAX - 1,
           (t1 - t0) / 1e3, KMAX, KMAX, confere ? "sim" : "NÃO");
    if (csv) {
        FILE *f = fopen(csv, "w");
        if (f) {
            fprintf(f, "k");
            for (int t = 0; t < NT; t++) fprintf(f, ",%s", tipos[t].nome);
            fprintf(f, "\n");
            for (int k = 1; k <= KMAX; k++) {
                fprintf(f, "%d", k);
                for (int t = 0; t < NT; t++) fprintf(f, ",%.3e", err[t][k]);
                fprintf(f, "\n");
            }
            fclose(f);
        }
    }
    for (int k = 0; k <= KMAX; k++) snam_num_clear(&x[k]);
    snam_num_clear(&ref);
}

static void teste3(void) {
    printf("\n== 3. Girar o ponto (1, 0) de 15° em 15°: a cada volta (24 passos) ele deveria voltar a (1, 0) ==\n");
    printf("   (distância até (1, 0) depois de n voltas)\n\n");
    static const long marcas[] = {1, 10, 100, 1000, 10000, 100000, 1000000};
    enum { NM = sizeof marcas / sizeof *marcas, NM_SNAM = 5 };
    double d[NT][NM];
    double tt[NT];
    for (int t = 0; t < NT; t++) {
        const double t0 = now_ns();
        tipos[t].gira(marcas, NM, d[t]);
        tt[t] = (now_ns() - t0) / (24.0 * (double)marcas[NM - 1]);
    }
    snam_num x, y, nx, a, b;
    snam_num *all[] = {&x, &y, &nx, &a, &b};
    for (int i = 0; i < 5; i++) snam_num_init(all[i]);
    CK(snam_num_set_si(&x, 1));
    snam_num_set_zero(&y);
    int volta[NM_SNAM];
    long v = 0;
    const double t0 = now_ns();
    for (int m = 0; m < NM_SNAM; m++) {
        for (; v < marcas[m]; v++)
            for (int k = 0; k < 24; k++) {
                CK(snam_num_mul(&a, &c15, &x));
                CK(snam_num_mul(&b, &s15, &y));
                CK(snam_num_sub(&nx, &a, &b));
                CK(snam_num_mul(&a, &s15, &x));
                CK(snam_num_mul(&b, &c15, &y));
                CK(snam_num_add(&y, &a, &b));
                snam_num_swap(&x, &nx);
            }
        volta[m] = snam_num_equal(&x, &one) && snam_num_is_zero(&y);
    }
    const double ts = (now_ns() - t0) / (24.0 * (double)marcas[NM_SNAM - 1]);
    printf("%10s", "voltas");
    for (int t = 0; t < NT; t++) printf(" %12s", tipos[t].nome);
    printf(" %12s\n", "SNAM");
    for (int m = 0; m < NM; m++) {
        printf("%10ld", marcas[m]);
        for (int t = 0; t < NT; t++) printf(" %12.1e", d[t][m]);
        if (m < NM_SNAM) printf(" %12s\n", volta[m] ? "0 (exato)" : "ERRO");
        else printf(" %12s\n", "(igual)");
    }
    printf("%10s", "ns/passo");
    for (int t = 0; t < NT; t++) printf(" %12.1f", tt[t]);
    printf(" %12.0f\n", ts);
    printf("SNAM rodou %ld voltas; o estado depois de cada volta é exatamente o inicial,\n"
           "então as voltas seguintes repetem o mesmo resultado.\n", marcas[NM_SNAM - 1]);
    for (int i = 0; i < 5; i++) snam_num_clear(all[i]);
}

static void teste4(void) {
    const long n = 1000000;
    printf("\n== 4. Colinearidade: três pontos (k, k·√2) da reta y = √2·x, k inteiro até ±1 milhão ==\n");
    printf("   (o determinante de orientação deveria dar 0 sempre; %ld trios)\n\n", n);
    printf("%-12s %16s %16s %16s\n", "", "diz alinhados", "diz horário", "diz anti-horário");
    for (int t = 0; t < NT; t++) {
        long c[3] = {0, 0, 0};
        tipos[t].colin(n, c);
        printf("%-12s %15.1f%% %15.1f%% %15.1f%%\n", tipos[t].nome, 100.0 * (double)c[1] / (double)n,
               100.0 * (double)c[0] / (double)n, 100.0 * (double)c[2] / (double)n);
    }
    uint64_t r = 777;
    long c[3] = {0, 0, 0};
    snam_num X[3], Y[3], d, e;
    for (int i = 0; i < 3; i++) { snam_num_init(&X[i]); snam_num_init(&Y[i]); }
    snam_num_init(&d);
    snam_num_init(&e);
    const double t0 = now_ns();
    for (long q = 0; q < n; q++) {
        for (int i = 0; i < 3; i++) {
            CK(snam_num_set_si(&X[i], rnd_in(&r, -1000000, 1000000)));
            CK(snam_num_mul(&Y[i], &X[i], &s2));
        }
        CK(snam_num_sub(&d, &X[1], &X[0]));
        CK(snam_num_sub(&e, &Y[2], &Y[0]));
        CK(snam_num_mul(&d, &d, &e));
        CK(snam_num_sub(&e, &Y[1], &Y[0]));
        CK(snam_num_sub(&X[1], &X[2], &X[0]));
        CK(snam_num_mul(&e, &e, &X[1]));
        CK(snam_num_sub(&d, &d, &e));
        int sg;
        CK(snam_num_sgn(&sg, &d));
        c[sg + 1]++;
    }
    const double ts = (now_ns() - t0) / (double)n;
    printf("%-12s %15.1f%% %15.1f%% %15.1f%%   [%.0f ns por teste]\n", "SNAM", 100.0 * (double)c[1] / (double)n,
           100.0 * (double)c[0] / (double)n, 100.0 * (double)c[2] / (double)n, ts);
    for (int i = 0; i < 3; i++) { snam_num_clear(&X[i]); snam_num_clear(&Y[i]); }
    snam_num_clear(&d);
    snam_num_clear(&e);
}

#define NG 4096
static int64_t g_in[2 * NG];
static double g_out[2 * NG], g_ref[2 * NG];
static float g_reff[2 * NG];

static int cmpd(const void *a, const void *b) {
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double mede(void (*f)(const int64_t *, double *, size_t)) {
    double t[7];
    for (int w = 0; w < 3; w++) f(g_in, g_out, NG);
    for (int r = 0; r < 7; r++) {
        const int reps = 20;
        const double t0 = now_ns();
        for (int q = 0; q < reps; q++) f(g_in, g_out, NG);
        t[r] = (now_ns() - t0) / ((double)reps * NG);
    }
    qsort(t, 7, sizeof *t, cmpd);
    return t[3];
}

static void rot_gerado(const int64_t *in, double *o, size_t n) { snam_alg_rot_n(in, o, n); }

static void confere(const char *nome, double ns, int is_float, const char *obs) {
    int hits = 0;
    int64_t maxu = 0;
    for (int k = 0; k < 2 * NG; k++) {
        if (is_float) {
            const float f = (float)g_out[k];
            hits += memcmp(&f, &g_reff[k], sizeof f) == 0;
            const int64_t u = llabs(ord((double)f) - ord((double)g_reff[k])) >> 29;
            if (u > maxu) maxu = u;
        } else {
            hits += memcmp(&g_out[k], &g_ref[k], sizeof(double)) == 0;
            const int64_t u = llabs(ord(g_out[k]) - ord(g_ref[k]));
            if (u > maxu) maxu = u;
        }
    }
    printf("%-26s %9.2f %10d/%d %10lld   %s\n", nome, ns, hits, 2 * NG, (long long)maxu, obs);
}

static void teste5(void) {
    printf("\n== 5. Girar 15° uma grade equilátera (pontos i + j·(1/2, √3/2), |i|, |j| até 2^20) ==\n");
    printf("   (acerto = resultado idêntico ao valor exato arredondado corretamente;\n"
           "    float é comparado com o arredondamento correto em float)\n\n");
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
        for (int q = 0; q < 2; q++) {
            CK(snam_num_to_double(&g_ref[2 * k + q], &vo[q]));
            CK(snam_num_to_float(&g_reff[2 * k + q], &vo[q]));
        }
    }
    printf("%-26s %9s %15s %10s\n", "", "ns/ponto", "acertos", "erro máx (ulps)");
    for (int t = 0; t < NT; t++) {
        const double ns = mede(tipos[t].grade);
        tipos[t].grade(g_in, g_out, NG);
        confere(tipos[t].nome, ns, t == 0, t == 0 ? "" : t == 1 ? "o padrão" : "mais bits, sem garantia");
    }
    const double ns = mede(rot_gerado);
    rot_gerado(g_in, g_out, NG);
    confere("SNAM (código gerado)", ns, 0, "exato, com garantia");
    /* a biblioteca, operação por operação */
    snam_num i, j, X, Y, a, b;
    snam_num *all[] = {&i, &j, &X, &Y, &a, &b};
    for (int q = 0; q < 6; q++) snam_num_init(all[q]);
    const double t0 = now_ns();
    for (int k = 0; k < NG; k++) {
        CK(snam_num_set_si(&i, g_in[2 * k]));
        CK(snam_num_set_si(&j, g_in[2 * k + 1]));
        CK(snam_num_mul(&a, &j, &meio));
        CK(snam_num_add(&X, &i, &a));
        CK(snam_num_mul(&Y, &j, &h));
        CK(snam_num_mul(&a, &c15, &X));
        CK(snam_num_mul(&b, &s15, &Y));
        CK(snam_num_sub(&a, &a, &b));
        CK(snam_num_to_double(&g_out[2 * k], &a));
        CK(snam_num_mul(&a, &s15, &X));
        CK(snam_num_mul(&b, &c15, &Y));
        CK(snam_num_add(&a, &a, &b));
        CK(snam_num_to_double(&g_out[2 * k + 1], &a));
    }
    const double nsb = (now_ns() - t0) / NG;
    confere("SNAM (biblioteca)", nsb, 0, "exato, com garantia");
    for (int q = 0; q < 6; q++) snam_num_clear(all[q]);
    for (int q = 0; q < 2; q++) { snam_num_clear(&vi[q]); snam_num_clear(&vo[q]); }
    snam_ir_clear(&ir);
}

int main(int argc, char **argv) {
    const char *csv = argc > 2 && strcmp(argv[1], "--csv") == 0 ? argv[2] : NULL;
    consts_init();
    printf("SNAM contra ponto flutuante IEEE 754 (o padrão do computador)\n");
    teste1();
    teste2(csv);
    teste3();
    teste4();
    teste5();
    snam_num *all[] = {&one, &two, &s2, &s3, &s5, &s6, &c2, &c15, &s15, &h, &meio, &phi};
    for (size_t i = 0; i < sizeof all / sizeof *all; i++) snam_num_clear(all[i]);
    snam_free_cache();
    return 0;
}
