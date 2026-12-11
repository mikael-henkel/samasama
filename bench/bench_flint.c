/*
 * SNAM contra o FLINT 3 (flintlib.org), a biblioteca de teoria dos números em
 * C usada pelo SageMath. Ela tem três jeitos exatos de fazer conta com raízes:
 *
 *   nf     elemento de um corpo de números que o usuário fixa antes, dando o
 *          polinômio de um elemento primitivo (x² − 2 para Q(√2),
 *          x⁴ − 10x² + 1 para Q(√2, √3)). É o caminho mais rápido, mas exige
 *          saber o corpo de antemão e não converte para double
 *   qqbar  número algébrico qualquer: polinômio mínimo + intervalo isolante
 *   ca     Calcium: reais e complexos exatos, também com π, e, log…
 *
 * O FLINT não tem conversão com arredondamento correto para double. Aqui ela
 * é feita com intervalos (arb), dobrando a precisão até as duas pontas
 * arredondarem para o mesmo double (laço de Ziv).
 *
 *   cmake -DCMAKE_PREFIX_PATH=<instalação do FLINT> …   e   ./bench_flint
 */
#define _POSIX_C_SOURCE 199309L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/qqbar.h>
#include <flint/ca.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>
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

static ca_ctx_t cx;

/* ------------------------------------------------------------------------ */
/* arredondamento correto para double a partir dos intervalos do FLINT      */

static int arb_to_d(double *out, const arb_t x) {
    arf_t lo, hi;
    arf_init(lo);
    arf_init(hi);
    arb_get_lbound_arf(lo, x, 128);
    arb_get_ubound_arf(hi, x, 128);
    const double a = arf_get_d(lo, ARF_RND_NEAR), b = arf_get_d(hi, ARF_RND_NEAR);
    arf_clear(lo);
    arf_clear(hi);
    if (a != b || signbit(a) != signbit(b)) return 0;
    *out = a;
    return 1;
}

static double qqbar_to_d(const qqbar_t x) {
    if (qqbar_is_zero(x)) return 0.0;
    arb_t a;
    arb_init(a);
    double d = NAN;
    for (slong p = 64; p < (WORD(1) << 24); p *= 2) {
        qqbar_get_arb(a, x, p);
        if (arb_to_d(&d, a)) break;
    }
    arb_clear(a);
    return d;
}

static double ca_to_d(const ca_t x) {
    if (ca_check_is_zero(x, cx) == T_TRUE) return 0.0;
    acb_t z;
    acb_init(z);
    double d = NAN;
    for (slong p = 64; p < (WORD(1) << 24); p *= 2) {
        ca_get_acb_accurate_parts(z, x, p, cx);
        if (arb_to_d(&d, acb_realref(z))) break;
    }
    acb_clear(z);
    return d;
}

/* ------------------------------------------------------------------------ */
/* 1. igualdades verdadeiras                                                */

static int ident_snam(void) {
    snam_num one, two, s2, s3, s6, c2, h, meio, phi, c15, s15, q4, a, b, t;
    snam_num *all[] = {&one, &two, &s2, &s3, &s6, &c2, &h, &meio, &phi, &c15, &s15, &q4, &a, &b, &t};
    const int na = (int)(sizeof all / sizeof *all);
    for (int i = 0; i < na; i++) snam_num_init(all[i]);
    int ok = 0;
    CK(snam_num_set_si(&one, 1));
    CK(snam_num_set_si(&two, 2));
    CK(snam_num_set_q(&a, 1, 10));
    CK(snam_num_set_q(&b, 2, 10));
    CK(snam_num_add(&t, &a, &b));
    CK(snam_num_set_q(&a, 3, 10));
    ok += snam_num_equal(&t, &a);
    CK(snam_num_set_sqrt2(&s2));
    CK(snam_num_mul(&t, &s2, &s2));
    ok += snam_num_equal(&t, &two);
    CK(snam_num_set_sqrt3(&s3));
    CK(snam_num_set_root_q(&s6, 6, 1, 2));
    CK(snam_num_mul(&t, &s2, &s3));
    ok += snam_num_equal(&t, &s6);
    CK(snam_num_add(&a, &s2, &one));
    CK(snam_num_sub(&b, &s2, &one));
    CK(snam_num_mul(&t, &a, &b));
    ok += snam_num_equal(&t, &one);
    CK(snam_num_set_root_q(&c2, 2, 1, 3));
    CK(snam_num_mul(&t, &c2, &c2));
    CK(snam_num_mul(&t, &t, &c2));
    ok += snam_num_equal(&t, &two);
    CK(snam_num_set_q(&meio, 1, 2));
    CK(snam_num_mul(&h, &s3, &meio));
    CK(snam_num_mul(&a, &meio, &meio));
    CK(snam_num_mul(&b, &h, &h));
    CK(snam_num_add(&t, &a, &b));
    ok += snam_num_equal(&t, &one);
    CK(snam_num_set_q(&q4, 1, 4));
    CK(snam_num_add(&c15, &s6, &s2));
    CK(snam_num_mul(&c15, &c15, &q4));
    CK(snam_num_sub(&s15, &s6, &s2));
    CK(snam_num_mul(&s15, &s15, &q4));
    CK(snam_num_mul(&a, &c15, &c15));
    CK(snam_num_mul(&b, &s15, &s15));
    CK(snam_num_add(&t, &a, &b));
    ok += snam_num_equal(&t, &one);
    CK(snam_num_set_root_q(&a, 8, 1, 2));
    CK(snam_num_mul(&b, &two, &s2));
    ok += snam_num_equal(&a, &b);
    CK(snam_num_set_root_q(&phi, 5, 1, 2));
    CK(snam_num_add(&phi, &phi, &one));
    CK(snam_num_mul(&phi, &phi, &meio));
    CK(snam_num_mul(&a, &phi, &phi));
    CK(snam_num_add(&b, &phi, &one));
    ok += snam_num_equal(&a, &b);
    CK(snam_num_sub(&a, &s2, &one));
    CK(snam_num_inv(&a, &a));
    CK(snam_num_add(&b, &s2, &one));
    ok += snam_num_equal(&a, &b);
    for (int i = 0; i < na; i++) snam_num_clear(all[i]);
    return ok;
}

static int ident_qqbar(void) {
    qqbar_t one, two, s2, s3, s6, c2, c15, s15, h, meio, phi, a, b, t;
    qqbar_struct *all[] = {one, two, s2, s3, s6, c2, c15, s15, h, meio, phi, a, b, t};
    const int na = (int)(sizeof all / sizeof *all);
    for (int i = 0; i < na; i++) qqbar_init(all[i]);
    fmpq_t q;
    fmpq_init(q);
    int ok = 0;
    qqbar_set_ui(one, 1);
    qqbar_set_ui(two, 2);
    fmpq_set_si(q, 1, 10);
    qqbar_set_fmpq(a, q);
    fmpq_set_si(q, 2, 10);
    qqbar_set_fmpq(b, q);
    qqbar_add(t, a, b);
    fmpq_set_si(q, 3, 10);
    qqbar_set_fmpq(a, q);
    ok += qqbar_equal(t, a);
    qqbar_sqrt_ui(s2, 2);
    qqbar_mul(t, s2, s2);
    ok += qqbar_equal(t, two);
    qqbar_sqrt_ui(s3, 3);
    qqbar_sqrt_ui(s6, 6);
    qqbar_mul(t, s2, s3);
    ok += qqbar_equal(t, s6);
    qqbar_add_si(a, s2, 1);
    qqbar_sub_si(b, s2, 1);
    qqbar_mul(t, a, b);
    ok += qqbar_equal(t, one);
    qqbar_root_ui(c2, two, 3);
    qqbar_mul(t, c2, c2);
    qqbar_mul(t, t, c2);
    ok += qqbar_equal(t, two);
    fmpq_set_si(q, 1, 2);
    qqbar_set_fmpq(meio, q);
    qqbar_mul(h, s3, meio);
    qqbar_mul(a, meio, meio);
    qqbar_mul(b, h, h);
    qqbar_add(t, a, b);
    ok += qqbar_equal(t, one);
    qqbar_cos_pi(c15, 1, 12);
    qqbar_sin_pi(s15, 1, 12);
    qqbar_mul(a, c15, c15);
    qqbar_mul(b, s15, s15);
    qqbar_add(t, a, b);
    ok += qqbar_equal(t, one);
    qqbar_sqrt_ui(a, 8);
    qqbar_mul_si(b, s2, 2);
    ok += qqbar_equal(a, b);
    qqbar_sqrt_ui(phi, 5);
    qqbar_add_si(phi, phi, 1);
    qqbar_mul(phi, phi, meio);
    qqbar_mul(a, phi, phi);
    qqbar_add_si(b, phi, 1);
    ok += qqbar_equal(a, b);
    qqbar_sub_si(a, s2, 1);
    qqbar_inv(a, a);
    qqbar_add_si(b, s2, 1);
    ok += qqbar_equal(a, b);
    fmpq_clear(q);
    for (int i = 0; i < na; i++) qqbar_clear(all[i]);
    return ok;
}

/* ca responde verdadeiro, falso ou "não sei" */
static void ident_ca(int *sim, int *naosei) {
    ca_t one, two, s2, s3, s6, c2, c15, s15, h, meio, phi, a, b, t;
    ca_struct *all[] = {one, two, s2, s3, s6, c2, c15, s15, h, meio, phi, a, b, t};
    const int na = (int)(sizeof all / sizeof *all);
    for (int i = 0; i < na; i++) ca_init(all[i], cx);
    fmpq_t q;
    fmpq_init(q);
    truth_t r[10];
    ca_set_ui(one, 1, cx);
    ca_set_ui(two, 2, cx);
    fmpq_set_si(q, 1, 10);
    ca_set_fmpq(a, q, cx);
    fmpq_set_si(q, 2, 10);
    ca_set_fmpq(b, q, cx);
    ca_add(t, a, b, cx);
    fmpq_set_si(q, 3, 10);
    ca_set_fmpq(a, q, cx);
    r[0] = ca_check_equal(t, a, cx);
    ca_sqrt_ui(s2, 2, cx);
    ca_mul(t, s2, s2, cx);
    r[1] = ca_check_equal(t, two, cx);
    ca_sqrt_ui(s3, 3, cx);
    ca_sqrt_ui(s6, 6, cx);
    ca_mul(t, s2, s3, cx);
    r[2] = ca_check_equal(t, s6, cx);
    ca_add_si(a, s2, 1, cx);
    ca_sub_si(b, s2, 1, cx);
    ca_mul(t, a, b, cx);
    r[3] = ca_check_equal(t, one, cx);
    fmpq_set_si(q, 1, 3);
    ca_pow_fmpq(c2, two, q, cx);
    ca_mul(t, c2, c2, cx);
    ca_mul(t, t, c2, cx);
    r[4] = ca_check_equal(t, two, cx);
    fmpq_set_si(q, 1, 2);
    ca_set_fmpq(meio, q, cx);
    ca_mul(h, s3, meio, cx);
    ca_mul(a, meio, meio, cx);
    ca_mul(b, h, h, cx);
    ca_add(t, a, b, cx);
    r[5] = ca_check_equal(t, one, cx);
    ca_pi(t, cx);
    ca_div_ui(t, t, 12, cx);
    ca_cos(c15, t, cx);
    ca_sin(s15, t, cx);
    ca_mul(a, c15, c15, cx);
    ca_mul(b, s15, s15, cx);
    ca_add(t, a, b, cx);
    r[6] = ca_check_equal(t, one, cx);
    ca_sqrt_ui(a, 8, cx);
    ca_mul_si(b, s2, 2, cx);
    r[7] = ca_check_equal(a, b, cx);
    ca_sqrt_ui(phi, 5, cx);
    ca_add_si(phi, phi, 1, cx);
    ca_mul(phi, phi, meio, cx);
    ca_mul(a, phi, phi, cx);
    ca_add_si(b, phi, 1, cx);
    r[8] = ca_check_equal(a, b, cx);
    ca_sub_si(a, s2, 1, cx);
    ca_inv(a, a, cx);
    ca_add_si(b, s2, 1, cx);
    r[9] = ca_check_equal(a, b, cx);
    *sim = *naosei = 0;
    for (int i = 0; i < 10; i++) {
        *sim += r[i] == T_TRUE;
        *naosei += r[i] == T_UNKNOWN;
    }
    fmpq_clear(q);
    for (int i = 0; i < na; i++) ca_clear(all[i], cx);
}

/* ------------------------------------------------------------------------ */
/* (a + b√2)(a − b√2) = a² − 2b², a e b sorteados de 1 a 1000               */

static long aleat_snam(long n) {
    uint64_t r = 12345;
    long f = 0;
    snam_num s2, a, b, bs, p, m, t, u;
    snam_num *all[] = {&s2, &a, &b, &bs, &p, &m, &t, &u};
    for (int i = 0; i < 8; i++) snam_num_init(all[i]);
    CK(snam_num_set_sqrt2(&s2));
    for (long q = 0; q < n; q++) {
        const long ai = rnd_in(&r, 1, 1000), bi = rnd_in(&r, 1, 1000);
        CK(snam_num_set_si(&a, ai));
        CK(snam_num_set_si(&b, bi));
        CK(snam_num_mul(&bs, &b, &s2));
        CK(snam_num_add(&p, &a, &bs));
        CK(snam_num_sub(&m, &a, &bs));
        CK(snam_num_mul(&t, &p, &m));
        CK(snam_num_set_si(&u, ai * ai - 2 * bi * bi));
        f += !snam_num_equal(&t, &u);
    }
    for (int i = 0; i < 8; i++) snam_num_clear(all[i]);
    return f;
}

static long aleat_qqbar(long n) {
    uint64_t r = 12345;
    long f = 0;
    qqbar_t s2, a, b, bs, p, m, t, u;
    qqbar_struct *all[] = {s2, a, b, bs, p, m, t, u};
    for (int i = 0; i < 8; i++) qqbar_init(all[i]);
    qqbar_sqrt_ui(s2, 2);
    for (long q = 0; q < n; q++) {
        const long ai = rnd_in(&r, 1, 1000), bi = rnd_in(&r, 1, 1000);
        qqbar_set_si(a, ai);
        qqbar_set_si(b, bi);
        qqbar_mul(bs, b, s2);
        qqbar_add(p, a, bs);
        qqbar_sub(m, a, bs);
        qqbar_mul(t, p, m);
        qqbar_set_si(u, ai * ai - 2 * bi * bi);
        f += !qqbar_equal(t, u);
    }
    for (int i = 0; i < 8; i++) qqbar_clear(all[i]);
    return f;
}

static long aleat_ca(long n) {
    uint64_t r = 12345;
    long f = 0;
    ca_t s2, a, b, bs, p, m, t, u;
    ca_struct *all[] = {s2, a, b, bs, p, m, t, u};
    for (int i = 0; i < 8; i++) ca_init(all[i], cx);
    ca_sqrt_ui(s2, 2, cx);
    for (long q = 0; q < n; q++) {
        const long ai = rnd_in(&r, 1, 1000), bi = rnd_in(&r, 1, 1000);
        ca_set_si(a, ai, cx);
        ca_set_si(b, bi, cx);
        ca_mul(bs, b, s2, cx);
        ca_add(p, a, bs, cx);
        ca_sub(m, a, bs, cx);
        ca_mul(t, p, m, cx);
        ca_set_si(u, ai * ai - 2 * bi * bi, cx);
        f += ca_check_equal(t, u, cx) != T_TRUE;
    }
    for (int i = 0; i < 8; i++) ca_clear(all[i], cx);
    return f;
}

static nf_t q2;   /* Q(√2) */
static nf_t q23;  /* Q(√2, √3) = Q(α), α = √2 + √3 */

static long aleat_nf(long n) {
    uint64_t r = 12345;
    long f = 0;
    nf_elem_t s2, a, b, bs, p, m, t, u;
    nf_elem_struct *all[] = {s2, a, b, bs, p, m, t, u};
    for (int i = 0; i < 8; i++) nf_elem_init(all[i], q2);
    nf_elem_gen(s2, q2);
    for (long q = 0; q < n; q++) {
        const long ai = rnd_in(&r, 1, 1000), bi = rnd_in(&r, 1, 1000);
        nf_elem_set_si(a, ai, q2);
        nf_elem_scalar_mul_si(bs, s2, bi, q2);
        nf_elem_add(p, a, bs, q2);
        nf_elem_sub(m, a, bs, q2);
        nf_elem_mul(t, p, m, q2);
        nf_elem_set_si(u, ai * ai - 2 * bi * bi, q2);
        f += !nf_elem_equal(t, u, q2);
    }
    for (int i = 0; i < 8; i++) nf_elem_clear(all[i], q2);
    (void)b;
    return f;
}

/* ------------------------------------------------------------------------ */
/* 2. recorrência x(k+1) = x(k−1) − 2·x(k): K passos, x(K) em double e     */
/*    conferido com (√2 − 1)^K calculado direto                             */

typedef struct { double ns, d; int confere; } rec_res;

static rec_res rec_snam(int K) {
    rec_res o;
    snam_num a, b, c, x1, ref;
    snam_num *all[] = {&a, &b, &c, &x1, &ref};
    for (int i = 0; i < 5; i++) snam_num_init(all[i]);
    const double t0 = now_ns();
    CK(snam_num_set_si(&a, 1));
    CK(snam_num_set_sqrt2(&b));
    CK(snam_num_sub(&b, &b, &a));
    CK(snam_num_copy(&x1, &b));
    for (int k = 1; k < K; k++) {
        CK(snam_num_add(&c, &b, &b));
        CK(snam_num_sub(&c, &a, &c));
        snam_num_swap(&a, &b);
        snam_num_swap(&b, &c);
    }
    CK(snam_num_to_double(&o.d, &b));
    o.ns = now_ns() - t0;
    CK(snam_num_pow_si(&ref, &x1, K));
    o.confere = snam_num_equal(&ref, &b);
    for (int i = 0; i < 5; i++) snam_num_clear(all[i]);
    return o;
}

static rec_res rec_qqbar(int K) {
    rec_res o;
    qqbar_t a, b, c, x1, ref;
    qqbar_struct *all[] = {a, b, c, x1, ref};
    for (int i = 0; i < 5; i++) qqbar_init(all[i]);
    const double t0 = now_ns();
    qqbar_set_ui(a, 1);
    qqbar_sqrt_ui(b, 2);
    qqbar_sub_si(b, b, 1);
    qqbar_set(x1, b);
    for (int k = 1; k < K; k++) {
        qqbar_add(c, b, b);
        qqbar_sub(c, a, c);
        qqbar_swap(a, b);
        qqbar_swap(b, c);
    }
    o.d = qqbar_to_d(b);
    o.ns = now_ns() - t0;
    qqbar_pow_ui(ref, x1, (ulong)K);
    o.confere = qqbar_equal(ref, b);
    for (int i = 0; i < 5; i++) qqbar_clear(all[i]);
    return o;
}

static rec_res rec_ca(int K) {
    rec_res o;
    ca_t a, b, c, x1, ref;
    ca_struct *all[] = {a, b, c, x1, ref};
    for (int i = 0; i < 5; i++) ca_init(all[i], cx);
    const double t0 = now_ns();
    ca_set_ui(a, 1, cx);
    ca_sqrt_ui(b, 2, cx);
    ca_sub_si(b, b, 1, cx);
    ca_set(x1, b, cx);
    for (int k = 1; k < K; k++) {
        ca_add(c, b, b, cx);
        ca_sub(c, a, c, cx);
        ca_swap(a, b, cx);
        ca_swap(b, c, cx);
    }
    o.d = ca_to_d(b);
    o.ns = now_ns() - t0;
    ca_pow_ui(ref, x1, (ulong)K, cx);
    o.confere = ca_check_equal(ref, b, cx) == T_TRUE;
    for (int i = 0; i < 5; i++) ca_clear(all[i], cx);
    return o;
}

static rec_res rec_nf(int K) {
    rec_res o;
    nf_elem_t a, b, c, x1, ref;
    nf_elem_struct *all[] = {a, b, c, x1, ref};
    for (int i = 0; i < 5; i++) nf_elem_init(all[i], q2);
    const double t0 = now_ns();
    nf_elem_set_si(a, 1, q2);
    nf_elem_gen(b, q2);
    nf_elem_add_si(b, b, -1, q2);
    nf_elem_set(x1, b, q2);
    for (int k = 1; k < K; k++) {
        nf_elem_add(c, b, b, q2);
        nf_elem_sub(c, a, c, q2);
        nf_elem_swap(a, b, q2);
        nf_elem_swap(b, c, q2);
    }
    o.ns = now_ns() - t0;
    o.d = NAN; /* nf não sabe o valor real: só os coeficientes */
    nf_elem_pow(ref, x1, (ulong)K, q2);
    o.confere = nf_elem_equal(ref, b, q2);
    for (int i = 0; i < 5; i++) nf_elem_clear(all[i], q2);
    return o;
}

/* ------------------------------------------------------------------------ */
/* cancelamento extremo: (√2 − 1)^30000 · 2^38146 para double               */

static double extremo_snam(double *d) {
    const long k = 30000, m = 38146;
    snam_num x, t;
    snam_num_init(&x);
    snam_num_init(&t);
    const double t0 = now_ns();
    CK(snam_num_set_sqrt2(&x));
    CK(snam_num_set_si(&t, 1));
    CK(snam_num_sub(&x, &x, &t));
    CK(snam_num_pow_si(&x, &x, k));
    CK(snam_num_set_si(&t, 2));
    CK(snam_num_pow_si(&t, &t, m));
    CK(snam_num_mul(&x, &x, &t));
    CK(snam_num_to_double(d, &x));
    const double ns = now_ns() - t0;
    snam_num_clear(&x);
    snam_num_clear(&t);
    return ns;
}

static double extremo_qqbar(double *d) {
    qqbar_t x;
    qqbar_init(x);
    const double t0 = now_ns();
    qqbar_sqrt_ui(x, 2);
    qqbar_sub_si(x, x, 1);
    qqbar_pow_ui(x, x, 30000);
    qqbar_mul_2exp_si(x, x, 38146);
    *d = qqbar_to_d(x);
    const double ns = now_ns() - t0;
    qqbar_clear(x);
    return ns;
}

static double extremo_ca(double *d) {
    ca_t x, t;
    ca_init(x, cx);
    ca_init(t, cx);
    fmpz_t z;
    fmpz_init(z);
    const double t0 = now_ns();
    ca_sqrt_ui(x, 2, cx);
    ca_sub_si(x, x, 1, cx);
    ca_pow_ui(x, x, 30000, cx);
    fmpz_one(z);
    fmpz_mul_2exp(z, z, 38146);
    ca_mul_fmpz(x, x, z, cx);
    *d = ca_to_d(x);
    const double ns = now_ns() - t0;
    fmpz_clear(z);
    ca_clear(x, cx);
    ca_clear(t, cx);
    return ns;
}

/* ------------------------------------------------------------------------ */
/* 3. girar (1, 0) de 15° por V voltas: volta exatamente ao início?         */

typedef struct { double ns_passo; int volta; } gira_res;

static gira_res gira_snam(int V) {
    gira_res o = {0, 1};
    snam_num c, s, q4, s2, s6, x, y, nx, a, b;
    snam_num *all[] = {&c, &s, &q4, &s2, &s6, &x, &y, &nx, &a, &b};
    for (int i = 0; i < 10; i++) snam_num_init(all[i]);
    CK(snam_num_set_sqrt2(&s2));
    CK(snam_num_set_root_q(&s6, 6, 1, 2));
    CK(snam_num_set_q(&q4, 1, 4));
    CK(snam_num_add(&c, &s6, &s2));
    CK(snam_num_mul(&c, &c, &q4));
    CK(snam_num_sub(&s, &s6, &s2));
    CK(snam_num_mul(&s, &s, &q4));
    CK(snam_num_set_si(&x, 1));
    snam_num_set_zero(&y);
    CK(snam_num_set_si(&q4, 1));
    const double t0 = now_ns();
    for (int v = 0; v < V; v++) {
        for (int k = 0; k < 24; k++) {
            CK(snam_num_mul(&a, &c, &x));
            CK(snam_num_mul(&b, &s, &y));
            CK(snam_num_sub(&nx, &a, &b));
            CK(snam_num_mul(&a, &s, &x));
            CK(snam_num_mul(&b, &c, &y));
            CK(snam_num_add(&y, &a, &b));
            snam_num_swap(&x, &nx);
        }
        o.volta &= snam_num_equal(&x, &q4) && snam_num_is_zero(&y);
    }
    o.ns_passo = (now_ns() - t0) / (24.0 * V);
    for (int i = 0; i < 10; i++) snam_num_clear(all[i]);
    return o;
}

static gira_res gira_qqbar(int V) {
    gira_res o = {0, 1};
    qqbar_t c, s, x, y, nx, a, b;
    qqbar_struct *all[] = {c, s, x, y, nx, a, b};
    for (int i = 0; i < 7; i++) qqbar_init(all[i]);
    qqbar_cos_pi(c, 1, 12);
    qqbar_sin_pi(s, 1, 12);
    qqbar_set_ui(x, 1);
    qqbar_set_ui(y, 0);
    const double t0 = now_ns();
    for (int v = 0; v < V; v++) {
        for (int k = 0; k < 24; k++) {
            qqbar_mul(a, c, x);
            qqbar_mul(b, s, y);
            qqbar_sub(nx, a, b);
            qqbar_mul(a, s, x);
            qqbar_mul(b, c, y);
            qqbar_add(y, a, b);
            qqbar_swap(x, nx);
        }
        o.volta &= qqbar_is_one(x) && qqbar_is_zero(y);
    }
    o.ns_passo = (now_ns() - t0) / (24.0 * V);
    for (int i = 0; i < 7; i++) qqbar_clear(all[i]);
    return o;
}

static gira_res gira_ca(int V) {
    gira_res o = {0, 1};
    ca_t c, s, x, y, nx, a, b;
    ca_struct *all[] = {c, s, x, y, nx, a, b};
    for (int i = 0; i < 7; i++) ca_init(all[i], cx);
    ca_pi(a, cx);
    ca_div_ui(a, a, 12, cx);
    ca_cos(c, a, cx);
    ca_sin(s, a, cx);
    ca_set_ui(x, 1, cx);
    ca_set_ui(y, 0, cx);
    const double t0 = now_ns();
    for (int v = 0; v < V; v++) {
        for (int k = 0; k < 24; k++) {
            ca_mul(a, c, x, cx);
            ca_mul(b, s, y, cx);
            ca_sub(nx, a, b, cx);
            ca_mul(a, s, x, cx);
            ca_mul(b, c, y, cx);
            ca_add(y, a, b, cx);
            ca_swap(x, nx, cx);
        }
        o.volta &= ca_check_is_one(x, cx) == T_TRUE && ca_check_is_zero(y, cx) == T_TRUE;
    }
    o.ns_passo = (now_ns() - t0) / (24.0 * V);
    for (int i = 0; i < 7; i++) ca_clear(all[i], cx);
    return o;
}

/* cos 15° = (α³ + α² − 9α − 5)/8 e sen 15° = (−α³ + α² + 9α − 5)/8 em Q(α) */
static void nf_c15_s15(nf_elem_t c, nf_elem_t s) {
    fmpq_poly_t p;
    fmpq_poly_init(p);
    static const slong cc[4] = {-5, -9, 1, 1}, sc[4] = {-5, 9, 1, -1};
    for (int i = 0; i < 4; i++) fmpq_poly_set_coeff_si(p, i, cc[i]);
    fmpq_poly_scalar_div_si(p, p, 8);
    nf_elem_set_fmpq_poly(c, p, q23);
    for (int i = 0; i < 4; i++) fmpq_poly_set_coeff_si(p, i, sc[i]);
    fmpq_poly_scalar_div_si(p, p, 8);
    nf_elem_set_fmpq_poly(s, p, q23);
    fmpq_poly_clear(p);
}

static gira_res gira_nf(int V) {
    gira_res o = {0, 1};
    nf_elem_t c, s, x, y, nx, a, b;
    nf_elem_struct *all[] = {c, s, x, y, nx, a, b};
    for (int i = 0; i < 7; i++) nf_elem_init(all[i], q23);
    nf_c15_s15(c, s);
    nf_elem_set_si(x, 1, q23);
    nf_elem_set_si(y, 0, q23);
    const double t0 = now_ns();
    for (int v = 0; v < V; v++) {
        for (int k = 0; k < 24; k++) {
            nf_elem_mul(a, c, x, q23);
            nf_elem_mul(b, s, y, q23);
            nf_elem_sub(nx, a, b, q23);
            nf_elem_mul(a, s, x, q23);
            nf_elem_mul(b, c, y, q23);
            nf_elem_add(y, a, b, q23);
            nf_elem_swap(x, nx, q23);
        }
        o.volta &= nf_elem_is_one(x, q23) && nf_elem_is_zero(y, q23);
    }
    o.ns_passo = (now_ns() - t0) / (24.0 * V);
    for (int i = 0; i < 7; i++) nf_elem_clear(all[i], q23);
    return o;
}

/* ------------------------------------------------------------------------ */
/* 4. colinearidade de (k, k·√2), k até ±1 milhão                           */

typedef struct { double ns, alinhados; } colin_res;

static colin_res colin_snam(long n) {
    uint64_t r = 777;
    long z = 0;
    snam_num s2, X[3], Y[3], d, e;
    snam_num_init(&s2);
    snam_num_init(&d);
    snam_num_init(&e);
    for (int i = 0; i < 3; i++) { snam_num_init(&X[i]); snam_num_init(&Y[i]); }
    CK(snam_num_set_sqrt2(&s2));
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
        z += snam_num_is_zero(&d) != 0;
    }
    colin_res o = {(now_ns() - t0) / (double)n, 100.0 * (double)z / (double)n};
    snam_num_clear(&s2);
    snam_num_clear(&d);
    snam_num_clear(&e);
    for (int i = 0; i < 3; i++) { snam_num_clear(&X[i]); snam_num_clear(&Y[i]); }
    return o;
}

static colin_res colin_qqbar(long n) {
    uint64_t r = 777;
    long z = 0;
    qqbar_t s2, X[3], Y[3], d, e;
    qqbar_init(s2);
    qqbar_init(d);
    qqbar_init(e);
    for (int i = 0; i < 3; i++) { qqbar_init(X[i]); qqbar_init(Y[i]); }
    qqbar_sqrt_ui(s2, 2);
    const double t0 = now_ns();
    for (long q = 0; q < n; q++) {
        for (int i = 0; i < 3; i++) {
            qqbar_set_si(X[i], rnd_in(&r, -1000000, 1000000));
            qqbar_mul(Y[i], X[i], s2);
        }
        qqbar_sub(d, X[1], X[0]);
        qqbar_sub(e, Y[2], Y[0]);
        qqbar_mul(d, d, e);
        qqbar_sub(e, Y[1], Y[0]);
        qqbar_sub(X[1], X[2], X[0]);
        qqbar_mul(e, e, X[1]);
        qqbar_sub(d, d, e);
        z += qqbar_is_zero(d) != 0;
    }
    colin_res o = {(now_ns() - t0) / (double)n, 100.0 * (double)z / (double)n};
    qqbar_clear(s2);
    qqbar_clear(d);
    qqbar_clear(e);
    for (int i = 0; i < 3; i++) { qqbar_clear(X[i]); qqbar_clear(Y[i]); }
    return o;
}

static colin_res colin_ca(long n) {
    uint64_t r = 777;
    long z = 0;
    ca_t s2, X[3], Y[3], d, e;
    ca_init(s2, cx);
    ca_init(d, cx);
    ca_init(e, cx);
    for (int i = 0; i < 3; i++) { ca_init(X[i], cx); ca_init(Y[i], cx); }
    ca_sqrt_ui(s2, 2, cx);
    const double t0 = now_ns();
    for (long q = 0; q < n; q++) {
        for (int i = 0; i < 3; i++) {
            ca_set_si(X[i], rnd_in(&r, -1000000, 1000000), cx);
            ca_mul(Y[i], X[i], s2, cx);
        }
        ca_sub(d, X[1], X[0], cx);
        ca_sub(e, Y[2], Y[0], cx);
        ca_mul(d, d, e, cx);
        ca_sub(e, Y[1], Y[0], cx);
        ca_sub(X[1], X[2], X[0], cx);
        ca_mul(e, e, X[1], cx);
        ca_sub(d, d, e, cx);
        z += ca_check_is_zero(d, cx) == T_TRUE;
    }
    colin_res o = {(now_ns() - t0) / (double)n, 100.0 * (double)z / (double)n};
    ca_clear(s2, cx);
    ca_clear(d, cx);
    ca_clear(e, cx);
    for (int i = 0; i < 3; i++) { ca_clear(X[i], cx); ca_clear(Y[i], cx); }
    return o;
}

static colin_res colin_nf(long n) {
    uint64_t r = 777;
    long z = 0;
    nf_elem_t s2, X[3], Y[3], d, e;
    nf_elem_init(s2, q2);
    nf_elem_init(d, q2);
    nf_elem_init(e, q2);
    for (int i = 0; i < 3; i++) { nf_elem_init(X[i], q2); nf_elem_init(Y[i], q2); }
    nf_elem_gen(s2, q2);
    const double t0 = now_ns();
    for (long q = 0; q < n; q++) {
        for (int i = 0; i < 3; i++) {
            const slong k = rnd_in(&r, -1000000, 1000000);
            nf_elem_set_si(X[i], k, q2);
            nf_elem_scalar_mul_si(Y[i], s2, k, q2);
        }
        nf_elem_sub(d, X[1], X[0], q2);
        nf_elem_sub(e, Y[2], Y[0], q2);
        nf_elem_mul(d, d, e, q2);
        nf_elem_sub(e, Y[1], Y[0], q2);
        nf_elem_sub(X[1], X[2], X[0], q2);
        nf_elem_mul(e, e, X[1], q2);
        nf_elem_sub(d, d, e, q2);
        z += nf_elem_is_zero(d, q2) != 0;
    }
    colin_res o = {(now_ns() - t0) / (double)n, 100.0 * (double)z / (double)n};
    nf_elem_clear(s2, q2);
    nf_elem_clear(d, q2);
    nf_elem_clear(e, q2);
    for (int i = 0; i < 3; i++) { nf_elem_clear(X[i], q2); nf_elem_clear(Y[i], q2); }
    return o;
}

/* ------------------------------------------------------------------------ */
/* 5. grade girada 15° (mesmas entradas de bench_padrao), saída em double  */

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

static int grade_hits(int n) {
    int h = 0;
    for (int k = 0; k < 2 * n; k++) h += memcmp(&g_out[k], &g_ref[k], sizeof(double)) == 0;
    return h;
}

static double grade_snam_lib(int n) {
    snam_num c, s, h, meio, q4, s2, s6, i, j, X, Y, a, b;
    snam_num *all[] = {&c, &s, &h, &meio, &q4, &s2, &s6, &i, &j, &X, &Y, &a, &b};
    for (int q = 0; q < 13; q++) snam_num_init(all[q]);
    CK(snam_num_set_sqrt2(&s2));
    CK(snam_num_set_root_q(&s6, 6, 1, 2));
    CK(snam_num_set_q(&q4, 1, 4));
    CK(snam_num_add(&c, &s6, &s2));
    CK(snam_num_mul(&c, &c, &q4));
    CK(snam_num_sub(&s, &s6, &s2));
    CK(snam_num_mul(&s, &s, &q4));
    CK(snam_num_set_q(&meio, 1, 2));
    CK(snam_num_set_sqrt3(&h));
    CK(snam_num_mul(&h, &h, &meio));
    const double t0 = now_ns();
    for (int k = 0; k < n; k++) {
        CK(snam_num_set_si(&i, g_in[2 * k]));
        CK(snam_num_set_si(&j, g_in[2 * k + 1]));
        CK(snam_num_mul(&a, &j, &meio));
        CK(snam_num_add(&X, &i, &a));
        CK(snam_num_mul(&Y, &j, &h));
        CK(snam_num_mul(&a, &c, &X));
        CK(snam_num_mul(&b, &s, &Y));
        CK(snam_num_sub(&a, &a, &b));
        CK(snam_num_to_double(&g_out[2 * k], &a));
        CK(snam_num_mul(&a, &s, &X));
        CK(snam_num_mul(&b, &c, &Y));
        CK(snam_num_add(&a, &a, &b));
        CK(snam_num_to_double(&g_out[2 * k + 1], &a));
    }
    const double ns = (now_ns() - t0) / n;
    for (int q = 0; q < 13; q++) snam_num_clear(all[q]);
    return ns;
}

static double grade_qqbar(int n) {
    qqbar_t c, s, h, meio, i, j, X, Y, a, b;
    qqbar_struct *all[] = {c, s, h, meio, i, j, X, Y, a, b};
    for (int q = 0; q < 10; q++) qqbar_init(all[q]);
    fmpq_t q2r;
    fmpq_init(q2r);
    fmpq_set_si(q2r, 1, 2);
    qqbar_set_fmpq(meio, q2r);
    qqbar_cos_pi(c, 1, 12);
    qqbar_sin_pi(s, 1, 12);
    qqbar_sqrt_ui(h, 3);
    qqbar_mul(h, h, meio);
    const double t0 = now_ns();
    for (int k = 0; k < n; k++) {
        qqbar_set_si(i, g_in[2 * k]);
        qqbar_set_si(j, g_in[2 * k + 1]);
        qqbar_mul(a, j, meio);
        qqbar_add(X, i, a);
        qqbar_mul(Y, j, h);
        qqbar_mul(a, c, X);
        qqbar_mul(b, s, Y);
        qqbar_sub(a, a, b);
        g_out[2 * k] = qqbar_to_d(a);
        qqbar_mul(a, s, X);
        qqbar_mul(b, c, Y);
        qqbar_add(a, a, b);
        g_out[2 * k + 1] = qqbar_to_d(a);
    }
    const double ns = (now_ns() - t0) / n;
    fmpq_clear(q2r);
    for (int q = 0; q < 10; q++) qqbar_clear(all[q]);
    return ns;
}

static double grade_ca(int n) {
    ca_t c, s, h, meio, i, j, X, Y, a, b;
    ca_struct *all[] = {c, s, h, meio, i, j, X, Y, a, b};
    for (int q = 0; q < 10; q++) ca_init(all[q], cx);
    fmpq_t q2r;
    fmpq_init(q2r);
    fmpq_set_si(q2r, 1, 2);
    ca_set_fmpq(meio, q2r, cx);
    ca_pi(a, cx);
    ca_div_ui(a, a, 12, cx);
    ca_cos(c, a, cx);
    ca_sin(s, a, cx);
    ca_sqrt_ui(h, 3, cx);
    ca_mul(h, h, meio, cx);
    const double t0 = now_ns();
    for (int k = 0; k < n; k++) {
        ca_set_si(i, g_in[2 * k], cx);
        ca_set_si(j, g_in[2 * k + 1], cx);
        ca_mul(a, j, meio, cx);
        ca_add(X, i, a, cx);
        ca_mul(Y, j, h, cx);
        ca_mul(a, c, X, cx);
        ca_mul(b, s, Y, cx);
        ca_sub(a, a, b, cx);
        g_out[2 * k] = ca_to_d(a);
        ca_mul(a, s, X, cx);
        ca_mul(b, c, Y, cx);
        ca_add(a, a, b, cx);
        g_out[2 * k + 1] = ca_to_d(a);
    }
    const double ns = (now_ns() - t0) / n;
    fmpq_clear(q2r);
    for (int q = 0; q < 10; q++) ca_clear(all[q], cx);
    return ns;
}

/* ------------------------------------------------------------------------ */

static void fmt_t(char *b, size_t n, double ns) {
    if (ns < 1e3) snprintf(b, n, "%.0f ns", ns);
    else if (ns < 1e6) snprintf(b, n, "%.1f µs", ns / 1e3);
    else if (ns < 1e9) snprintf(b, n, "%.1f ms", ns / 1e6);
    else snprintf(b, n, "%.2f s", ns / 1e9);
}

/* imprime uma linha com 4 colunas (SNAM, nf, qqbar, ca) */
static void linha(const char *nome, const char *const v[4]) {
    int vis = 0;
    for (const char *p = nome; *p; p++) vis += ((unsigned char)*p & 0xC0) != 0x80;
    printf("%s%*s", nome, 40 - vis, "");
    for (int i = 0; i < 4; i++) {
        int w = 0;
        for (const char *p = v[i]; *p; p++) w += ((unsigned char)*p & 0xC0) != 0x80;
        printf(" %*s%s", 16 - w, "", v[i]);
    }
    printf("\n");
}

/* 6. Custo de cada conta, com números crescendo: x = (√2−1)^k, y = (√2+1)^k
 * (k·1,27 bits por coordenada). Mostra onde cada sistema ganha. */
static void custo_por_conta(void) {
    static const long ks[] = {20, 800, 8000, 30000};
    printf("\n6. custo por conta, x = (√2−1)^k e y = (√2+1)^k (ns)\n");
    printf("   %6s %6s | %8s %8s %8s | %8s %8s %8s | %8s %8s | %9s %9s\n", "k", "bits", "+ SNAM", "+ nf",
           "+ ca", "× SNAM", "× nf", "× ca", "x² SNAM", "x² nf", "dbl SNAM", "dbl ca");
    for (size_t q = 0; q < sizeof ks / sizeof *ks; q++) {
        const long k = ks[q];
        snam_num x, y, r, one;
        snam_num_init(&x); snam_num_init(&y); snam_num_init(&r); snam_num_init(&one);
        snam_num_set_sqrt2(&x);
        snam_num_set_si(&one, 1);
        snam_num_add(&y, &x, &one);
        snam_num_sub(&x, &x, &one);
        snam_num_pow_si(&x, &x, k);
        snam_num_pow_si(&y, &y, k);
        nf_elem_t a, b, c;
        nf_elem_init(a, q2); nf_elem_init(b, q2); nf_elem_init(c, q2);
        nf_elem_gen(a, q2);
        nf_elem_add_si(b, a, 1, q2);
        nf_elem_add_si(a, a, -1, q2);
        nf_elem_pow(a, a, (ulong)k, q2);
        nf_elem_pow(b, b, (ulong)k, q2);
        ca_t c1, c2, c3;
        ca_init(c1, cx); ca_init(c2, cx); ca_init(c3, cx);
        ca_sqrt_ui(c1, 2, cx);
        ca_add_si(c2, c1, 1, cx);
        ca_sub_si(c1, c1, 1, cx);
        ca_pow_ui(c1, c1, (ulong)k, cx);
        ca_pow_ui(c2, c2, (ulong)k, cx);
        const int R = k < 1000 ? 20000 : k < 10000 ? 2000 : 300;
        double t[10], t0;
#define MEDE(i, expr) do { t0 = now_ns(); for (int it = 0; it < R; it++) { expr; } t[i] = (now_ns() - t0) / R; } while (0)
        MEDE(0, snam_num_add(&r, &x, &y));
        MEDE(1, nf_elem_add(c, a, b, q2));
        MEDE(2, ca_add(c3, c1, c2, cx));
        MEDE(3, snam_num_mul(&r, &x, &y));
        MEDE(4, nf_elem_mul(c, a, b, q2));
        MEDE(5, ca_mul(c3, c1, c2, cx));
        MEDE(6, snam_num_mul(&r, &x, &x));
        MEDE(7, nf_elem_mul(c, a, a, q2));
        double d = 0;
        const int Rd = k < 1000 ? 2000 : k < 10000 ? 100 : 20;
        t0 = now_ns();
        for (int it = 0; it < Rd; it++) snam_num_to_double(&d, &x);
        t[8] = (now_ns() - t0) / Rd;
        t0 = now_ns();
        for (int it = 0; it < Rd; it++) (void)ca_to_d(c1);
        t[9] = (now_ns() - t0) / Rd;
#undef MEDE
        printf("   %6ld %6ld | %8.0f %8.0f %8.0f | %8.0f %8.0f %8.0f | %8.0f %8.0f | %9.0f %9.0f\n", k,
               (long)((double)k * 1.27), t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7], t[8], t[9]);
        ca_clear(c1, cx); ca_clear(c2, cx); ca_clear(c3, cx);
        nf_elem_clear(a, q2); nf_elem_clear(b, q2); nf_elem_clear(c, q2);
        snam_num_clear(&x); snam_num_clear(&y); snam_num_clear(&r); snam_num_clear(&one);
    }
    printf("   (o ca guarda potências grandes como símbolo; por isso × e dbl ficam baratos nele,\n"
           "    ao custo de às vezes não saber dizer se dois números são iguais)\n");
}

/* 7. Números pequenos e médios, onde o custo fixo de cada conta pesa: SNAM
 * contra o nf, mais o caso de escala misturada (uma coordenada grande, as
 * outras pequenas). */
static void custo_pequenos(void) {
    static const long ks[] = {5, 20, 45, 60, 100, 200};
    printf("\n7. números pequenos e médios: x = (√2−1)^k, y = (√2+1)^k (ns)\n");
    printf("   %6s %6s | %7s %7s | %7s %7s | %7s %7s | %7s %7s\n", "k", "bits", "+ SNAM", "+ nf", "× SNAM",
           "× nf", "x² SNAM", "x² nf", "÷ SNAM", "÷ nf");
    for (size_t q = 0; q <= sizeof ks / sizeof *ks; q++) {
        const int misto = q == sizeof ks / sizeof *ks;
        const long k = misto ? 0 : ks[q];
        snam_num x, y, r, s2;
        snam_num_init(&x); snam_num_init(&y); snam_num_init(&r); snam_num_init(&s2);
        nf_elem_t a, b, c;
        nf_elem_init(a, q2); nf_elem_init(b, q2); nf_elem_init(c, q2);
        snam_num_set_sqrt2(&s2);
        if (misto) {
            /* x = 10^30 + √2, y = 3 + 5√2 */
            snam_num_set_str(&x, "1000000000000000000000000000000");
            snam_num_add(&x, &x, &s2);
            snam_num_set_si(&y, 5);
            snam_num_mul(&y, &y, &s2);
            snam_num_set_si(&r, 3);
            snam_num_add(&y, &y, &r);
            fmpz_t z;
            fmpz_init(z);
            fmpz_set_str(z, "1000000000000000000000000000000", 10);
            nf_elem_gen(a, q2);
            nf_elem_add_fmpz(a, a, z, q2);
            nf_elem_gen(b, q2);
            nf_elem_scalar_mul_si(b, b, 5, q2);
            nf_elem_add_si(b, b, 3, q2);
            fmpz_clear(z);
        } else {
            snam_num_set_si(&r, 1);
            snam_num_add(&y, &s2, &r);
            snam_num_sub(&x, &s2, &r);
            snam_num_pow_si(&x, &x, k);
            snam_num_pow_si(&y, &y, k);
            nf_elem_gen(a, q2);
            nf_elem_add_si(b, a, 1, q2);
            nf_elem_add_si(a, a, -1, q2);
            nf_elem_pow(a, a, (ulong)k, q2);
            nf_elem_pow(b, b, (ulong)k, q2);
        }
        const int R = 100000;
        double t[8], t0;
#define MEDE(i, n, expr) do { t0 = now_ns(); for (int it = 0; it < (n); it++) { expr; } t[i] = (now_ns() - t0) / (n); } while (0)
        MEDE(0, R, snam_num_add(&r, &x, &y));
        MEDE(1, R, nf_elem_add(c, a, b, q2));
        MEDE(2, R, snam_num_mul(&r, &x, &y));
        MEDE(3, R, nf_elem_mul(c, a, b, q2));
        MEDE(4, R, snam_num_mul(&r, &x, &x));
        MEDE(5, R, nf_elem_mul(c, a, a, q2));
        MEDE(6, R / 10, snam_num_div(&r, &x, &y));
        MEDE(7, R / 10, nf_elem_div(c, a, b, q2));
#undef MEDE
        if (misto) printf("   %13s |", "10^30+√2");
        else printf("   %6ld %6ld |", k, (long)((double)k * 1.27));
        printf(" %7.1f %7.1f | %7.1f %7.1f | %7.1f %7.1f | %7.0f %7.0f\n", t[0], t[1], t[2], t[3], t[4], t[5],
               t[6], t[7]);
        nf_elem_clear(a, q2); nf_elem_clear(b, q2); nf_elem_clear(c, q2);
        snam_num_clear(&x); snam_num_clear(&y); snam_num_clear(&r); snam_num_clear(&s2);
    }
}

int main(void) {
    printf("SNAM contra FLINT %s (exato: nf, qqbar, ca)\n\n", FLINT_VERSION);
    ca_ctx_init(cx);
    fmpq_poly_t p;
    fmpq_poly_init(p);
    fmpq_poly_set_coeff_si(p, 2, 1);
    fmpq_poly_set_coeff_si(p, 0, -2);
    nf_init(q2, p);
    fmpq_poly_zero(p);
    fmpq_poly_set_coeff_si(p, 4, 1);
    fmpq_poly_set_coeff_si(p, 2, -10);
    fmpq_poly_set_coeff_si(p, 0, 1);
    nf_init(q23, p);
    fmpq_poly_clear(p);
    grade_init();

    char b[4][64];
    const char *v[4] = {b[0], b[1], b[2], b[3]};
    linha("", (const char *const[4]){"SNAM", "FLINT nf", "FLINT qqbar", "FLINT ca"});

    /* 1 */
    int ca_sim, ca_ns;
    ident_ca(&ca_sim, &ca_ns);
    snprintf(b[0], 64, "%d/10", ident_snam());
    snprintf(b[1], 64, "—");
    snprintf(b[2], 64, "%d/10", ident_qqbar());
    snprintf(b[3], 64, ca_ns ? "%d/10 (%d ?)" : "%d/10", ca_sim, ca_ns);
    linha("1. igualdades verdadeiras confirmadas", v);

    const long NA = 20000;
    double t0 = now_ns();
    long f0 = aleat_snam(NA);
    double tt0 = (now_ns() - t0) / (double)NA;
    t0 = now_ns();
    long f1 = aleat_nf(NA);
    double tt1 = (now_ns() - t0) / (double)NA;
    t0 = now_ns();
    long f2 = aleat_qqbar(NA);
    double tt2 = (now_ns() - t0) / (double)NA;
    t0 = now_ns();
    long f3 = aleat_ca(NA);
    double tt3 = (now_ns() - t0) / (double)NA;
    snprintf(b[0], 64, "erra %ld", f0);
    snprintf(b[1], 64, "erra %ld", f1);
    snprintf(b[2], 64, "erra %ld", f2);
    snprintf(b[3], 64, "erra %ld", f3);
    linha("   (a+b√2)(a−b√2) = a²−2b², 20 mil vezes", v);
    fmt_t(b[0], 64, tt0);
    fmt_t(b[1], 64, tt1);
    fmt_t(b[2], 64, tt2);
    fmt_t(b[3], 64, tt3);
    linha("   tempo por conferência", v);

    /* 2 */
    static const int Ks[] = {200, 2000};
    for (int q = 0; q < 2; q++) {
        const int K = Ks[q];
        rec_res r0 = rec_snam(K), r1 = rec_nf(K), r2 = rec_qqbar(K), r3 = rec_ca(K);
        const rec_res rr[4] = {r0, r1, r2, r3};
        char nome[64];
        snprintf(nome, sizeof nome, "2. recorrência, %d passos: tempo", K);
        for (int i = 0; i < 4; i++) fmt_t(b[i], 64, rr[i].ns);
        linha(nome, v);
        for (int i = 0; i < 4; i++) {
            if (!rr[i].confere) snprintf(b[i], 64, "ERRADO");
            else if (isnan(rr[i].d)) snprintf(b[i], 64, "exato, sem valor");
            else snprintf(b[i], 64, rr[i].d == r0.d ? "exato, igual" : "DIFERENTE");
        }
        linha("   resultado (em double)", v);
    }

    /* cancelamento extremo */
    double d0, d2, d3;
    const double e0 = extremo_snam(&d0), e2 = extremo_qqbar(&d2), e3 = extremo_ca(&d3);
    fmt_t(b[0], 64, e0);
    snprintf(b[1], 64, "—");
    fmt_t(b[2], 64, e2);
    fmt_t(b[3], 64, e3);
    linha("   (√2−1)^30000·2^38146 em double: tempo", v);
    snprintf(b[0], 64, "%.6f", d0);
    snprintf(b[1], 64, "—");
    snprintf(b[2], 64, d2 == d0 ? "igual" : "DIFERENTE");
    snprintf(b[3], 64, d3 == d0 ? "igual" : "DIFERENTE");
    linha("   valor", v);

    /* 3 */
    const int V = 100;
    gira_res g0 = gira_snam(V), g1 = gira_nf(V), g2 = gira_qqbar(V), g3 = gira_ca(V);
    const gira_res gg[4] = {g0, g1, g2, g3};
    for (int i = 0; i < 4; i++) snprintf(b[i], 64, gg[i].volta ? "exato" : "ERRADO");
    linha("3. girar 15°, 100 voltas: volta a (1,0)", v);
    for (int i = 0; i < 4; i++) fmt_t(b[i], 64, gg[i].ns_passo);
    linha("   tempo por passo", v);

    /* 4 */
    const long NC = 20000;
    colin_res c0 = colin_snam(NC), c1 = colin_nf(NC), c2 = colin_qqbar(NC), c3 = colin_ca(NC);
    const colin_res cc[4] = {c0, c1, c2, c3};
    for (int i = 0; i < 4; i++) snprintf(b[i], 64, "%.0f%% alinhados", cc[i].alinhados);
    linha("4. colinearidade, 20 mil trios", v);
    for (int i = 0; i < 4; i++) fmt_t(b[i], 64, cc[i].ns);
    linha("   tempo por teste", v);

    /* 5 */
    double gt[4];
    int gh[4];
    double best = 1e30;
    for (int r = 0; r < 50; r++) {
        t0 = now_ns();
        snam_alg_rot_n(g_in, g_out, NG);
        const double t = (now_ns() - t0) / NG;
        best = t < best ? t : best;
    }
    const int hg = grade_hits(NG);
    gt[0] = grade_snam_lib(NG);
    gh[0] = grade_hits(NG);
    gt[2] = grade_qqbar(NG);
    gh[2] = grade_hits(NG);
    gt[3] = grade_ca(NG);
    gh[3] = grade_hits(NG);
    snprintf(b[0], 64, "%d/%d", gh[0], 2 * NG);
    snprintf(b[1], 64, "—");
    snprintf(b[2], 64, "%d/%d", gh[2], 2 * NG);
    snprintf(b[3], 64, "%d/%d", gh[3], 2 * NG);
    linha("5. grade girada 15°: acertos", v);
    fmt_t(b[0], 64, gt[0]);
    snprintf(b[1], 64, "—");
    fmt_t(b[2], 64, gt[2]);
    fmt_t(b[3], 64, gt[3]);
    linha("   tempo por ponto (biblioteca)", v);
    char tg[32];
    fmt_t(tg, sizeof tg, best);
    printf("   SNAM código gerado: %s por ponto, %d/%d acertos\n", tg, hg, 2 * NG);

    custo_por_conta();
    custo_pequenos();

    nf_clear(q2);
    nf_clear(q23);
    ca_ctx_clear(cx);
    flint_cleanup();
    snam_free_cache();
    return 0;
}
