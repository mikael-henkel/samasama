/*
 * Coeficiente racional com caminho rápido em 64 bits.
 *
 * Invariante (forma canônica, vale para toda função daqui):
 *   - big == 0:  valor = n/d, d ≥ 1, gcd(|n|, d) = 1,
 *                |n| ≤ INT64_MAX e d ≤ INT64_MAX  (nunca INT64_MIN).
 *   - big == 1:  valor = q (mpq canônico) e o valor NÃO cabe na forma pequena.
 * Assim, dois coeficientes iguais têm sempre a mesma representação.
 *
 * As contas pequenas usam __int128 e caem para GMP quando o resultado estoura.
 * Sem __int128 (ex.: MSVC), tudo vai por GMP.
 */
#ifndef SNAM_COEF_H
#define SNAM_COEF_H

#include <stdint.h>
#include <string.h>
#include <gmp.h>
#include "snam/num.h"

#if defined(__SIZEOF_INT128__)
#define SNAM_HAVE_I128 1
__extension__ typedef __int128 i128;
__extension__ typedef unsigned __int128 u128;
#else
#define SNAM_HAVE_I128 0
#endif

extern int snam__force_big;

/* ---- conversões int64 ↔ mpz portáveis (long pode ter 32 bits) ---- */

static inline void z_set_u64(mpz_t z, uint64_t v) {
    if (sizeof(unsigned long) >= 8) mpz_set_ui(z, (unsigned long)v);
    else mpz_import(z, 1, 1, sizeof v, 0, 0, &v);
}
static inline void z_set_i64(mpz_t z, int64_t v) {
    uint64_t m = v < 0 ? (uint64_t)0 - (uint64_t)v : (uint64_t)v;
    z_set_u64(z, m);
    if (v < 0) mpz_neg(z, z);
}
/* |z| ≤ INT64_MAX ? */
static inline int z_fits63(const mpz_t z) { return mpz_sizeinbase(z, 2) <= 63; }
static inline uint64_t z_get_u64abs(const mpz_t z) {
    uint64_t v = 0;
    size_t cnt = 0;
    mpz_export(&v, &cnt, 1, sizeof v, 0, 0, z);
    return cnt ? v : 0;
}

static inline uint64_t abs_i64(int64_t v) { return v < 0 ? (uint64_t)0 - (uint64_t)v : (uint64_t)v; }

/* ---- ciclo de vida ---- */

static inline void coef_clear(snam_coef *c) {
    if (c->big) mpq_clear(c->q);
    c->big = 0;
}

/* Inicializa c a partir de um mpq canônico, rebaixando se couber. */
static inline void coef_init_mpq(snam_coef *c, const mpq_t q) {
    if (!snam__force_big && z_fits63(mpq_numref(q)) && z_fits63(mpq_denref(q))) {
        uint64_t m = z_get_u64abs(mpq_numref(q));
        c->n = mpz_sgn(mpq_numref(q)) < 0 ? -(int64_t)m : (int64_t)m;
        c->d = z_get_u64abs(mpq_denref(q));
        c->big = 0;
    } else {
        mpq_init(c->q);
        mpq_set(c->q, q);
        c->big = 1;
    }
}

/* Inicializa com n/d já canônico e dentro da faixa. */
static inline void coef_init_small(snam_coef *c, int64_t n, uint64_t d) {
    if (snam__force_big) {
        mpq_init(c->q);
        z_set_i64(mpq_numref(c->q), n);
        z_set_u64(mpq_denref(c->q), d);
        c->big = 1;
    } else {
        c->n = n; c->d = d; c->big = 0;
    }
}

static inline void coef_init_copy(snam_coef *c, const snam_coef *src) {
    if (src->big) { mpq_init(c->q); mpq_set(c->q, src->q); c->big = 1; }
    else { c->n = src->n; c->d = src->d; c->big = 0; }
}

/* Copia para um mpq já inicializado. */
static inline void coef_get_mpq(mpq_t out, const snam_coef *c) {
    if (c->big) { mpq_set(out, c->q); return; }
    z_set_i64(mpq_numref(out), c->n);
    z_set_u64(mpq_denref(out), c->d);
}

/* Substitui c pelo mpq canônico q (c já inicializado). */
static inline void coef_set_mpq(snam_coef *c, const mpq_t q) {
    snam_coef t;
    coef_init_mpq(&t, q);
    coef_clear(c);
    *c = t;
}

/* ---- consultas ---- */

static inline int coef_sgn(const snam_coef *c) {
    if (c->big) return mpq_sgn(c->q);
    return (c->n > 0) - (c->n < 0);
}
static inline int coef_eq(const snam_coef *a, const snam_coef *b) {
    if (a->big != b->big) return 0;
    if (a->big) return mpq_equal(a->q, b->q);
    return a->n == b->n && a->d == b->d;
}
/* valor == v (inteiro)? */
static inline int coef_is_si(const snam_coef *c, int64_t v) {
    if (c->big) {
        mpq_t t; mpq_init(t);
        z_set_i64(mpq_numref(t), v);
        int eq = mpq_equal(t, c->q);
        mpq_clear(t);
        return eq;
    }
    return c->n == v && c->d == 1;
}
static inline int coef_abs_is_one(const snam_coef *c) {
    if (c->big)  /* só acontece com snam_debug_force_big */
        return mpz_cmpabs_ui(mpq_numref(c->q), 1) == 0 && mpz_cmp_ui(mpq_denref(c->q), 1) == 0;
    return c->d == 1 && (c->n == 1 || c->n == -1);
}

/* ---- aritmética em lugar ---- */

static inline void coef_neg(snam_coef *c) {
    if (c->big) mpq_neg(c->q, c->q);
    else c->n = -c->n;  /* seguro: n nunca é INT64_MIN */
}

#define COEF_BIGOP(r, a, b, fn) do {                                   \
        mpq_t _x, _y, _z;                                               \
        mpq_init(_x); mpq_init(_y); mpq_init(_z);                       \
        coef_get_mpq(_x, (a)); coef_get_mpq(_y, (b));                   \
        fn(_z, _x, _y);                                                 \
        coef_set_mpq((r), _z);                                          \
        mpq_clear(_x); mpq_clear(_y); mpq_clear(_z);                    \
    } while (0)

#if SNAM_HAVE_I128
static inline uint64_t gcd_u64(uint64_t a, uint64_t b) {
    if (!a) return b;
    if (!b) return a;
    int s = __builtin_ctzll(a | b);
    a >>= __builtin_ctzll(a);
    do {
        b >>= __builtin_ctzll(b);
        if (a > b) { uint64_t t = a; a = b; b = t; }
        b -= a;
    } while (b);
    return a << s;
}

static inline u128 gcd_u128(u128 a, u128 b) {
    while (b) { u128 t = a % b; a = b; b = t; }
    return a;
}
/* Tenta gravar num/den (den > 0, já reduzidos) como pequeno. */
static inline int coef_try_small(snam_coef *r, i128 num, u128 den) {
    u128 an = num < 0 ? (u128)0 - (u128)num : (u128)num;
    if (an > (u128)INT64_MAX || den > (u128)INT64_MAX) return 0;
    coef_clear(r);
    r->n = (int64_t)num;
    r->d = (uint64_t)den;
    r->big = 0;
    return 1;
}
#endif

/* r = a + b  (r pode ser a ou b) */
static inline void coef_add(snam_coef *r, const snam_coef *a, const snam_coef *b) {
#if SNAM_HAVE_I128
    if (!a->big && !b->big) {
        i128 num;
        u128 den;
        if (a->d == b->d) {
            num = (i128)a->n + b->n;
            den = a->d;
        } else {
            num = (i128)a->n * (i128)b->d + (i128)b->n * (i128)a->d;
            den = (u128)a->d * b->d;
        }
        if (num == 0) den = 1;
        else if (den != 1) {
            u128 g = gcd_u128(num < 0 ? (u128)0 - (u128)num : (u128)num, den);
            if (g != 1) { num /= (i128)g; den /= g; }
        }
        if (coef_try_small(r, num, den)) return;
    }
#endif
    COEF_BIGOP(r, a, b, mpq_add);
}

/* r = a · b · k, com k pequeno (1, 2, 3 ou 6) */
static inline void coef_mul_k(snam_coef *r, const snam_coef *a, const snam_coef *b, uint32_t k) {
#if SNAM_HAVE_I128
    if (!a->big && !b->big) {
        uint64_t g1 = gcd_u64(abs_i64(a->n), b->d), g2 = gcd_u64(abs_i64(b->n), a->d);
        i128 num = (i128)(a->n / (int64_t)g1) * (i128)(b->n / (int64_t)g2);
        u128 den = (u128)(a->d / g2) * (b->d / g1);
        int ok = 1;
        if (k != 1) {
            u128 an = num < 0 ? (u128)0 - (u128)num : (u128)num;
            u128 g = gcd_u128(k, den);
            if (an > ((u128)1 << 124)) ok = 0;   /* evita estouro de i128 */
            else { num *= (i128)(k / (uint32_t)g); den /= g; }
        }
        if (num == 0) den = 1;
        if (ok && coef_try_small(r, num, den)) return;
    }
#endif
    mpq_t x, y, z;
    mpq_init(x); mpq_init(y); mpq_init(z);
    coef_get_mpq(x, a); coef_get_mpq(y, b);
    mpq_mul(z, x, y);
    if (k != 1) { mpz_mul_ui(mpq_numref(z), mpq_numref(z), k); mpq_canonicalize(z); }
    coef_set_mpq(r, z);
    mpq_clear(x); mpq_clear(y); mpq_clear(z);
}

/* c = 1/c, c ≠ 0 */
static inline void coef_inv(snam_coef *c) {
    if (!c->big) {
        uint64_t m = abs_i64(c->n);
        int64_t n = c->n < 0 ? -(int64_t)c->d : (int64_t)c->d;
        c->n = n;
        c->d = m;
        return;
    }
    mpq_inv(c->q, c->q);
    mpq_t t;
    mpq_init(t);
    mpq_set(t, c->q);
    coef_set_mpq(c, t);  /* rebaixa se couber (simétrico, mas mantém o invariante) */
    mpq_clear(t);
}

#endif
