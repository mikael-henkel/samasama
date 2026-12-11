/* SNAM — interno do núcleo: chaves de eixos, registro de símbolos, inteiros. */
#ifndef SNAM_CORE_H
#define SNAM_CORE_H

#include <stdint.h>
#include <string.h>
#include <gmp.h>
#include "snam/num.h"

__extension__ typedef __int128 i128;
__extension__ typedef unsigned __int128 u128;

extern int snam__force_big;
extern snam_limits snam__limits;

/* ---------------- chaves ---------------- */

enum {
    FAC_BITS = 23,
    FAC_MAX = 5,
    ROOT_UNIT = 60,            /* expoentes de primos em sextagésimos */
    TR_COUNT = 4,              /* π, e, ln 2, livre */
    TR_PI = 0, TR_E = 1, TR_LN2 = 2,
    GEN_MAX_DEG = 16,
    GEN_MAX = 64,
    PRIME_LIMIT = 65536
};

#define T_ZERO UINT64_C(0x8000800080008000)

static inline uint32_t fac_get(u128 a, int i) {
    return (uint32_t)(a >> (128 - FAC_BITS * (i + 1))) & ((1u << FAC_BITS) - 1);
}
static inline uint32_t fac_make(unsigned type, unsigned val, unsigned exp) {
    return (type << 22) | (val << 6) | exp;
}
static inline unsigned fac_type(uint32_t f) { return f >> 22; }
static inline unsigned fac_val(uint32_t f) { return (f >> 6) & 0xFFFF; }
static inline unsigned fac_exp(uint32_t f) { return f & 63; }
static inline unsigned fac_id(uint32_t f) { return f >> 6; }   /* tipo + valor */

static inline u128 fac_put(u128 a, int i, uint32_t f) {
    return a | ((u128)f << (128 - FAC_BITS * (i + 1)));
}

static inline int tr_get(uint64_t t, int j) {
    return (int)((t >> (48 - 16 * j)) & 0xFFFF) - 32768;
}
static inline uint64_t tr_set(uint64_t t, int j, int v) {
    const int sh = 48 - 16 * j;
    return (t & ~(UINT64_C(0xFFFF) << sh)) | ((uint64_t)(uint16_t)(v + 32768) << sh);
}

static inline int key_cmp(const snam_key *x, const snam_key *y) {
    if (x->t != y->t) return x->t < y->t ? -1 : 1;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    return 0;
}
static inline int key_eq(const snam_key *x, const snam_key *y) { return x->t == y->t && x->a == y->a; }
static inline int key_is_one(const snam_key *x) { return x->t == T_ZERO && x->a == 0; }
static inline snam_key key_one(void) { snam_key k; k.a = 0; k.t = T_ZERO; return k; }

/* ---------------- geradores registrados ---------------- */

typedef struct snam_gen {
    unsigned deg;
    mpz_t c[GEN_MAX_DEG + 1];          /* c[deg] = 1 (mônico) */
    /* g^e = Σ_j red[e - deg][j]·g^j para deg ≤ e ≤ 2·deg − 2 */
    mpz_t red[GEN_MAX_DEG - 1][GEN_MAX_DEG];
    mpq_t lo, hi;                      /* intervalo isolante inicial */
    unsigned bound_bits;               /* |conjugados| ≤ 2^bound_bits */
    char name[32];
} snam_gen;

extern snam_gen *snam__gens[GEN_MAX];
extern unsigned snam__ngens;

/* ---------------- monômios (produto) ---------------- */

/*
 * Produto de duas chaves. Para radicais o resultado é um único eixo vezes um
 * inteiro (o primo que "transbordou"). Devolve:
 *   0  out = eixo, *mult = multiplicador (pode ter estourado: *ovf = 1)
 *   1  há gerador acima do grau: use mono_mul_expand
 *  <0  -SNAM_ERANGE (expoente transcendente ou fatores demais)
 */
static inline int trans_mul(uint64_t *out, uint64_t x, uint64_t y) {
    if (x == T_ZERO) { *out = y; return 1; }
    if (y == T_ZERO) { *out = x; return 1; }
    uint64_t t = T_ZERO;
    for (int j = 0; j < TR_COUNT; j++) {
        int v = tr_get(x, j) + tr_get(y, j);
        if (v < INT16_MIN || v > INT16_MAX) return 0;
        t = tr_set(t, j, v);
    }
    *out = t;
    return 1;
}

static inline int snam__key_mul(snam_key *out, uint64_t *mult, int *ovf, const snam_key *x, const snam_key *y) {
    *mult = 1;
    *ovf = 0;
    if (!trans_mul(&out->t, x->t, y->t)) return -SNAM_ERANGE;
    if (!x->a) { out->a = y->a; return 0; }
    if (!y->a) { out->a = x->a; return 0; }
    u128 r = 0;
    int i = 0, j = 0, n = 0;
    uint32_t fx = fac_get(x->a, 0), fy = fac_get(y->a, 0);
    uint64_t m = 1;
    while (fx || fy) {
        uint32_t put;
        if (fx && (!fy || fac_id(fx) < fac_id(fy))) {
            put = fx;
            fx = ++i < FAC_MAX ? fac_get(x->a, i) : 0;
        } else if (fy && (!fx || fac_id(fy) < fac_id(fx))) {
            put = fy;
            fy = ++j < FAC_MAX ? fac_get(y->a, j) : 0;
        } else {
            unsigned e = fac_exp(fx) + fac_exp(fy);
            if (fac_type(fx) == 0) {
                if (e >= ROOT_UNIT) {
                    e -= ROOT_UNIT;
                    unsigned p = fac_val(fx);
                    if (m > UINT64_MAX / p) *ovf = 1;
                    else m *= p;
                }
            } else if (e >= snam__gens[fac_val(fx)]->deg) {
                return 1;
            }
            put = e ? (fx & ~63u) | e : 0;
            fx = ++i < FAC_MAX ? fac_get(x->a, i) : 0;
            fy = ++j < FAC_MAX ? fac_get(y->a, j) : 0;
        }
        if (!put) continue;
        if (n == FAC_MAX) return -SNAM_ERANGE;
        r = fac_put(r, n++, put);
    }
    out->a = r;
    *mult = m;
    return 0;
}


/* Expansão geral: até cap termos (chave, multiplicador mpz já inicializado).
 * Devolve o número de termos ou -status. */
int snam__key_mul_expand(snam_key *keys, mpz_t *mults, int cap, const snam_key *x, const snam_key *y);

/* ---------------- números ---------------- */

snam_status snam__reserve(snam_num *x, uint32_t n);
snam_status snam__zreserve(snam_num *x, uint32_t n);   /* z[0..n] inicializados */
/* Coloca x no modo GMP (sem mudar o valor). */
snam_status snam__to_big(snam_num *x);
/* Rebaixa para 64 bits se tudo couber (e force_big desligado). */
void snam__try_small(snam_num *x);
/* Coordenada i (modo qualquer) para mpz. */
void snam__get_coef(mpz_t out, const snam_num *x, uint32_t i);
void snam__get_den(mpz_t out, const snam_num *x);
snam_status snam__check_limits(const snam_num *x);

/* Grava termos (chave, valor) já ordenados, com denominador D, e normaliza. */
snam_status snam__write_i128(snam_num *dst, const snam_key *k, i128 *v, uint32_t n, u128 D);

/* z[0..n] preenchidos: divide pelo mdc (se D ≠ 1), rebaixa e confere limites. */
snam_status snam__finish_big(snam_num *dst);
/* Libera os rascunhos por thread (chamado por snam_free_cache). */
void snam__scratch_free(void);
void snam__quad_free(void);
/* Núcleo denso de raízes quadradas (quad.c): 0 ok, 1 não se aplica, <0 -status.
 * As versões _big usam mpz (qualquer tamanho); dst pode apelidar a ou b. */
int snam__quad_mul(snam_num *dst, const snam_num *a, const snam_num *b);
int snam__quad_inv(snam_num *dst, const snam_num *a, uint64_t t_inverse);
int snam__quad_mul_big(snam_num *dst, const snam_num *a, const snam_num *b);
int snam__quad_inv_big(snam_num *dst, const snam_num *a, uint64_t t_inverse);
/* a = A/D algébrico, só raízes quadradas: y = Π_{σ≠id} σ(A) (coordenadas
 * inteiras) e N = A·y = norma de A (inteiro ≠ 0), logo a = N/(D·y).
 * 0 ok, 1 não se aplica, <0 -status. */
int snam__quad_cofactor(snam_num *y, mpz_t N, const snam_num *a);

/* Construtores de um termo: coef·eixo. */
snam_status snam__set_term_si(snam_num *x, int64_t c, uint64_t d, snam_key k);
snam_status snam__set_term_z(snam_num *x, const mpz_t c, const mpz_t d, snam_key k);

/* ---------------- avaliação (sym.c) ---------------- */

/* Intervalo [lo, hi] de valor·2^prec do eixo (lo ≤ valor·2^prec ≤ hi).
 * Todos os eixos têm valor positivo. */
void snam__axis_bounds(mpz_t lo, mpz_t hi, const snam_key *k, long prec);
/* Mesma coisa, em double-double: valor ∈ hi + lo com erro relativo ≤ 2^-100.
 * Devolve 0 se o valor sai da faixa confortável de double. */
int snam__axis_dd(double *hi, double *lo, const snam_key *k);
/* log2 de uma cota superior dos conjugados do eixo (inteiro, ≥ 0). */
long snam__axis_conj_bits(const snam_key *k);
/* Raiz do gerador g refinada: intervalo [lo, hi]·2^-prec. */
void snam__gen_bounds(mpz_t lo, mpz_t hi, unsigned g, long prec);

/* ---------------- inteiros ---------------- */

static inline uint64_t u64_abs(int64_t v) { return v < 0 ? (uint64_t)0 - (uint64_t)v : (uint64_t)v; }
static inline u128 u128_abs(i128 v) { return v < 0 ? (u128)0 - (u128)v : (u128)v; }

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

static inline int ctz_u128(u128 v) {
    uint64_t lo = (uint64_t)v;
    return lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll((uint64_t)(v >> 64));
}

static inline u128 gcd_u128(u128 a, u128 b) {
    if (!a) return b;
    if (!b) return a;
    if (!(a >> 64) && !(b >> 64)) return gcd_u64((uint64_t)a, (uint64_t)b);
    int s = ctz_u128(a | b);
    a >>= ctz_u128(a);
    do {
        b >>= ctz_u128(b);
        if (a > b) { u128 t = a; a = b; b = t; }
        b -= a;
    } while (b);
    return a << s;
}

static inline void z_set_u64(mpz_t z, uint64_t v) { mpz_set_ui(z, (unsigned long)v); }
static inline void z_set_i64(mpz_t z, int64_t v) { mpz_set_si(z, (long)v); }
static inline void z_set_u128(mpz_t z, u128 v) {
    uint64_t hi = (uint64_t)(v >> 64);
    if (!hi) { mpz_set_ui(z, (unsigned long)(uint64_t)v); return; }
#if GMP_NUMB_BITS == 64
    /* escreve os dois limbs direto (API pública desde o GMP 6) */
    mp_limb_t *d = mpz_limbs_write(z, 2);
    d[0] = (mp_limb_t)(uint64_t)v;
    d[1] = (mp_limb_t)hi;
    mpz_limbs_finish(z, 2);
#else
    mpz_set_ui(z, (unsigned long)hi);
    mpz_mul_2exp(z, z, 64);
    mpz_add_ui(z, z, (unsigned long)(uint64_t)v);
#endif
}
static inline void z_set_i128(mpz_t z, i128 v) {
    z_set_u128(z, u128_abs(v));
    if (v < 0) mpz_neg(z, z);
}
/* |z| ≤ INT64_MAX ? (só funções inline do gmp.h: é chamada a cada conta) */
static inline int z_fits63(const mpz_t z) {
    return mpz_size(z) == 0 || (mpz_size(z) == 1 && !(mpz_getlimbn(z, 0) >> 63));
}
static inline int z_is_one(const mpz_t z) {
    return mpz_sgn(z) > 0 && mpz_size(z) == 1 && mpz_getlimbn(z, 0) == 1;
}
static inline long bitlen_u128(u128 v) {
    const uint64_t hi = (uint64_t)(v >> 64), lo = (uint64_t)v;
    return hi ? 128 - __builtin_clzll(hi) : lo ? 64 - __builtin_clzll(lo) : 0;
}
static inline int64_t z_get_i64(const mpz_t z) { return (int64_t)mpz_get_si(z); }

_Static_assert(sizeof(long) == 8, "o núcleo supõe long de 64 bits (LP64)");

#endif
