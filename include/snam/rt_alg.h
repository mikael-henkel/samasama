/*
 * SNAM runtime, modo algébrico — só cabeçalho, sem GMP nem libsnam.
 *
 * O código gerado guarda cada número como um ponto de coordenadas inteiras
 * na base {1, √p, √q, √pq, …} (até 3 primos, 8 eixos) sobre um denominador
 * fixo D. snam_rt_alg_f64 projeta esse ponto na reta com arredondamento
 * correto (para o mais próximo, empate para o par):
 *
 *     x = Σ c[m] · √cp[m] / D
 *
 * 1. Rápido: soma em double-double com os eixos pré-calculados (√cp[m]/D,
 *    exatos até 2^-106) e uma cota de erro rigorosa. Com coordenadas de até
 *    26 bits (o emissor sabe pela faixa), cada produto sai exato com duas
 *    multiplicações, sem FMA: o eixo vem dividido em bs + bm (27 + 26 bits).
 * 2. Exato: se a soma cair perto demais de um ponto médio entre doubles,
 *    compara x com doubles e pontos médios sem erro nenhum. O sinal de
 *    A + B√p sai de sign(A) e sign(A² − p·B²), recursivo nos primos, com um
 *    bignum pequeno. Nada de laço de precisão: o número de passos é fixo.
 *
 * Requer IEEE 754 binary64 e FE_TONEAREST, como snam/rt.h.
 * Com SNAM_RT_ALG_EXACT_ONLY definido, sempre usa o caminho exato (testes).
 */
#ifndef SNAM_RT_ALG_H
#define SNAM_RT_ALG_H

#include "snam/rt.h"

typedef struct {
    unsigned k, n;          /* primos; n = 2^k coordenadas */
    uint32_t p[3];          /* p[j] ↔ bit j da máscara */
    uint64_t cp[8];         /* produto dos primos da máscara */
    double bh[8], bl[8];    /* √cp[m] / D em double-double */
    double bs[8], bm[8];    /* bh = bs + bm, com 27 e 26 bits de mantissa */
    snam_u128 D;            /* denominador comum, 1 ≤ D < 2^127 */
} snam_rt_alg;

/* ------------------------------------------------------------------ */
/* bignum de sinal e magnitude, só para o caminho exato                 */

#ifndef SNAM_RT_ALG_LIMBS
#define SNAM_RT_ALG_LIMBS 176   /* 11264 bits: cobre 3 primos e expoentes de double */
#endif

typedef struct { int n, neg; uint64_t w[SNAM_RT_ALG_LIMBS]; } snam_rt_big;

static inline void snam_rt_big_trim(snam_rt_big *a) {
    while (a->n && !a->w[a->n - 1]) a->n--;
    if (!a->n) a->neg = 0;
}

static inline void snam_rt_big_set_u128(snam_rt_big *a, snam_u128 v, int neg) {
    a->w[0] = (uint64_t)v;
    a->w[1] = (uint64_t)(v >> 64);
    a->n = 2;
    a->neg = neg;
    snam_rt_big_trim(a);
}

static inline int snam_rt_big_sgn(const snam_rt_big *a) { return a->n ? (a->neg ? -1 : 1) : 0; }

static inline void snam_rt_big_check(int n) {
    if (n > SNAM_RT_ALG_LIMBS) __builtin_trap();   /* fora da cota provada: nunca deveria ocorrer */
}

static inline void snam_rt_big_shl(snam_rt_big *a, unsigned s) {
    if (!a->n || !s) return;
    const unsigned q = s / 64, r = s % 64;
    const int n = a->n + (int)q + 1;
    snam_rt_big_check(n);
    for (int i = n - 1; i >= 0; i--) {
        const int src = i - (int)q;
        uint64_t hi = src >= 0 && src < a->n ? a->w[src] : 0;
        uint64_t lo = src - 1 >= 0 && src - 1 < a->n ? a->w[src - 1] : 0;
        a->w[i] = r ? (hi << r) | (lo >> (64 - r)) : hi;
    }
    a->n = n;
    snam_rt_big_trim(a);
}

static inline int snam_rt_mag_cmp(const snam_rt_big *a, const snam_rt_big *b) {
    if (a->n != b->n) return a->n < b->n ? -1 : 1;
    for (int i = a->n - 1; i >= 0; i--)
        if (a->w[i] != b->w[i]) return a->w[i] < b->w[i] ? -1 : 1;
    return 0;
}

/* a ← a + (neg ? −1 : 1)·b (b não pode ser a) */
static inline void snam_rt_big_add(snam_rt_big *a, const snam_rt_big *b, int negate) {
    if (!b->n) return;
    const int bneg = b->neg ^ negate;
    if (!a->n) { *a = *b; a->neg = bneg; return; }
    if (a->neg == bneg) {
        const int n = (a->n > b->n ? a->n : b->n) + 1;
        snam_rt_big_check(n);
        unsigned char cy = 0;
        for (int i = 0; i < n; i++) {
            uint64_t x = i < a->n ? a->w[i] : 0, y = i < b->n ? b->w[i] : 0;
            uint64_t s = x + y;
            unsigned char c1 = s < x;
            uint64_t t = s + cy;
            unsigned char c2 = t < s;
            a->w[i] = t;
            cy = c1 | c2;
        }
        a->n = n;
        snam_rt_big_trim(a);
        return;
    }
    /* sinais opostos: maior magnitude menos a menor */
    const int c = snam_rt_mag_cmp(a, b);
    if (!c) { a->n = 0; a->neg = 0; return; }
    const snam_rt_big *x = c > 0 ? a : b, *y = c > 0 ? b : a;
    const int rneg = c > 0 ? a->neg : bneg;
    snam_rt_big r;
    unsigned char bw = 0;
    for (int i = 0; i < x->n; i++) {
        uint64_t u = x->w[i], v = i < y->n ? y->w[i] : 0;
        uint64_t d = u - v;
        unsigned char b1 = u < v;
        uint64_t e = d - bw;
        unsigned char b2 = d < bw;
        r.w[i] = e;
        bw = b1 | b2;
    }
    r.n = x->n;
    r.neg = rneg;
    snam_rt_big_trim(&r);
    *a = r;
}

/* r ← a·b·m (r distinto de a e b) */
static inline void snam_rt_big_mul(snam_rt_big *r, const snam_rt_big *a, const snam_rt_big *b, uint64_t m) {
    r->n = 0;
    r->neg = 0;
    if (!a->n || !b->n || !m) return;
    const int n = a->n + b->n + 1;
    snam_rt_big_check(n);
    for (int i = 0; i < n; i++) r->w[i] = 0;
    for (int i = 0; i < a->n; i++) {
        snam_u128 cy = 0;
        for (int j = 0; j < b->n; j++) {
            snam_u128 t = (snam_u128)a->w[i] * b->w[j] + r->w[i + j] + cy;
            r->w[i + j] = (uint64_t)t;
            cy = t >> 64;
        }
        r->w[i + b->n] = (uint64_t)cy;
    }
    r->n = n;
    if (m != 1) {
        snam_u128 cy = 0;
        for (int i = 0; i < n; i++) {
            snam_u128 t = (snam_u128)r->w[i] * m + cy;
            r->w[i] = (uint64_t)t;
            cy = t >> 64;
        }
        if (cy) __builtin_trap();   /* sobra 1 palavra de folga: não ocorre */
    }
    r->neg = a->neg ^ b->neg;
    snam_rt_big_trim(r);
}

/* Sinal de Σ x[m]·√cp[m] no corpo dos primos p[0..j−1] (x tem 2^j entradas).
 * x = A + B·√p, p = p[j−1]: se A e B têm o mesmo sinal, é esse; senão é
 * sign(A)·sign(A² − p·B²), e A² − p·B² mora no corpo menor. */
static __attribute__((noinline)) int snam_rt_alg_sign(const snam_rt_big *x, unsigned j, const snam_rt_alg *o) {
    if (j == 0) return snam_rt_big_sgn(&x[0]);
    const unsigned h = 1u << (j - 1);
    const int sa = snam_rt_alg_sign(x, j - 1, o), sb = snam_rt_alg_sign(x + h, j - 1, o);
    if (!sb) return sa;
    if (!sa) return sb;
    if (sa == sb) return sa;
    snam_rt_big N[4], T;
    for (unsigned m = 0; m < h; m++) { N[m].n = 0; N[m].neg = 0; }
    const uint64_t p = o->p[j - 1];
    for (unsigned a = 0; a < h; a++)
        for (unsigned b = 0; b < h; b++) {
            snam_rt_big_mul(&T, &x[a], &x[b], o->cp[a & b]);
            snam_rt_big_add(&N[a ^ b], &T, 0);
            snam_rt_big_mul(&T, &x[h + a], &x[h + b], o->cp[a & b] * p);
            snam_rt_big_add(&N[a ^ b], &T, 1);
        }
    return sa * snam_rt_alg_sign(N, j - 1, o);
}

/* sinal de x − M·2^E, sem erro */
static __attribute__((noinline)) int snam_rt_alg_cmp(const snam_i128 *c, const snam_rt_alg *o, int64_t M, int E) {
    snam_rt_big X[8], T;
    const unsigned sh = E < 0 ? (unsigned)-E : 0;
    for (unsigned m = 0; m < o->n; m++) {
        const snam_i128 v = c[m];
        snam_rt_big_set_u128(&X[m], v < 0 ? (snam_u128)0 - (snam_u128)v : (snam_u128)v, v < 0);
        snam_rt_big_shl(&X[m], sh);
    }
    if (M) {
        /* T = D·|M|·2^max(E,0) */
        snam_rt_big Db, Mb;
        snam_rt_big_set_u128(&Db, o->D, 0);
        snam_rt_big_set_u128(&Mb, (snam_u128)(M < 0 ? 0 - (uint64_t)M : (uint64_t)M), M < 0);
        snam_rt_big_mul(&T, &Db, &Mb, 1);
        if (E > 0) snam_rt_big_shl(&T, (unsigned)E);
        snam_rt_big_add(&X[0], &T, 1);
    }
    return snam_rt_alg_sign(X, o->k, o);
}

/* double finito → M·2^E exato */
static inline void snam_rt_alg_dme(double d, int64_t *M, int *E) {
    uint64_t b;
    memcpy(&b, &d, sizeof b);
    const int ex = (int)((b >> 52) & 0x7ff);
    const uint64_t fr = b & ((1ull << 52) - 1);
    int64_t m = ex ? (int64_t)(fr | (1ull << 52)) : (int64_t)fr;
    *E = ex ? ex - 1075 : -1074;
    *M = (b >> 63) ? -m : m;
}

/* chave inteira monótona dos doubles finitos (−0 e +0 viram 0) */
static inline int64_t snam_rt_alg_key(double d) {
    int64_t b;
    memcpy(&b, &d, sizeof b);
    return b < 0 ? -(b & INT64_MAX) : b;
}
static inline double snam_rt_alg_unkey(int64_t k) {
    uint64_t b = k < 0 ? ((uint64_t)-k | (1ull << 63)) : (uint64_t)k;
    double d;
    memcpy(&d, &b, sizeof d);
    return d;
}

/* Caminho exato. y: estimativa (só acelera a busca; qualquer valor serve). */
static __attribute__((noinline)) double snam_rt_alg_exact(const snam_i128 *c, const snam_rt_alg *o, double y) {
    int any = 0;
    for (unsigned m = 0; m < o->n; m++) any |= c[m] != 0;
    if (!any) return 0.0;
    /* chaves em 128 bits: KMAX − lo e os passos dobrados passam de 2^63 */
    const snam_i128 KMAX = 0x7FEFFFFFFFFFFFFFll;          /* chave de DBL_MAX */
    if (y != y) y = 0;
    if (y > 0x1.fffffffffffffp+1023) y = 0x1.fffffffffffffp+1023;
    if (y < -0x1.fffffffffffffp+1023) y = -0x1.fffffffffffffp+1023;
    snam_i128 lo, hi;
    int64_t M;
    int E;
    /* invariante: d(lo) < x < d(hi); lo = −KMAX−1 e hi = KMAX+1 são ∓∞ */
    const snam_i128 k0 = snam_rt_alg_key(y);
    snam_rt_alg_dme(snam_rt_alg_unkey((int64_t)k0), &M, &E);
    int s = snam_rt_alg_cmp(c, o, M, E);
    if (s == 0) return snam_rt_alg_unkey((int64_t)k0);
    if (s > 0) {
        lo = k0;
        hi = KMAX + 1;
        for (snam_i128 step = 1; step <= KMAX - lo; step *= 2) {
            const snam_i128 k = lo + step;
            snam_rt_alg_dme(snam_rt_alg_unkey((int64_t)k), &M, &E);
            s = snam_rt_alg_cmp(c, o, M, E);
            if (s == 0) return snam_rt_alg_unkey((int64_t)k);
            if (s < 0) { hi = k; break; }
            lo = k;
        }
    } else {
        hi = k0;
        lo = -KMAX - 1;
        for (snam_i128 step = 1; step <= hi + KMAX; step *= 2) {
            const snam_i128 k = hi - step;
            snam_rt_alg_dme(snam_rt_alg_unkey((int64_t)k), &M, &E);
            s = snam_rt_alg_cmp(c, o, M, E);
            if (s == 0) return snam_rt_alg_unkey((int64_t)k);
            if (s > 0) { lo = k; break; }
            hi = k;
        }
    }
    while (hi - lo > 1) {
        const snam_i128 k = lo + (hi - lo) / 2;
        snam_rt_alg_dme(snam_rt_alg_unkey((int64_t)k), &M, &E);
        s = snam_rt_alg_cmp(c, o, M, E);
        if (s == 0) return snam_rt_alg_unkey((int64_t)k);
        if (s > 0) lo = k; else hi = k;
    }
    /* além de ±DBL_MAX: o ponto médio até 2^1024 é (2^54 − 1)·2^970 */
    if (hi == KMAX + 1) {
        s = snam_rt_alg_cmp(c, o, (int64_t)((1ull << 54) - 1), 970);
        return s >= 0 ? __builtin_inf() : 0x1.fffffffffffffp+1023;
    }
    if (lo == -KMAX - 1) {
        s = snam_rt_alg_cmp(c, o, -(int64_t)((1ull << 54) - 1), 970);
        return s <= 0 ? -__builtin_inf() : -0x1.fffffffffffffp+1023;
    }
    /* ponto médio entre d(lo) e d(hi) */
    int64_t Ma, Mb;
    int Ea, Eb;
    snam_rt_alg_dme(snam_rt_alg_unkey((int64_t)lo), &Ma, &Ea);
    snam_rt_alg_dme(snam_rt_alg_unkey((int64_t)hi), &Mb, &Eb);
    const int E0 = Ea < Eb ? Ea : Eb;
    const int64_t Mm = Ma * ((int64_t)1 << (Ea - E0)) + Mb * ((int64_t)1 << (Eb - E0));
    s = snam_rt_alg_cmp(c, o, Mm, E0 - 1);
    const snam_i128 r = s < 0 ? lo : s > 0 ? hi : ((lo & 1) ? hi : lo);
    if (r == 0) return lo >= 0 ? 0.0 : -0.0;               /* zero com o sinal de x */
    return snam_rt_alg_unkey((int64_t)r);
}

/* ------------------------------------------------------------------ */
/* caminho rápido                                                       */

/*
 * O código gerado acumula, para cada eixo presente, x·(bh + bl) em
 * double-double, com x exato em double (|x| ≤ 2^53; coordenadas maiores
 * entram em 3 pedaços exatos por snam_rt_alg_acc128). Não há laço nem desvio
 * dependente dos dados: só snam_rt_alg_done decide, com um desvio bem
 * previsto, se precisa do caminho exato.
 *
 * Cota de erro com np termos, relativa a ab = Σ|x·bh|: constantes e x·bl
 * (2^-106 cada) e as somas em sl. Com produto exato por FMA ou Dekker o que
 * entra em sl é ≤ 3·2^-53·ab por termo: total ≤ (10·np² + 8)·2^-106·ab.
 * Com a divisão 27 + 26 bits, x·bm entra inteiro em sl (≤ 2^-26·ab por
 * termo): soma-se (np² + 2·np + 1)·2^-77·ab. O emissor passa o coeficiente.
 */
#if defined(SNAM_RT_DD) && !defined(SNAM_RT_ALG_EXACT_ONLY)
#define SNAM_RT_ALG_FAST 1
#endif

/* produto exato x·B = p + pe */
static inline __attribute__((always_inline)) void snam_rt_alg_prod(double x, double B, double *p, double *pe) {
    const double q = x * B;
    *p = q;
#ifdef SNAM_RT_DD_FMA
    *pe = __builtin_fma(x, B, -q);
#else
    const double C = 134217729.0;
    const double ac = x * C, ah = ac - (ac - x), al = x - ah;
    const double bc = B * C, bh = bc - (bc - B), bl = B - bh;
    *pe = ((ah * bh - q) + ah * bl + al * bh) + al * bl;
#endif
}

static inline __attribute__((always_inline)) void snam_rt_alg_first(double *sh, double *sl, double *ab, double x, double B, double Bl) {
    double p, pe;
    snam_rt_alg_prod(x, B, &p, &pe);
    *sh = p;
    *sl = pe + x * Bl;
    *ab = __builtin_fabs(p);
}

/* |x| < 2^26: x·bh = x·bs + x·bm, os dois produtos exatos (≤ 53 bits) */
static inline __attribute__((always_inline)) void snam_rt_alg_first26(double *sh, double *sl, double *ab, double x, double Bs, double Bm, double Bl) {
    const double p = x * Bs;
    *sh = p;
    *sl = x * Bm + x * Bl;
    *ab = __builtin_fabs(p);
}

static inline __attribute__((always_inline)) void snam_rt_alg_acc26(double *sh, double *sl, double *ab, double x, double Bs, double Bm, double Bl) {
    const double p = x * Bs, pe = x * Bm;
    const double s = *sh + p, z = s - *sh;
    const double e = (*sh - (s - z)) + (p - z);
    *sh = s;
    *sl += (e + pe) + x * Bl;
    *ab += __builtin_fabs(p);
}

static inline __attribute__((always_inline)) void snam_rt_alg_acc(double *sh, double *sl, double *ab, double x, double B, double Bl) {
    double p, pe;
    snam_rt_alg_prod(x, B, &p, &pe);
    const double s = *sh + p, z = s - *sh;
    const double e = (*sh - (s - z)) + (p - z);
    *sh = s;
    *sl += (e + pe) + x * Bl;
    *ab += __builtin_fabs(p);
}

/* coordenada de até 127 bits: |v| = x2 + x1 + x0, cada um exato (3 pedaços
 * de 43 bits), com o sinal aplicado a todos: pedaços de sinais misturados se
 * cancelariam e estragariam a cota de erro. */
static inline __attribute__((always_inline)) void snam_rt_alg_acc128(double *sh, double *sl, double *ab, snam_i128 v, double B, double Bl) {
    const snam_u128 sm = (snam_u128)(v >> 127);
    const snam_u128 u = ((snam_u128)v ^ sm) - sm;
    const double sg = v < 0 ? -1.0 : 1.0;
    const double x2 = sg * ((double)(int64_t)(u >> 86) * 0x1p86);
    const double x1 = sg * ((double)(int64_t)((uint64_t)(u >> 43) & ((1ull << 43) - 1)) * 0x1p43);
    const double x0 = sg * (double)(int64_t)((uint64_t)u & ((1ull << 43) - 1));
    snam_rt_alg_acc(sh, sl, ab, x2, B, Bl);
    snam_rt_alg_acc(sh, sl, ab, x1, B, Bl);
    snam_rt_alg_acc(sh, sl, ab, x0, B, Bl);
}

/*
 * 1 se RN(x) = *r com certeza. *r recebe sempre a estimativa, que acelera o
 * caminho exato. Exige |r| ∈ [2^-959, 2^977) e mantissa não nula (fora de
 * potências de 2 os dois vizinhos estão a 1 ulp): então basta
 * |x − r| ≤ |yl| + err < ulp/2, comparação contra uma potência de 2 exata.
 */
static inline __attribute__((always_inline)) int snam_rt_alg_done(double *r, double sh, double sl, double ab, double errc) {
    const double yh = sh + sl, z = yh - sh;
    const double yl = (sh - (yh - z)) + (sl - z);
    *r = yh;
#ifdef SNAM_RT_ALG_FAST
    const double err = ab * errc;
    uint64_t b;
    memcpy(&b, &yh, sizeof b);
    const uint64_t ef = b & 0x7FF0000000000000ull;
    const uint64_t hb = ef - (53ull << 52);                 /* ulp/2 = 2^(E − 53) */
    double half;
    memcpy(&half, &hb, sizeof half);
    const int range = (ef >= (64ull << 52)) & (ef < (2000ull << 52));
    const int mant = (b & ((1ull << 52) - 1)) != 0;
    return range & mant & (__builtin_fabs(yl) + err < half);
#else
    (void)yl; (void)ab; (void)errc;
    return 0;
#endif
}

/* Interface genérica (o código gerado monta a soma em linha reta e só chama
 * isto no desvio raro): c tem o->n coordenadas. */
static inline double snam_rt_alg_f64(const snam_i128 *c, const snam_rt_alg *o) {
    double sh = 0, sl = 0, ab = 0, r;
    int np = 0;
    for (unsigned m = 0; m < o->n; m++) {
        if (!c[m]) continue;
        snam_rt_alg_acc128(&sh, &sl, &ab, c[m], o->bh[m], o->bl[m]);
        np += 3;
    }
    if (!np) return 0.0;
    if (snam_rt_alg_done(&r, sh, sl, ab, (double)(10 * np * np + 8) * 0x1p-106)) return r;
    return snam_rt_alg_exact(c, o, r);
}


#endif
