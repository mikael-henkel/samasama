/*
 * SNAM runtime — só cabeçalho, incluído pelo código gerado no modo racional.
 * Não depende de GMP nem da libsnam.
 *
 * snam_rt_q_to_f64(num, den): arredondamento correto (para o mais próximo,
 * empate para o par) de num/den para double, com |num| < 2^127 e
 * 1 ≤ den < 2^127. O resultado está sempre na faixa normal de double.
 */
#ifndef SNAM_RT_H
#define SNAM_RT_H

#include <stdint.h>
#include <string.h>

#if !defined(__SIZEOF_INT128__)
#error "o modo racional do SNAM precisa de __int128 (GCC ou Clang)"
#endif

__extension__ typedef __int128 snam_i128;
__extension__ typedef unsigned __int128 snam_u128;

#define SNAM_U128(hi, lo) ((((snam_u128)(uint64_t)(hi)) << 64) | (snam_u128)(uint64_t)(lo))
#define SNAM_I128(hi, lo) ((snam_i128)SNAM_U128(hi, lo))

static inline int snam_rt_bitlen(snam_u128 v) {
    uint64_t hi = (uint64_t)(v >> 64), lo = (uint64_t)v;
    /* clzll(0) é indefinido: o "| 1" evita isso sem desvio */
    int bh = 128 - __builtin_clzll(hi | 1), bl = 64 - __builtin_clzll(lo | 1);
    int r = hi ? bh : bl;
    return (hi | lo) ? r : 0;
}

/* m·2^k com 2^52 ≤ m < 2^53 e resultado normal: monta os bits direto. */
static inline double snam_rt_make(uint64_t m, int k, int neg) {
    uint64_t bits = ((uint64_t)(k + 52 + 1023) << 52) | (m & ((1ull << 52) - 1));
    if (neg) bits |= 1ull << 63;
    double d;
    memcpy(&d, &bits, sizeof d);
    return d;
}

/* q·2^-s com q ≥ 2^53 e resto (sticky) → double arredondado. */
static inline double snam_rt_round(snam_u128 q, int sticky, int s, int neg) {
    int sh = snam_rt_bitlen(q) - 53;              /* ≥ 1 */
    uint64_t m = (uint64_t)(q >> sh);
    int rb = (int)((q >> (sh - 1)) & 1);
    int st = sticky || (q & ((((snam_u128)1) << (sh - 1)) - 1)) != 0;
    int k = sh - s;
    if (rb && (st || (m & 1))) {
        m++;
        if (m == (1ull << 53)) { m >>= 1; k++; }
    }
    return snam_rt_make(m, k, neg);
}

/* sinal de a − d·M·2^E, com a < 2^127, d ≤ 2^53, M < 2^55 */
static inline int snam_rt_cmp(snam_u128 a, uint64_t d, uint64_t M, int E) {
    snam_u128 t = (snam_u128)d * M;   /* < 2^108 */
    if (E >= 0) {
        if (snam_rt_bitlen(t) + E > 127) return -1;
        t <<= E;
    } else {
        if (snam_rt_bitlen(a) - E > 127) return 1;
        a <<= -E;
    }
    return (a > t) - (a < t);
}

/* m·2^k ± meio ulp: o ponto médio entre m·2^k e o vizinho de cima/baixo */
static inline int snam_rt_cmp_up(snam_u128 a, uint64_t d, uint64_t m, int k) {
    return snam_rt_cmp(a, d, 2 * m + 1, k - 1);
}
static inline int snam_rt_cmp_down(snam_u128 a, uint64_t d, uint64_t m, int k) {
    /* em m = 2^52 o vizinho de baixo está na binada anterior (ulp pela metade) */
    return m == (1ull << 52) ? snam_rt_cmp(a, d, (1ull << 54) - 1, k - 2) : snam_rt_cmp(a, d, 2 * m - 1, k - 1);
}

/* Reparo lento e seguro: anda de ulp em ulp a partir de m·2^k. */
static double snam_rt_fix_slow(snam_u128 a, uint64_t d, uint64_t m, int k, int neg) {
    for (;;) {
        int c = snam_rt_cmp_up(a, d, m, k);
        if (c < 0 || (c == 0 && !(m & 1))) break;
        m++;
        if (m == (1ull << 53)) { m >>= 1; k++; }
    }
    for (;;) {
        int c = snam_rt_cmp_down(a, d, m, k);
        if (c > 0 || (c == 0 && !(m & 1))) break;
        m--;
        if (m < (1ull << 52)) { m = (1ull << 53) - 1; k--; }
    }
    return snam_rt_make(m, k, neg);
}

/*
 * den ≤ 2^53 (o caso comum: denominador constante pequeno). Estima
 * y = m·2^k com uma divisão em double e calcula o resto exato
 * R = a − y·d em inteiros (uma multiplicação, sem divisão de 128 bits).
 * O número de ulps a corrigir sai de comparações de 2R com ±U e ±3U,
 * U = d·2^k, sem desvios. Casos raros (troca de binada, estimativa a mais
 * de 2 ulp, perto de 2^127) vão para o reparo lento.
 */
static inline __attribute__((always_inline)) double snam_rt_q_small_den(snam_u128 a, uint64_t d, int neg) {
    uint64_t ah = (uint64_t)(a >> 64), al = (uint64_t)a;
    double ad = (double)ah * 0x1p64 + (double)al;   /* ah = 0 dá exato */
    /* d é constante no código gerado: 1/d vira literal e sai a divisão.
       O erro extra (< 1 ulp) é absorvido pela correção abaixo. */
    double y = ad * (1.0 / (double)d);
    uint64_t bits;
    memcpy(&bits, &y, sizeof bits);
    uint64_t m = (bits & ((1ull << 52) - 1)) | (1ull << 52);
    int k = (int)(bits >> 52) - 1075;
    snam_u128 md = (snam_u128)m * d;                /* < 2^106 */
    /* Resto escalado R = a·2^-k − m·d em unidades de U = d (k < 0, o caso
       comum) ou R = a − m·d·2^k com U = d·2^k (k ≥ 0). |R| ≤ ~2U, então no
       caso comum tudo cabe em int64 e as comparações são baratas. */
    int64_t r2, u;
    if (__builtin_expect(k < 0, 1)) {
        if (__builtin_expect(snam_rt_bitlen(a) - k > 125, 0)) return snam_rt_fix_slow(a, d, m, k, neg);
        snam_i128 R = (snam_i128)(a << -k) - (snam_i128)md;
        if (__builtin_expect(R > ((snam_i128)1 << 60) || R < -((snam_i128)1 << 60), 0))
            return snam_rt_fix_slow(a, d, m, k, neg);
        r2 = (int64_t)R * 2;
        u = (int64_t)d;
    } else {
        /* x ≥ 2^52: raro neste uso; o reparo lento resolve */
        return snam_rt_fix_slow(a, d, m, k, neg);
    }
    int64_t u3 = 3 * u;
    int step = (r2 > u) + (r2 > u3) - (r2 < -u) - (r2 < -u3);
    uint64_t m2 = m + (uint64_t)(int64_t)step;
    /* empates exatos (2R = ±U ou ±3U) são raros: o reparo lento aplica o par */
    int tie = (r2 == u) | (r2 == -u) | (r2 == u3) | (r2 == -u3);
    int bad = tie | (r2 > 5 * u) | (r2 < -5 * u) | (m2 >= (1ull << 53)) | (m2 < (1ull << 52)) |
              ((m == (1ull << 52)) & (step < 0));
    if (__builtin_expect(bad, 0)) return snam_rt_fix_slow(a, d, m, k, neg);
    return snam_rt_make(m2, k, neg);
}

static inline __attribute__((always_inline)) double snam_rt_q_to_f64(snam_i128 num, snam_u128 den) {
    if (num == 0) return 0.0;
    int neg = num < 0;
    snam_u128 a = neg ? (snam_u128)0 - (snam_u128)num : (snam_u128)num;
    /* Caminho rápido: os dois exatos em double, uma divisão IEEE. */
    if (a <= ((snam_u128)1 << 53) && den <= ((snam_u128)1 << 53)) {
        double r = (double)(uint64_t)a / (double)(uint64_t)den;
        return neg ? -r : r;
    }
    if (den <= ((snam_u128)1 << 53)) return snam_rt_q_small_den(a, (uint64_t)den, neg);
    int la = snam_rt_bitlen(a), lb = snam_rt_bitlen(den);
    /* Denominador potência de 2: converte e ajusta o expoente. */
    if ((den & (den - 1)) == 0) {
        if (la <= 53) {
            /* a exato: m = a·2^(53-la) */
            return snam_rt_make((uint64_t)a << (53 - la), (lb - 1) * -1 + (la - 53), neg);
        }
        return snam_rt_round(a, 0, lb - 1, neg);  /* la ≥ 54: sh ≥ 1 */
    }
    /* Geral: escala a para ter 55 bits de quociente e faz uma divisão. */
    int s = lb + 55 - la;
    if (s < 0) s = 0;
    if (la + s <= 127) {
        snam_u128 a2 = a << s;
        snam_u128 q = a2 / den;
        int sticky = (a2 % den) != 0;
        return snam_rt_round(q, sticky, s, neg);
    }
    /* Denominador enorme (> 2^72): divisão bit a bit, sem estouro. */
    snam_u128 r = a, d = den;
    int e = 0;
    while (d <= (r >> 1)) { d <<= 1; e++; }
    while (r < d) { r <<= 1; e--; }
    snam_u128 q = 0;
    for (int i = 0; i < 55; i++) {
        q <<= 1;
        if (r >= d) { r -= d; q |= 1; }
        r <<= 1;
    }
    /* q tem 55 bits e vale (a/den)·2^(54-e) */
    return snam_rt_round(q, r != 0, 54 - e, neg);
}

#endif
