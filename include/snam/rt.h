/*
 * SNAM runtime — só cabeçalho, incluído pelo código gerado no modo racional.
 * Não depende de GMP nem da libsnam.
 *
 * snam_rt_q_to_f64(num, den): arredondamento correto (para o mais próximo,
 * empate para o par) de num/den para double, com |num| ≤ 2^127 e
 * 1 ≤ den < 2^127. Uma razão não nula fica na faixa normal de double.
 * Requer IEEE 754 binary64 e FE_TONEAREST. FLT_EVAL_METHOD pode ser 0 ou 16
 * (16 aparece no GCC em modo GNU com AVX-512 FP16 e só afeta _Float16).
 */
#ifndef SNAM_RT_H
#define SNAM_RT_H

#include <float.h>
#include <stdint.h>
#include <string.h>

#if !defined(__SIZEOF_INT128__)
#error "o modo racional do SNAM precisa de __int128 (GCC ou Clang)"
#endif

_Static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && DBL_MIN_EXP == -1021 &&
               DBL_MAX_EXP == 1024 &&
               sizeof(double) == sizeof(uint64_t) &&
               (FLT_EVAL_METHOD == 0 || FLT_EVAL_METHOD == 16),
               "SNAM exige binary64 sem precisão intermediária estendida");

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

/* Caminho comum para denominadores largos e estimativas ambíguas.
 * Mantém os bits de guarda e o resto exato, sem corrigir de ulp em ulp. */
static inline double snam_rt_q_exact(snam_u128 a, snam_u128 den, int neg) {
    int la = snam_rt_bitlen(a), lb = snam_rt_bitlen(den);
    /* Denominador potência de 2: converte e ajusta o expoente. */
    if ((den & (den - 1)) == 0) {
        if (la <= 53) {
            /* a exato: m = a·2^(53-la) */
            return snam_rt_make((uint64_t)a << (53 - la), la - 53 - (lb - 1), neg);
        }
        return snam_rt_round(a, 0, lb - 1, neg);  /* la ≥ 54: sh ≥ 1 */
    }
    /* Escala a para obter pelo menos 55 bits do quociente. */
    int s = lb + 55 - la;
    if (s < 0) s = 0;
    if (la + s <= 127) {
        snam_u128 a2 = a << s;
        snam_u128 q = a2 / den;
        int sticky = (a2 % den) != 0;
        return snam_rt_round(q, sticky, s, neg);
    }
    /* Quando a escala não cabe, normalize e extraia 55 bits do quociente. */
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

/*
 * den ≤ 2^53 (o caso comum: denominador constante pequeno), num ≠ 0.
 *
 * 1. Estima y ≈ |num|/den em double, sem desvios: |num| vai por conversões
 *    com sinal (a conversão de uint64 sem sinal tem um desvio no bit 63, que
 *    erra a previsão metade das vezes com dados aleatórios).
 * 2. y = m·2^k. O resto exato R = |num|·2^-k − m·den sai de uma
 *    multiplicação 64×64→128 e um deslocamento; não há divisão inteira.
 * 3. A estimativa tem erro relativo ≤ ~5·2^-53, logo |y − x| ≤ 5 ulp: R cabe
 *    com folga em int64 (|2R| ≤ 10·den < 2^57) e o passo de correção
 *    (−2…+2 ulp) sai de quatro comparações de 2R com ±U e ±3U, U = den.
 * Casos raros vão para snam_rt_q_exact: empate exato, estimativa a mais de
 * 2,5 ulp, troca de binada, x ≥ 2^52 (k ≥ 0).
 *
 * |num|·2^-k ≈ m·den < 2^107: o deslocamento não estoura.
 */
static inline __attribute__((always_inline)) double snam_rt_q_small_den(snam_i128 num, uint64_t d) {
    /* sinal sem desvio: com dados de sinal aleatório, um desvio aqui erra a
       previsão metade das vezes e custa mais que o resto da função */
    const snam_u128 smask = (snam_u128)(num >> 127);          /* 0 ou ~0 */
    const snam_u128 a = ((snam_u128)num ^ smask) - smask;
    const uint64_t sbit = (uint64_t)smask & (1ull << 63);
    const int neg = sbit != 0;
    const uint64_t ah = (uint64_t)(a >> 64), al = (uint64_t)a;   /* ah < 2^63 */
    /* Só conversões com sinal: al vai em duas metades (bit 0 à parte). */
    const double approx = (double)(int64_t)ah * 0x1p64 + ((double)(int64_t)(al >> 1) * 2.0 + (double)(al & 1));
    /* d é constante no código gerado: 1/d vira literal e some a divisão. */
    const double y = approx * (1.0 / (double)d);
    uint64_t bits;
    memcpy(&bits, &y, sizeof bits);
    const uint64_t m = (bits & ((1ull << 52) - 1)) | (1ull << 52);
    const int k = (int)(bits >> 52) - 1075;
    /* x ≥ 2^52 (k ≥ 0) é raro aqui: o caminho exato resolve. */
    if (__builtin_expect(k >= 0, 0)) return snam_rt_q_exact(a, d, neg);
    const snam_u128 md = (snam_u128)m * d;
    const int64_t r2 = (int64_t)((a << -k) - md) * 2;       /* 2R, exato */
    const int64_t u = (int64_t)d, u3 = 3 * (int64_t)d;
    const int step = (r2 > u) + (r2 > u3) - (r2 < -u) - (r2 < -u3);
    const uint64_t m2 = m + (uint64_t)(int64_t)step;
    const int64_t ar2 = r2 < 0 ? -r2 : r2;
    /* empate exato (2R = ±U ou ±3U), estimativa longe demais, troca de
       binada ou base de binada com resto negativo (vizinho a U/2) */
    const int bad = (ar2 == u) | (ar2 == u3) | (ar2 > 5 * (int64_t)d) |
                    ((m2 - (1ull << 52)) >= (1ull << 52)) | ((m == (1ull << 52)) & (r2 < 0));
    if (__builtin_expect(bad, 0)) return snam_rt_q_exact(a, d, neg);
    const uint64_t out = sbit | ((uint64_t)(k + 52 + 1023) << 52) | (m2 & ((1ull << 52) - 1));
    double r;
    memcpy(&r, &out, sizeof r);
    return r;
}

/*
 * Caminho em double-double para 2^53 < |num| < 2^104 e den ≤ 2^53.
 *
 * 1. num = H·2^53 + L com H = num >> 53 (com sinal) e L ∈ [0, 2^53): os dois
 *    são exatos em double. Um Fast2Sum dá num = s + e exatamente.
 * 2. 1/den = ih + il com erro relativo ~2^-106; com den constante os dois
 *    viram literais. y = RN(s·ih + (s·il + e·ih)), com s·ih exato (FMA ou
 *    produto de Dekker), tem erro relativo ~2^-104 antes do último
 *    arredondamento: y já é o double correto, salvo quando x cai a ~2^-51
 *    ulp de um ponto médio.
 * 3. Confirmação exata em inteiros de 64 bits: y = ±m·2^k com k < 0 e
 *    R = num·2^-k − (±m)·den. y está certo se |2R| < den. Como |R| ≤ ~den/2,
 *    a conta módulo 2^64 é exata.
 * Empate (|2R| = den), base de binada (m = 2^52) e |y| ≥ 2^52 vão para
 * snam_rt_q_small_den.
 *
 * Sem FMA o produto exato usa a divisão de Veltkamp. Isso só é seguro onde o
 * compilador não pode contrair a·b + c numa FMA, e no x86-64 sem __FMA__ não
 * há instrução para isso. Em outras arquiteturas sem FMA declarada fica o
 * caminho inteiro.
 */
#if defined(__FMA__) || defined(__ARM_FEATURE_FMA) || defined(__FP_FAST_FMA)
#define SNAM_RT_DD 1
#define SNAM_RT_DD_FMA 1
#elif defined(__x86_64__) || defined(__i386__)
#define SNAM_RT_DD 1
#endif

#ifdef SNAM_RT_DD
static inline __attribute__((always_inline)) double snam_rt_q_dd(snam_i128 num, uint64_t d) {
    const double dd = (double)d;
    const double ih = 1.0 / dd;
    const uint64_t nl = (uint64_t)num;
    const int64_t H = (int64_t)(num >> 53);               /* |H| < 2^52 */
    const double hd = (double)H, ld = (double)(int64_t)(nl & ((1ull << 53) - 1));
    const double A = hd * 0x1p53;                           /* exato */
    const double s = A + ld;
    const double e = ld - (s - A);                          /* Fast2Sum: |A| ≥ ld ou A = 0 */
#ifdef SNAM_RT_DD_FMA
    const double il = __builtin_fma(-ih, dd, 1.0) / dd;    /* resto exato do 1/d */
    const double y = __builtin_fma(s, ih, __builtin_fma(s, il, e * ih));
#else
    const double C = 134217729.0;                           /* 2^27 + 1 */
    const double dc = dd * C, dh = dc - (dc - dd), dl = dd - dh;
    const double ic = ih * C, ihh = ic - (ic - ih), ihl = ih - ihh;
    /* 1 − ih·d exato (Dekker) e il = esse resto / d */
    const double pq = ih * dd;
    const double pqe = ((ihh * dh - pq) + ihh * dl + ihl * dh) + ihl * dl;
    const double il = ((1.0 - pq) - pqe) / dd;
    /* s·ih = p + pe exato */
    const double p = s * ih;
    const double sc = s * C, sh = sc - (sc - s), sl = s - sh;
    const double pe = ((sh * ihh - p) + sh * ihl + sl * ihh) + sl * ihl;
    const double y = p + (pe + (s * il + e * ih));
#endif
    uint64_t bits;
    memcpy(&bits, &y, sizeof bits);
    const uint64_t mant = bits & ((1ull << 52) - 1);
    const int ex = (int)((bits >> 52) & 0x7ff);
    const int64_t sg = (int64_t)bits >> 63;                /* 0 ou −1 */
    const uint64_t ms = ((mant | (1ull << 52)) ^ (uint64_t)sg) - (uint64_t)sg;
    const unsigned sh2 = (unsigned)(1075 - ex) & 63;
    const uint64_t r2 = ((nl << sh2) - ms * d) * 2;        /* 2R mod 2^64 */
    const int bad = (ex >= 1075) | (mant == 0) | ((r2 + (d - 1)) >= 2 * d - 1);
    if (__builtin_expect(bad, 0)) return snam_rt_q_small_den(num, d);
    return y;
}
#endif

static inline __attribute__((always_inline)) double snam_rt_q_to_f64(snam_i128 num, snam_u128 den) {
    if (__builtin_expect(num == 0, 0)) return 0.0;
    if (den <= ((snam_u128)1 << 53)) {
        /* |num| ≤ 2^53: os dois são exatos em double e uma divisão IEEE já
           arredonda certo. Com dados homogêneos este desvio é bem previsto. */
        if ((snam_u128)(num + ((snam_i128)1 << 53)) <= ((snam_u128)1 << 54))
            return (double)(int64_t)num / (double)(uint64_t)den;
#ifdef SNAM_RT_DD
        if ((uint64_t)((uint64_t)(num >> 64) + (1ull << 40)) < (1ull << 41))  /* |num| < 2^104 */
            return snam_rt_q_dd(num, (uint64_t)den);
#endif
        return snam_rt_q_small_den(num, (uint64_t)den);
    }
    const int neg = num < 0;
    const snam_u128 a = neg ? (snam_u128)0 - (snam_u128)num : (snam_u128)num;
    return snam_rt_q_exact(a, den, neg);
}

#endif
