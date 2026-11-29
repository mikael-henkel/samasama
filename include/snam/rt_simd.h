/* Projeção racional em quatro vias, com o mesmo contrato de snam/rt.h. */
#ifndef SNAM_RT_SIMD_H
#define SNAM_RT_SIMD_H

#include "snam/rt.h"

#if !defined(SNAM_RT_DISABLE_SIMD4) && defined(__x86_64__) && \
    (defined(__GNUC__) || defined(__clang__))

#include <immintrin.h>

#define SNAM_RT_HAS_SIMD4 1
#define SNAM_RT_TARGET_SIMD4 __attribute__((target("avx2,fma")))

static inline int snam_rt_has_simd4(void) {
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
}

/* Cada metade de 32 bits é colocada na mantissa de uma potência de dois.
 * Depois de retirar os vieses, só a soma final pode arredondar. */
static inline SNAM_RT_TARGET_SIMD4 __m256d snam_rt_i64x4_to_f64(__m256i x) {
    const __m256i lo = _mm256_blend_epi32(
        _mm256_set1_epi64x(INT64_C(0x4330000000000000)), x, 0x55);
    const __m256i hi = _mm256_xor_si256(_mm256_srli_epi64(x, 32),
        _mm256_set1_epi64x(INT64_C(0x4530000080000000)));
    const __m256d bias = _mm256_set1_pd(0x1p84 + 0x1p63 + 0x1p52);
    return _mm256_add_pd(_mm256_sub_pd(_mm256_castsi256_pd(hi), bias),
                         _mm256_castsi256_pd(lo));
}

/* Produto módulo 2^64. A metade alta de a*b não entra no resto escalado. */
static inline SNAM_RT_TARGET_SIMD4 __m256i snam_rt_mulu64x4(__m256i a, uint64_t b) {
    const __m256i b_low = _mm256_set1_epi64x((long long)(uint32_t)b);
    const __m256i product = _mm256_mul_epu32(a, b_low);
    __m256i cross = _mm256_mul_epu32(_mm256_srli_epi64(a, 32), b_low);
    if (b >> 32) {
        const __m256i b_high = _mm256_set1_epi64x((long long)(b >> 32));
        cross = _mm256_add_epi64(cross, _mm256_mul_epu32(a, b_high));
    }
    return _mm256_add_epi64(product, _mm256_slli_epi64(cross, 32));
}

/* O caso comum fica nos registradores. Só as vias rejeitadas pela prova
 * precisam reconstruir o numerador escalar. */
static SNAM_RT_TARGET_SIMD4 __attribute__((noinline, unused))
void snam_rt_repair4(__m256i lo, __m256i hi, snam_u128 den, double out[4], unsigned repair) {
    uint64_t lows[4], highs[4];
    memcpy(lows, &lo, sizeof lows);
    memcpy(highs, &hi, sizeof highs);
    while (repair) {
        const unsigned lane = (unsigned)__builtin_ctz(repair);
        out[lane] = snam_rt_q_to_f64(SNAM_I128(highs[lane], lows[lane]), den);
        repair &= repair - 1;
    }
}

static inline SNAM_RT_TARGET_SIMD4 __attribute__((always_inline))
void snam_rt_project4(__m256i lo, __m256i hi, snam_u128 den, double out[4]) {
    const int64_t exact_limit = INT64_C(1) << 53;
    if (den > (snam_u128)exact_limit) {
        snam_rt_repair4(lo, hi, den, out, 15u);
        return;
    }

    const __m256i zero = _mm256_setzero_si256();
    const __m256i sign = _mm256_cmpgt_epi64(zero, lo);
    const __m256i in_range = _mm256_cmpeq_epi64(hi, sign);
    const __m256i outside = _mm256_or_si256(
        _mm256_cmpgt_epi64(lo, _mm256_set1_epi64x(exact_limit)),
        _mm256_cmpgt_epi64(_mm256_set1_epi64x(-exact_limit), lo));
    const __m256i narrow = _mm256_andnot_si256(outside, in_range);
    const uint64_t d = (uint64_t)den;
    const double dd = (double)d;
    if (_mm256_movemask_pd(_mm256_castsi256_pd(narrow)) == 15) {
        const __m256d quotient = _mm256_div_pd(snam_rt_i64x4_to_f64(lo), _mm256_set1_pd(dd));
        _mm256_storeu_pd(out, quotient);
        return;
    }

    /* Double-double com a mesma decomposição do runtime escalar.
     * Quando |num| <= 2^104, h e l são inteiros que cabem em f64 exato. */
    const __m256i mask52 = _mm256_set1_epi64x((INT64_C(1) << 52) - 1);
    const __m256i mask53 = _mm256_set1_epi64x(exact_limit - 1);
    const __m256i h = _mm256_or_si256(_mm256_slli_epi64(hi, 11), _mm256_srli_epi64(lo, 53));
    const __m256d l = snam_rt_i64x4_to_f64(_mm256_and_si256(lo, mask53));
    const __m256d a = _mm256_mul_pd(snam_rt_i64x4_to_f64(h), _mm256_set1_pd(0x1p53));
    const __m256d sum = _mm256_add_pd(a, l);
    const __m256d error = _mm256_sub_pd(l, _mm256_sub_pd(sum, a));
    const double inv = 1.0 / dd;
    const double inv_error = __builtin_fma(-inv, dd, 1.0) / dd;
    const __m256d dh = _mm256_set1_pd(inv);
    const __m256d dl = _mm256_set1_pd(inv_error);
    const __m256d y = _mm256_fmadd_pd(sum, dh, _mm256_fmadd_pd(sum, dl, _mm256_mul_pd(error, dh)));

    /* Valida y = ±m·2^k calculando 2R = 2·(num·2^-k - (±m)·den).
     * A conta módulo 2^64 basta quando o erro da estimativa é pequeno e
     * k < 0. Empates e bordas de binada usam a projeção escalar. */
    const __m256i bits = _mm256_castpd_si256(y);
    const __m256i mantissa = _mm256_and_si256(bits, mask52);
    const __m256i exponent = _mm256_and_si256(_mm256_srli_epi64(bits, 52),
                                              _mm256_set1_epi64x(0x7ff));
    const __m256i shift = _mm256_sub_epi64(_mm256_set1_epi64x(1075), exponent);
    const __m256i y_sign = _mm256_cmpgt_epi64(zero, bits);
    const __m256i m = _mm256_or_si256(mantissa, _mm256_set1_epi64x(INT64_C(1) << 52));
    const __m256i signed_m = _mm256_sub_epi64(_mm256_xor_si256(m, y_sign), y_sign);
    const __m256i scaled = _mm256_sllv_epi64(lo, shift);
    const __m256i residual = _mm256_slli_epi64(
        _mm256_sub_epi64(scaled, snam_rt_mulu64x4(signed_m, d)), 1);

    const __m256i valid_hi = _mm256_cmpgt_epi64(_mm256_set1_epi64x((INT64_C(1) << 40)), hi);
    const __m256i valid_lo = _mm256_cmpgt_epi64(hi, _mm256_set1_epi64x(-(INT64_C(1) << 40) - 1));
    const __m256i valid_shift = _mm256_and_si256(_mm256_cmpgt_epi64(shift, zero),
                                                 _mm256_cmpgt_epi64(_mm256_set1_epi64x(64), shift));
    const __m256i valid_mantissa = _mm256_cmpgt_epi64(mantissa, zero);
    const __m256i valid_residual = _mm256_and_si256(
        _mm256_cmpgt_epi64(_mm256_set1_epi64x((long long)d), residual),
        _mm256_cmpgt_epi64(residual, _mm256_set1_epi64x(-(long long)d)));
    const __m256i valid = _mm256_and_si256(_mm256_and_si256(valid_hi, valid_lo),
        _mm256_and_si256(valid_shift, _mm256_and_si256(valid_mantissa, valid_residual)));
    /* Vias com |num| <= 2^53 num grupo misto usam a divisão IEEE, que já
       arredonda certo, em vez de voltar ao escalar. Sem desvio: com
       magnitudes misturadas ele erraria a previsão com frequência. */
    const __m256d quotient = _mm256_div_pd(snam_rt_i64x4_to_f64(lo), _mm256_set1_pd(dd));
    const __m256i accepted = _mm256_or_si256(valid, narrow);
    const unsigned repair = (unsigned)_mm256_movemask_pd(_mm256_castsi256_pd(accepted)) ^ 15u;
    _mm256_storeu_pd(out, _mm256_blendv_pd(y, quotient, _mm256_castsi256_pd(narrow)));
    if (__builtin_expect(repair != 0, 0)) snam_rt_repair4(lo, hi, den, out, repair);
}

/* Chamar só após snam_rt_has_simd4(). O denominador é comum aos quatro
 * numeradores. Casos que precisam de mais precisão usam o caminho escalar. */
static inline SNAM_RT_TARGET_SIMD4 __attribute__((always_inline))
void snam_rt_q_to_f64x4(const snam_i128 num[4], snam_u128 den, double out[4]) {
    __m256i first, second;
    memcpy(&first, num, sizeof first);
    memcpy(&second, num + 2, sizeof second);
    const __m256i lo = _mm256_permute4x64_epi64(_mm256_unpacklo_epi64(first, second),
                                              _MM_SHUFFLE(3, 1, 2, 0));
    const __m256i hi = _mm256_permute4x64_epi64(_mm256_unpackhi_epi64(first, second),
                                              _MM_SHUFFLE(3, 1, 2, 0));
    snam_rt_project4(lo, hi, den, out);
}

/* Máscara da passagem de 2^64 em uma soma sem sinal. */
static inline SNAM_RT_TARGET_SIMD4 __m256i snam_rt_carry4(__m256i a, __m256i sum) {
    const __m256i sign = _mm256_set1_epi64x(INT64_MIN);
    return _mm256_cmpgt_epi64(_mm256_xor_si256(a, sign), _mm256_xor_si256(sum, sign));
}

/* Calcula o inteiro mul*x + bias sem arredondamento nas quatro vias.
 * O multiplicador precisa ser positivo. Chamar só após snam_rt_has_simd4(). */
static inline SNAM_RT_TARGET_SIMD4 __attribute__((always_inline))
void snam_rt_affine_f64x4(const int64_t in[4], int32_t mul, int64_t bias, snam_u128 den, double out[4]) {
    __m256i x;
    memcpy(&x, in, sizeof x);
    const __m256i zero = _mm256_setzero_si256();
    __m256i lo, hi;
    if (mul == 1) {
        lo = x;
        hi = _mm256_cmpgt_epi64(zero, x);
    } else {
        const __m256i factor = _mm256_set1_epi64x(mul);
        const __m256i low_product = _mm256_mul_epu32(x, factor);
        const __m256i high_product = _mm256_mul_epi32(_mm256_srli_epi64(x, 32), factor);
        lo = _mm256_add_epi64(low_product, _mm256_slli_epi64(high_product, 32));
        hi = _mm256_blend_epi32(_mm256_srli_epi64(high_product, 32),
                                _mm256_srai_epi32(high_product, 31), 0xaa);
        hi = _mm256_sub_epi64(hi, snam_rt_carry4(low_product, lo));
    }
    if (bias) {
        const __m256i biased = _mm256_add_epi64(lo, _mm256_set1_epi64x(bias));
        hi = _mm256_add_epi64(hi, _mm256_set1_epi64x(bias < 0 ? -1 : 0));
        hi = _mm256_sub_epi64(hi, snam_rt_carry4(lo, biased));
        lo = biased;
    }
    snam_rt_project4(lo, hi, den, out);
}

#else

static inline int snam_rt_has_simd4(void) { return 0; }

#endif
#endif
