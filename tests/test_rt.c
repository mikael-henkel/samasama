/* snam_rt_q_to_f64 contra MPFR (um único arredondamento de um racional exato). */
#include <mpfr.h>
#include "snam/rt.h"
#include "snam/rt_simd.h"
#include "check.h"

static uint64_t rng = 0x9e3779b97f4a7c15ull;
static uint64_t rnd(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }

static snam_u128 rbits(int bits) {
    snam_u128 v = ((snam_u128)rnd() << 64) | rnd();
    if (bits < 128) v &= (((snam_u128)1) << bits) - 1;
    return v;
}

static void to_mpz(mpz_t z, snam_u128 v) {
    const uint64_t words[2] = {(uint64_t)(v >> 64), (uint64_t)v};
    mpz_import(z, 2, 1, sizeof(words[0]), 0, 0, words);
}

static double ref(snam_i128 num, snam_u128 den) {
    mpq_t q;
    mpq_init(q);
    snam_u128 a = num < 0 ? (snam_u128)0 - (snam_u128)num : (snam_u128)num;
    to_mpz(mpq_numref(q), a);
    if (num < 0) mpz_neg(mpq_numref(q), mpq_numref(q));
    to_mpz(mpq_denref(q), den);
    mpq_canonicalize(q);
    mpfr_t m;
    mpfr_init2(m, 53);
    mpfr_set_q(m, q, MPFR_RNDN);
    double d = mpfr_get_d(m, MPFR_RNDN);
    mpfr_clear(m);
    mpq_clear(q);
    return d;
}

#if SNAM_RT_HAS_SIMD4
static SNAM_RT_TARGET_SIMD4 void check_simd4(const snam_i128 num[4], snam_u128 den, long *bad) {
    double out[4];
    snam_rt_q_to_f64x4(num, den, out);
    for (size_t i = 0; i < 4; i++) {
        double want = ref(num[i], den);
        if (memcmp(&out[i], &want, sizeof want) != 0) {
            if (*bad < 5) fprintf(stderr, "SIMD faixa %zu: %a != %a\n", i, out[i], want);
            (*bad)++;
        }
    }
}

static SNAM_RT_TARGET_SIMD4 void check_affine4(const int64_t input[4], int32_t mul,
                                             int64_t bias, snam_u128 den, long *bad) {
    double out[4];
    snam_rt_affine_f64x4(input, mul, bias, den, out);
    for (size_t i = 0; i < 4; i++) {
        const snam_i128 num = (snam_i128)input[i] * mul + bias;
        const double want = ref(num, den);
        if (memcmp(&out[i], &want, sizeof want) != 0) {
            if (*bad < 5) fprintf(stderr, "afim SIMD faixa %zu: %a != %a\n", i, out[i], want);
            (*bad)++;
        }
    }
}

static void test_affine4(void) {
    if (!snam_rt_has_simd4()) return;
    const int64_t cases[][4] = {
        {INT64_MIN, INT64_MAX, INT64_MIN + 1, INT64_MAX - 1},
        {0, 1, -1, 2},
        {INT64_C(0xffffffff), INT64_C(0x100000000), -INT64_C(0xffffffff), -INT64_C(0x100000000)},
        {INT64_C(0x20000000000000) - 1, INT64_C(0x20000000000000),
         -INT64_C(0x20000000000000) - 1, -INT64_C(0x20000000000000)},
    };
    const int32_t multipliers[] = {1, 3, 65536, INT32_MAX};
    const int64_t biases[] = {INT64_MIN, -1, 0, INT64_C(1) << 27, INT64_MAX};
    const snam_u128 denominators[] = {
        1, UINT64_C(3) << 27, (snam_u128)1 << 53,
        ((snam_u128)1 << 53) + 1, ((snam_u128)1 << 126) + 3,
    };
    long bad = 0, total = 0;
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        for (size_t j = 0; j < sizeof multipliers / sizeof multipliers[0]; j++) {
            for (size_t k = 0; k < sizeof biases / sizeof biases[0]; k++) {
                for (size_t l = 0; l < sizeof denominators / sizeof denominators[0]; l++) {
                    check_affine4(cases[i], multipliers[j], biases[k], denominators[l], &bad);
                    total += 4;
                }
            }
        }
    }
    for (int it = 0; it < 4096; it++) {
        int64_t input[4];
        for (size_t lane = 0; lane < 4; lane++) {
            const int64_t x = (int64_t)rbits(1 + (int)(rnd() % 63));
            input[lane] = (rnd() & 1) ? x : -x;
        }
        const int32_t mul = 1 + (int32_t)(rnd() % INT32_MAX);
        const int64_t mag = (int64_t)(rnd() >> 1);
        const int64_t bias = (rnd() & 1) ? mag : -mag;
        const snam_u128 den = 1 + rbits(1 + (int)(rnd() % 53));
        check_affine4(input, mul, bias, den, &bad);
        total += 4;
    }
    printf("rt afim SIMD4: %ld/%ld iguais ao MPFR bit a bit\n", total - bad, total);
    CHECK(bad == 0);
}

static void test_simd4(void) {
    if (!snam_rt_has_simd4()) return;
    const snam_i128 p53 = (snam_i128)1 << 53, p104 = (snam_i128)1 << 104;
    const snam_i128 min = SNAM_I128(0x8000000000000000ULL, 0);
    const snam_i128 max = SNAM_I128(0x7fffffffffffffffULL, UINT64_MAX);
    const snam_i128 cases[][4] = {
        {0, p53, -p53, INT64_C(-4294967297)},
        {p53 + 1, -(p53 + 3), p53 + 3, -(p53 + 1)},
        {p104 - 1, -p104, p104, -p104 + 1},
        {min, max, max - p53, min + p53},
        {0, -1, -(p53 + 1), max},
    };
    const snam_u128 denominators[] = {
        1, 3, UINT64_C(3) << 27, (snam_u128)p53 - 1, (snam_u128)p53,
        (snam_u128)p53 + 1, ((snam_u128)1 << 126) + 3,
    };
    long bad = 0, total = 0;
    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; i++) {
        for (size_t j = 0; j < sizeof denominators / sizeof denominators[0]; j++) {
            check_simd4(cases[i], denominators[j], &bad);
            total += 4;
        }
    }

    /* Empates com quociente abaixo de 2^52 e numerador acima de 2^53. */
    const snam_i128 midpoint = ((snam_i128)(UINT64_C(1) << 53) + 1) * 3;
    const snam_i128 ties[4] = {midpoint - 1, midpoint, midpoint + 1, -(midpoint + 6)};
    for (unsigned e = 1; e < 50; e++) {
        check_simd4(ties, (snam_u128)3 << (e + 1), &bad);
        total += 4;
    }

    /* Grupos homogêneos exercitam os caminhos rápidos. Mistos testam o fallback. */
    for (int it = 0; it < 4096; it++) {
        snam_i128 narrow[4], extended[4], mixed[4];
        for (size_t lane = 0; lane < 4; lane++) {
            const snam_i128 n = (snam_i128)rbits(1 + (int)(rnd() % 53));
            const snam_i128 w = (snam_i128)rbits(54 + (int)(rnd() % 51));
            const snam_i128 m = (snam_i128)rbits(1 + (int)(rnd() % 127));
            narrow[lane] = (rnd() & 1) ? n : -n;
            extended[lane] = (rnd() & 1) ? w : -w;
            mixed[lane] = (rnd() & 1) ? m : -m;
        }
        const snam_u128 den = 1 + rbits(1 + (int)(rnd() % 53));
        check_simd4(narrow, den, &bad);
        check_simd4(extended, den, &bad);
        check_simd4(mixed, den, &bad);
        total += 12;
    }
    printf("rt SIMD4: %ld/%ld iguais ao MPFR bit a bit\n", total - bad, total);
    CHECK(bad == 0);
}
#endif

int main(void) {
    long bad = 0, total = 0;
    for (int it = 0; it < 300000; it++) {
        int na = 1 + (int)(rnd() % 127), nb = 1 + (int)(rnd() % 127);
        snam_u128 a = rbits(na), d = rbits(nb);
        if (rnd() % 8 == 0) d = ((snam_u128)1) << (rnd() % 127);          /* potência de 2 */
        if (rnd() % 16 == 0) { a = rbits(54); d = 3; }                    /* perto de empates */
        if (!d) d = 1;
        if (a >> 127) a >>= 1;
        if (d >> 127) d >>= 1;
        snam_i128 num = (rnd() & 1) ? -(snam_i128)a : (snam_i128)a;
        double got = snam_rt_q_to_f64(num, d), want = ref(num, d);
        total++;
        if (got != want) {
            if (bad < 5) fprintf(stderr, "num bits %d den bits %d: %a != %a\n", na, nb, got, want);
            bad++;
        }
    }
    /* A estimativa cai exatamente em 2^10, mas o racional está um terço
       de ulp abaixo, além do ponto médio com o vizinho inferior. */
    const snam_i128 n = 13510798882111487LL;
    const snam_u128 d = 13194139533312ULL;
    CHECK(ref(n, d) == 0x1.fffffffffffffp+9);
    CHECK(snam_rt_q_to_f64(n, d) == ref(n, d));
    CHECK(snam_rt_q_to_f64(-n, d) == ref(-n, d));
    for (int e = 1; e <= 51; e++) {
        const snam_u128 den = (snam_u128)3 << (52 - e);
        const snam_i128 center = (snam_i128)(den << e);
        for (int delta = -4; delta <= 4; delta++) {
            CHECK(snam_rt_q_to_f64(center + delta, den) == ref(center + delta, den));
        }
    }

    const snam_i128 min = SNAM_I128(0x8000000000000000ULL, 0);
    const snam_i128 max = SNAM_I128(0x7fffffffffffffffULL, UINT64_MAX);
    const snam_u128 wide = ((snam_u128)1 << 126) + 3;
    CHECK(snam_rt_q_to_f64(min, 1) == -0x1p127);
    CHECK(snam_rt_q_to_f64(min, 3) == ref(min, 3));
    CHECK(snam_rt_q_to_f64(min, wide) == ref(min, wide));
    CHECK(snam_rt_q_to_f64(max, 3) == ref(max, 3));
    CHECK(snam_rt_q_to_f64(max - ((snam_i128)1 << 52), 1) ==
          ref(max - ((snam_i128)1 << 52), 1));
    /* empates exatos: (2^53 + 1)/1 → 2^53 (par); (2^53 + 3)/1 → 2^53 + 4 */
    CHECK(snam_rt_q_to_f64((snam_i128)((1ull << 53) + 1), 1) == 0x1p53);
    CHECK(snam_rt_q_to_f64((snam_i128)((1ull << 53) + 3), 1) == 0x1p53 + 4);
    CHECK(snam_rt_q_to_f64(-(snam_i128)((1ull << 53) + 1), 2) == -0x1p52);
    CHECK(snam_rt_q_to_f64(0, 7) == 0.0);
    /* Perto dos pontos médios: num ≈ d·(2m+1)·2^(k-1) ± δ com d ≤ 2^53 e
       k < 0, o caminho rápido do denominador pequeno. Inclui m = 2^52 e
       m = 2^53 − 1 (bordas de binada). */
    {
        mpz_t z, t;
        mpz_inits(z, t, NULL);
        for (int it = 0; it < 200000; it++) {
            uint64_t dm = 1 + (rnd() >> (11 + rnd() % 50));
            uint64_t m = (1ull << 52) | (rnd() >> 12);
            int pick = (int)(rnd() % 8);
            if (pick == 0) m = 1ull << 52;
            if (pick == 1) m = (1ull << 53) - 1;
            int k = -(int)(1 + rnd() % 60);
            /* z = d·(2m+1)·2^(k-1)·... como inteiro: d·(2m+1) >> (1-k) */
            mpz_set_ui(z, (unsigned long)dm);
            mpz_mul_ui(z, z, (unsigned long)(2 * m + 1));
            if (rnd() & 1) mpz_fdiv_q_2exp(z, z, (unsigned long)(1 - k));
            else mpz_cdiv_q_2exp(z, z, (unsigned long)(1 - k));
            mpz_add_ui(z, z, 8);
            mpz_sub_ui(z, z, (unsigned long)(rnd() % 17));
            if (mpz_sgn(z) <= 0 || mpz_sizeinbase(z, 2) > 126) continue;
            uint64_t w[2] = {0, 0};
            size_t cnt = 0;
            mpz_export(w, &cnt, -1, sizeof w[0], 0, 0, z);
            snam_i128 num = (snam_i128)(((snam_u128)w[1] << 64) | w[0]);
            if (rnd() & 1) num = -num;
            double got = snam_rt_q_to_f64(num, dm), want = ref(num, dm);
            total++;
            if (got != want) {
                if (bad < 10) fprintf(stderr, "meio: d=%llu m=%llu k=%d: %a != %a\n",
                                      (unsigned long long)dm, (unsigned long long)m, k, got, want);
                bad++;
            }
        }
        mpz_clears(z, t, NULL);
    }
    /* Caminho double-double: 2^53 < |num| < 2^104, perto de pontos médios
       e em empates exatos (δ = 0 com num múltiplo exato). */
    {
        mpz_t z;
        mpz_init(z);
        for (int it = 0; it < 300000; it++) {
            int dbits = 1 + (int)(rnd() % 53);
            uint64_t dm = (uint64_t)rbits(dbits);
            if (!dm) dm = 1;
            if (rnd() % 4 == 0) dm = 3ull << (rnd() % 50);
            uint64_t m = (1ull << 52) | (rnd() >> 12);
            int pick = (int)(rnd() % 8);
            if (pick == 0) m = 1ull << 52;
            if (pick == 1) m = (1ull << 53) - 1;
            int target = 54 + (int)(rnd() % 50);           /* bits de num */
            int k = target - dbits - 53;
            if (k >= 0) k = -1;
            if (k < -60) k = -60;
            mpz_set_ui(z, (unsigned long)dm);
            mpz_mul_ui(z, z, (unsigned long)(2 * m + 1));
            if (rnd() & 1) mpz_fdiv_q_2exp(z, z, (unsigned long)(1 - k));
            else mpz_cdiv_q_2exp(z, z, (unsigned long)(1 - k));
            if (rnd() % 4) { mpz_add_ui(z, z, 3); mpz_sub_ui(z, z, (unsigned long)(rnd() % 7)); }
            if (mpz_sgn(z) <= 0 || mpz_sizeinbase(z, 2) > 126) continue;
            uint64_t w[2] = {0, 0};
            size_t cnt = 0;
            mpz_export(w, &cnt, -1, sizeof w[0], 0, 0, z);
            snam_i128 num = (snam_i128)(((snam_u128)w[1] << 64) | w[0]);
            if (rnd() & 1) num = -num;
            double got = snam_rt_q_to_f64(num, dm), want = ref(num, dm);
            total++;
            if (got != want) {
                if (bad < 10) fprintf(stderr, "dd: d=%llu m=%llu k=%d: %a != %a\n",
                                      (unsigned long long)dm, (unsigned long long)m, k, got, want);
                bad++;
            }
        }
        mpz_clear(z);
    }
    printf("rt: %ld/%ld iguais ao MPFR\n", total - bad, total);
    CHECK(bad == 0);
#if SNAM_RT_HAS_SIMD4
    test_simd4();
    test_affine4();
#endif
    mpfr_free_cache();
    CHECK_DONE();
}
