/* snam_rt_q_to_f64 contra MPFR (um único arredondamento de um racional exato). */
#include <mpfr.h>
#include "snam/rt.h"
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
    const snam_u128 wide = ((snam_u128)1 << 126) + 3;
    CHECK(snam_rt_q_to_f64(min, 1) == -0x1p127);
    CHECK(snam_rt_q_to_f64(min, 3) == ref(min, 3));
    CHECK(snam_rt_q_to_f64(min, wide) == ref(min, wide));
    /* empates exatos: (2^53 + 1)/1 → 2^53 (par); (2^53 + 3)/1 → 2^53 + 4 */
    CHECK(snam_rt_q_to_f64((snam_i128)((1ull << 53) + 1), 1) == 0x1p53);
    CHECK(snam_rt_q_to_f64((snam_i128)((1ull << 53) + 3), 1) == 0x1p53 + 4);
    CHECK(snam_rt_q_to_f64(-(snam_i128)((1ull << 53) + 1), 2) == -0x1p52);
    CHECK(snam_rt_q_to_f64(0, 7) == 0.0);
    printf("rt: %ld/%ld iguais ao MPFR\n", total - bad, total);
    CHECK(bad == 0);
    mpfr_free_cache();
    CHECK_DONE();
}
