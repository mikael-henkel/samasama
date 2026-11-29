#include <fenv.h>
#include <math.h>
#include <string.h>
#include <mpfr.h>
#include "snam/snam.h"
#include "check.h"

/* Referência independente: MPFR com 2000 bits e um único arredondamento. */
static double ref_sqrt2_minus(double d) {
    mpfr_t a, b;
    mpfr_inits2(2000, a, b, (mpfr_ptr)0);
    mpfr_sqrt_ui(a, 2, MPFR_RNDN);
    mpfr_set_d(b, d, MPFR_RNDN);
    mpfr_sub(a, a, b, MPFR_RNDN);
    double r = mpfr_get_d(a, MPFR_RNDN);
    mpfr_clears(a, b, (mpfr_ptr)0);
    return r;
}

static void check_rounding_modes(const snam_num *x) {
    const int saved = fegetround();
    const int modes[] = {FE_UPWARD, FE_DOWNWARD};
    for (size_t i = 0; i < sizeof modes / sizeof modes[0]; i++) {
        double d = 0.0;
        float f = 0.0f;
        CHECK(fesetround(modes[i]) == 0);
        CHECK_OK(snam_num_to_double(&d, x));
        CHECK(d == 0x1.5555555555555p-2);
        CHECK_OK(snam_num_to_float(&f, x));
        CHECK(f == 0x1.555556p-2f);
        CHECK(fegetround() == modes[i]);
    }
    CHECK(fesetround(saved) == 0);
}

static void check_underflow_sign(snam_num *x, snam_num *y) {
    mpfr_t lower;
    mpq_t q;
    mpfr_init2(lower, 192);
    mpq_init(q);

    /* O valor é positivo, mas o primeiro intervalo cruza zero. */
    mpfr_sqrt_ui(lower, 2, MPFR_RNDD);
    mpfr_get_q(q, lower);
    CHECK_OK(snam_num_set_sqrt2(x));
    CHECK_OK(snam_num_set_mpq(y, q));
    CHECK_OK(snam_num_sub(x, x, y));
    mpq_set_ui(q, 1, 1);
    mpq_div_2exp(q, q, 1100);
    CHECK_OK(snam_num_set_mpq(y, q));
    CHECK_OK(snam_num_mul(x, x, y));

    double d = 1.0;
    float f = 1.0f;
    CHECK_OK(snam_num_to_double(&d, x));
    CHECK(d == 0.0 && !signbit(d));
    CHECK_OK(snam_num_to_float(&f, x));
    CHECK(f == 0.0f && !signbit(f));

    CHECK_OK(snam_num_neg(x, x));
    CHECK_OK(snam_num_to_double(&d, x));
    CHECK(d == 0.0 && signbit(d));
    CHECK_OK(snam_num_to_float(&f, x));
    CHECK(f == 0.0f && signbit(f));

    mpq_clear(q);
    mpfr_clear(lower);
}

int main(void) {
    snam_num x, y;
    snam_num_init(&x); snam_num_init(&y);
    double d;
    float f;

    snam_num_set_q(&x, 1, 3);
    CHECK_OK(snam_num_to_double(&d, &x)); CHECK(d == 1.0 / 3.0);
    CHECK_OK(snam_num_to_float(&f, &x));  CHECK(f == 1.0f / 3.0f);
    check_rounding_modes(&x);

    snam_num_set_sqrt2(&x);
    CHECK_OK(snam_num_to_double(&d, &x)); CHECK(d == sqrt(2.0));  /* sqrt IEEE é correto */
    snam_num_set_sqrt3(&x);
    CHECK_OK(snam_num_to_double(&d, &x)); CHECK(d == sqrt(3.0));
    snam_num_set_pi(&x);
    CHECK_OK(snam_num_to_double(&d, &x)); CHECK(d == 0x1.921fb54442d18p+1);
    snam_num_set_e(&x);
    CHECK_OK(snam_num_to_double(&d, &x)); CHECK(d == 0x1.5bf0a8b145769p+1);

    /* π^-1 */
    snam_num_set_pi(&x);
    CHECK_OK(snam_num_pow_si(&x, &x, -1));
    CHECK_OK(snam_num_to_double(&d, &x)); CHECK(d == 0x1.45f306dc9c883p-2);

    /* Cancelamento: √2 − fl(√2) é minúsculo; o arredondamento ainda é correto. */
    {
        mpq_t q;
        mpq_init(q);
        mpq_set_d(q, sqrt(2.0));
        snam_num_set_mpq(&y, q);
        snam_num_set_sqrt2(&x);
        snam_num_sub(&x, &x, &y);
        CHECK_OK(snam_num_to_double(&d, &x));
        CHECK(d == ref_sqrt2_minus(sqrt(2.0)));
        CHECK(d != 0.0 && fabs(d) < 1e-16);
        mpq_clear(q);
    }

    /* Subnormal com empate exato: 1,5·2^-1074 → par → 2·2^-1074 */
    {
        mpq_t q;
        mpq_init(q);
        mpz_set_ui(mpq_numref(q), 3);
        mpz_ui_pow_ui(mpq_denref(q), 2, 1075);
        snam_num_set_mpq(&x, q);
        CHECK_OK(snam_num_to_double(&d, &x));
        CHECK(d == 0x1p-1073);
        mpq_clear(q);
    }

    /* Empate normal: 1 + 2^-53 → 1 (par); 1 + 3·2^-53 → 1 + 2^-51 */
    {
        mpq_t q;
        mpq_init(q);
        mpz_ui_pow_ui(mpq_denref(q), 2, 53);
        mpz_add_ui(mpq_numref(q), mpq_denref(q), 1);
        snam_num_set_mpq(&x, q);
        CHECK_OK(snam_num_to_double(&d, &x)); CHECK(d == 1.0);
        mpz_add_ui(mpq_numref(q), mpq_denref(q), 3);
        snam_num_set_mpq(&x, q);
        CHECK_OK(snam_num_to_double(&d, &x)); CHECK(d == 1.0 + 0x1p-51);
        mpq_clear(q);
    }

    /* Negativo misto: 1/3 − √2·π */
    {
        snam_num a, b;
        snam_num_init(&a); snam_num_init(&b);
        snam_num_set_sqrt2(&a); snam_num_set_pi(&b);
        snam_num_mul(&a, &a, &b);
        snam_num_set_q(&b, 1, 3);
        snam_num_sub(&x, &b, &a);
        CHECK_OK(snam_num_to_double(&d, &x));
        mpfr_t m, t;
        mpfr_inits2(2000, m, t, (mpfr_ptr)0);
        mpfr_sqrt_ui(m, 2, MPFR_RNDN); mpfr_const_pi(t, MPFR_RNDN);
        mpfr_mul(m, m, t, MPFR_RNDN);
        mpfr_set_ui(t, 1, MPFR_RNDN); mpfr_div_ui(t, t, 3, MPFR_RNDN);
        mpfr_sub(m, t, m, MPFR_RNDN);
        CHECK(d == mpfr_get_d(m, MPFR_RNDN));
        mpfr_clears(m, t, (mpfr_ptr)0);
        snam_num_clear(&a); snam_num_clear(&b);
    }

    check_underflow_sign(&x, &y);

    snam_num_set_zero(&x);
    CHECK_OK(snam_num_to_double(&d, &x)); CHECK(d == 0.0);

    snam_num_clear(&x); snam_num_clear(&y);
    mpfr_free_cache();
    CHECK_DONE();
}
