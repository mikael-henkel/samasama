#include <string.h>
#include "snam/snam.h"
#include "check.h"

static snam_num N(const char *s) { snam_num x; snam_num_init(&x); snam_num_set_str(&x, s); return x; }

int main(void) {
    snam_num a, b, r, s2, s3, pi, e, one;
    snam_num_init(&a); snam_num_init(&b); snam_num_init(&r); snam_num_init(&one);
    snam_num_init(&s2); snam_num_init(&s3); snam_num_init(&pi); snam_num_init(&e);
    snam_num_set_sqrt2(&s2); snam_num_set_sqrt3(&s3); snam_num_set_pi(&pi); snam_num_set_e(&e);
    snam_num_set_si(&one, 1);

    /* 0,1 + 0,2 = 3/10 no modo exato */
    a = N("0.1"); b = N("0.2");
    CHECK_OK(snam_num_add(&r, &a, &b));
    CHECK_STR(&r, SNAM_FMT_ASCII, "3/10");

    /* parser */
    snam_num_clear(&a); a = N("-7/21");
    CHECK_STR(&a, SNAM_FMT_ASCII, "-1/3");
    CHECK(snam_num_set_str(&a, "1/0") == SNAM_EDIVZERO);
    CHECK(snam_num_set_str(&a, "1.2.3") == SNAM_EPARSE);
    CHECK(snam_num_set_str(&a, "") == SNAM_EPARSE);
    CHECK(snam_num_set_str(&a, "abc") == SNAM_EPARSE);
    CHECK_OK(snam_num_set_str(&a, " 12.500 "));
    CHECK_STR(&a, SNAM_FMT_ASCII, "25/2");

    /* √2·√2 = 2, √2·√3 = √6, π − π = 0 */
    CHECK_OK(snam_num_mul(&r, &s2, &s2));
    CHECK_STR(&r, SNAM_FMT_ASCII, "2");
    CHECK(snam_num_is_rational(&r));
    CHECK_OK(snam_num_mul(&r, &s2, &s3));
    CHECK_STR(&r, SNAM_FMT_UTF8, "√2·√3");
    CHECK_OK(snam_num_sub(&r, &pi, &pi));
    CHECK(snam_num_is_zero(&r));

    /* (3 + 2√2)(3 − 2√2) = 1 */
    snam_num two_s2, p, q;
    snam_num_init(&two_s2); snam_num_init(&p); snam_num_init(&q);
    snam_num_set_si(&a, 2);
    snam_num_mul(&two_s2, &a, &s2);
    snam_num_set_si(&a, 3);
    snam_num_add(&p, &a, &two_s2);
    snam_num_sub(&q, &a, &two_s2);
    CHECK_STR(&p, SNAM_FMT_UTF8, "3 + 2·√2");
    CHECK_OK(snam_num_mul(&r, &p, &q));
    CHECK(snam_num_equal(&r, &one));

    /* aliasing: dst == operando */
    CHECK_OK(snam_num_mul(&p, &p, &p));         /* (3+2√2)² = 17 + 12√2 */
    CHECK_STR(&p, SNAM_FMT_ASCII, "17 + 12*sqrt2");

    /* inverso em Q(√2, √3): x · (1/x) = 1 */
    snam_num x, ix;
    snam_num_init(&x); snam_num_init(&ix);
    snam_num_add(&x, &one, &s2);
    snam_num_add(&x, &x, &s3);                  /* 1 + √2 + √3 */
    CHECK_OK(snam_num_inv(&ix, &x));
    CHECK_OK(snam_num_mul(&r, &x, &ix));
    CHECK(snam_num_equal(&r, &one));

    /* monômio transcendente: 1/(2π) = (1/2)·π^-1 */
    snam_num_set_si(&a, 2);
    snam_num_mul(&x, &a, &pi);
    CHECK_OK(snam_num_inv(&ix, &x));
    CHECK_STR(&ix, SNAM_FMT_ASCII, "1/2*pi^-1");
    /* (√2·π + √3·π)⁻¹ também é exato: fator comum π */
    snam_num_mul(&a, &s2, &pi);
    snam_num_mul(&b, &s3, &pi);
    snam_num_add(&x, &a, &b);
    CHECK_OK(snam_num_inv(&ix, &x));
    CHECK_OK(snam_num_mul(&r, &x, &ix));
    CHECK(snam_num_equal(&r, &one));

    /* 1/(1 + π) não tem forma canônica; 1/0 é erro */
    snam_num_add(&x, &one, &pi);
    CHECK(snam_num_inv(&ix, &x) == SNAM_ENOTREPR);
    snam_num_set_zero(&x);
    CHECK(snam_num_inv(&ix, &x) == SNAM_EDIVZERO);

    /* potências: (√2)^5 = 4√2, (√2)^-2 = 1/2, e^3·e^-3 = 1 */
    CHECK_OK(snam_num_pow_si(&r, &s2, 5));
    CHECK_STR(&r, SNAM_FMT_ASCII, "4*sqrt2");
    CHECK_OK(snam_num_pow_si(&r, &s2, -2));
    CHECK_STR(&r, SNAM_FMT_ASCII, "1/2");
    CHECK_OK(snam_num_pow_si(&a, &e, 3));
    CHECK_OK(snam_num_pow_si(&b, &e, -3));
    CHECK_OK(snam_num_mul(&r, &a, &b));
    CHECK(snam_num_equal(&r, &one));
    CHECK_OK(snam_num_pow_si(&r, &pi, 0));
    CHECK(snam_num_equal(&r, &one));

    /* estouro de expoente é erro, não wrap */
    CHECK_OK(snam_num_pow_si(&a, &pi, 32767));
    CHECK(snam_num_mul(&r, &a, &pi) == SNAM_ERANGE);

    /* forma canônica: a ordem das somas não importa */
    snam_num_add(&a, &pi, &s2);
    snam_num_add(&a, &a, &one);
    snam_num_add(&b, &one, &s2);
    snam_num_add(&b, &b, &pi);
    CHECK(snam_num_equal(&a, &b));

    snam_num *all[] = {&a, &b, &r, &s2, &s3, &pi, &e, &one, &two_s2, &p, &q, &x, &ix};
    for (size_t i = 0; i < sizeof all / sizeof *all; i++) snam_num_clear(all[i]);
    CHECK_DONE();
}
