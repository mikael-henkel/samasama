/* Fronteiras do caminho de 64 bits e limites de tamanho. */
#include <limits.h>
#include <string.h>
#include "snam/snam.h"
#include "check.h"

static void set_dec(snam_num *x, const char *s) { snam_num_set_str(x, s); }

int main(void) {
    snam_num a, b, r, ref;
    snam_num_init(&a); snam_num_init(&b); snam_num_init(&r); snam_num_init(&ref);

    /* INT64_MAX + 1 sai da forma pequena e volta quando cabe de novo */
    snam_num_set_si(&a, LONG_MAX);
    snam_num_set_si(&b, 1);
    CHECK_OK(snam_num_add(&r, &a, &b));
    CHECK_STR(&r, SNAM_FMT_ASCII, "9223372036854775808");
    CHECK(r.t[0].c.big == 1);
    CHECK_OK(snam_num_sub(&r, &r, &b));
    CHECK(r.t[0].c.big == 0);
    CHECK(snam_num_equal(&r, &a));          /* mesma representação canônica */

    /* LONG_MIN não pode ser pequeno (a negação estouraria) */
    snam_num_set_si(&a, LONG_MIN);
    CHECK(a.t[0].c.big == 1);
    CHECK_STR(&a, SNAM_FMT_ASCII, "-9223372036854775808");
    CHECK_OK(snam_num_neg(&r, &a));
    CHECK_STR(&r, SNAM_FMT_ASCII, "9223372036854775808");

    /* produto que estoura 64 bits: (2^62)·(2^62)·√2·√2 = 2^125 */
    snam_num s2;
    snam_num_init(&s2);
    snam_num_set_sqrt2(&s2);
    set_dec(&a, "4611686018427387904");
    CHECK_OK(snam_num_mul(&a, &a, &s2));
    CHECK_OK(snam_num_mul(&r, &a, &a));
    set_dec(&ref, "42535295865117307932921825928971026432");
    CHECK(snam_num_equal(&r, &ref));

    /* denominadores grandes: 1/(2^40) + 1/(3^30) */
    set_dec(&a, "1/1099511627776");
    set_dec(&b, "1/205891132094649");
    CHECK_OK(snam_num_add(&r, &a, &b));
    CHECK_STR(&r, SNAM_FMT_ASCII, "206990643722425/226379693794030958489370624");

    /* redução cruzada: (a/b)·(b/a) = 1 sem passar por GMP */
    set_dec(&a, "9007199254740993/4503599627370497");
    set_dec(&b, "4503599627370497/9007199254740993");
    CHECK_OK(snam_num_mul(&r, &a, &b));
    CHECK_STR(&r, SNAM_FMT_ASCII, "1");

    /* x·6 perto do limite de i128 */
    snam_num s3, s6;
    snam_num_init(&s3); snam_num_init(&s6);
    snam_num_set_sqrt3(&s3);
    set_dec(&a, "9223372036854775807");
    CHECK_OK(snam_num_mul(&a, &a, &s2));
    CHECK_OK(snam_num_mul(&a, &a, &s3));        /* (2^63-1)·√6 */
    CHECK_OK(snam_num_mul(&r, &a, &a));         /* (2^63-1)²·6 */
    set_dec(&ref, "510423550381407695084381446705395007494");
    CHECK(snam_num_equal(&r, &ref));

    /* caminho rápido de arredondamento: n/d com n, d ≤ 2^53 */
    double d;
    set_dec(&a, "9007199254740991/3");
    CHECK_OK(snam_num_to_double(&d, &a));
    CHECK(d == 9007199254740991.0 / 3.0);
    set_dec(&a, "9007199254740993/3");          /* n > 2^53: vai pelos intervalos */
    CHECK_OK(snam_num_to_double(&d, &a));
    CHECK(d == 3002399751580331.0);

    /* limites: termos e bits */
    snam_limits old = snam_get_limits();
    snam_set_limits((snam_limits){3, 0});
    snam_num pi;
    snam_num_init(&pi);
    snam_num_set_pi(&pi);
    snam_num_set_si(&b, 1);
    CHECK_OK(snam_num_add(&a, &b, &s2));        /* 2 termos */
    CHECK_OK(snam_num_add(&a, &a, &pi));        /* 3 termos */
    CHECK(snam_num_add(&r, &a, &s3) == SNAM_ELIMIT);
    snam_set_limits((snam_limits){0, 64});
    set_dec(&a, "18446744073709551616");        /* 2^64: 65 bits */
    CHECK(snam_num_mul(&r, &a, &b) == SNAM_ELIMIT);
    snam_set_limits(old);
    CHECK_OK(snam_num_mul(&r, &a, &b));

    /* modo forçado: GMP em tudo, mesmos resultados */
    snam_debug_force_big(1);
    set_dec(&a, "3/7");
    CHECK(a.t[0].c.big == 1);
    CHECK_OK(snam_num_mul(&r, &a, &s2));
    CHECK_STR(&r, SNAM_FMT_ASCII, "3/7*sqrt2");
    snam_debug_force_big(0);

    snam_num *all[] = {&a, &b, &r, &ref, &s2, &s3, &s6, &pi};
    for (size_t i = 0; i < sizeof all / sizeof *all; i++) snam_num_clear(all[i]);
    CHECK_DONE();
}
