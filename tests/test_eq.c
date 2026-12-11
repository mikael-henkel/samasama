/* Capacidades novas: radicais de qualquer ordem, geradores por equação, ln 2,
 * coordenadas do ponto e arredondamento que não falha para algébricos.
 * Referência independente: MPFR. */
#include <math.h>
#include <string.h>
#include <mpfr.h>
#include "snam/snam.h"
#include "check.h"

static double mref(const mpfr_t m) { return mpfr_get_d(m, MPFR_RNDN); }

static void check_double(const snam_num *x, const mpfr_t ref, const char *what) {
    double d = -1;
    snam_status s = snam_num_to_double(&d, x);
    if (s != SNAM_OK || d != mref(ref) || signbit(d) != signbit(mref(ref))) {
        fprintf(stderr, "%s: snam=%a (%s) mpfr=%a\n", what, d, snam_status_str(s), mref(ref));
        check_failures++;
    }
}

static void radicals(void) {
    snam_num a, b, r, one;
    snam_num_init(&a); snam_num_init(&b); snam_num_init(&r); snam_num_init(&one);
    snam_num_set_si(&one, 1);
    mpfr_t m, t;
    mpfr_inits2(3000, m, t, (mpfr_ptr)0);

    CHECK_OK(snam_num_set_root_q(&a, 2, 1, 3));
    CHECK_STR(&a, SNAM_FMT_UTF8, "∛2");
    CHECK_OK(snam_num_pow_si(&r, &a, 3));
    CHECK_STR(&r, SNAM_FMT_ASCII, "2");
    CHECK_OK(snam_num_set_root_q(&a, 54, 1, 3));
    CHECK_STR(&a, SNAM_FMT_UTF8, "3·∛2");
    CHECK_OK(snam_num_set_root_q(&a, 12, 1, 2));
    CHECK_STR(&a, SNAM_FMT_ASCII, "2*sqrt3");
    CHECK_OK(snam_num_set_root_q(&a, -8, 1, 3));
    CHECK_STR(&a, SNAM_FMT_ASCII, "-2");
    CHECK(snam_num_set_root_q(&a, -8, 1, 2) == SNAM_EINVAL);
    CHECK(snam_num_set_root_q(&a, 2, 1, 7) == SNAM_EINVAL);        /* 7 não divide 60 */
    CHECK(snam_num_set_root_q(&a, 65537, 1, 2) == SNAM_ERANGE);    /* primo grande */
    CHECK_OK(snam_num_set_root_q(&a, 1, 2, 2));                    /* √(1/2) = √2/2 */
    CHECK_STR(&a, SNAM_FMT_ASCII, "1/2*sqrt2");

    /* √2·∛2 = 2^(5/6); valor conferido */
    snam_num_set_root_q(&a, 2, 1, 2);
    snam_num_set_root_q(&b, 2, 1, 3);
    CHECK_OK(snam_num_mul(&r, &a, &b));
    CHECK_STR(&r, SNAM_FMT_ASCII, "2^(5/6)");
    mpfr_set_ui(m, 2, MPFR_RNDN);
    mpfr_set_ui(t, 5, MPFR_RNDN); mpfr_div_ui(t, t, 6, MPFR_RNDN);
    mpfr_pow(m, m, t, MPFR_RNDN);
    check_double(&r, m, "2^(5/6)");

    /* inverso fora das raízes quadradas: 1/(1 + ∛2) e 1/(√2 + ∛3) */
    snam_num_add(&a, &one, &b);
    CHECK_OK(snam_num_inv(&r, &a));
    CHECK_STR(&r, SNAM_FMT_UTF8, "1/3 - 1/3·∛2 + 1/3·2^(2/3)");
    CHECK_OK(snam_num_mul(&r, &r, &a));
    CHECK(snam_num_equal(&r, &one));
    snam_num_set_root_q(&a, 2, 1, 2);
    snam_num_set_root_q(&b, 3, 1, 3);
    snam_num_add(&a, &a, &b);
    CHECK_OK(snam_num_inv(&r, &a));
    CHECK_OK(snam_num_mul(&b, &r, &a));
    CHECK(snam_num_equal(&b, &one));
    mpfr_sqrt_ui(m, 2, MPFR_RNDN);
    mpfr_set_ui(t, 3, MPFR_RNDN); mpfr_rootn_ui(t, t, 3, MPFR_RNDN);
    mpfr_add(m, m, t, MPFR_RNDN);
    mpfr_ui_div(m, 1, m, MPFR_RNDN);
    check_double(&r, m, "1/(√2+∛3)");

    /* x − fl(x) com x = ∛5: só o resto minúsculo sobra */
    snam_num_set_root_q(&a, 5, 1, 3);
    double d;
    CHECK_OK(snam_num_to_double(&d, &a));
    mpq_t q;
    mpq_init(q);
    mpq_set_d(q, d);
    snam_num_set_mpq(&b, q);
    snam_num_sub(&r, &a, &b);
    mpfr_set_ui(m, 5, MPFR_RNDN); mpfr_rootn_ui(m, m, 3, MPFR_RNDN);
    mpfr_sub_d(m, m, d, MPFR_RNDN);
    check_double(&r, m, "∛5 − fl(∛5)");
    mpq_clear(q);

    mpfr_clears(m, t, (mpfr_ptr)0);
    snam_num_clear(&a); snam_num_clear(&b); snam_num_clear(&r); snam_num_clear(&one);
}

static void generators(void) {
    snam_num a, r, one;
    snam_num_init(&a); snam_num_init(&r); snam_num_init(&one);
    snam_num_set_si(&one, 1);
    mpq_t lo, hi;
    mpq_init(lo); mpq_init(hi);
    snam_sym rho, bad;

    /* número plástico: ρ³ = ρ + 1 */
    const long plastic[3] = {-1, -1, 0};
    mpq_set_ui(lo, 1, 1); mpq_set_ui(hi, 2, 1);
    CHECK_OK(snam_sym_algebraic(&rho, plastic, 3, lo, hi, "ρ"));
    CHECK_OK(snam_num_set_sym(&a, rho));
    CHECK_OK(snam_num_pow_si(&r, &a, 3));
    CHECK_STR(&r, SNAM_FMT_UTF8, "1 + ρ");
    CHECK_OK(snam_num_pow_si(&r, &a, -1));
    CHECK_STR(&r, SNAM_FMT_UTF8, "-1 + ρ^2");
    CHECK_OK(snam_num_mul(&r, &r, &a));
    CHECK(snam_num_equal(&r, &one));
    /* ρ = ∛((9+√69)/18) + ∛((9−√69)/18) */
    mpfr_t m, t, s69;
    mpfr_inits2(3000, m, t, s69, (mpfr_ptr)0);
    mpfr_sqrt_ui(s69, 69, MPFR_RNDN);
    mpfr_add_ui(m, s69, 9, MPFR_RNDN); mpfr_div_ui(m, m, 18, MPFR_RNDN); mpfr_cbrt(m, m, MPFR_RNDN);
    mpfr_ui_sub(t, 9, s69, MPFR_RNDN); mpfr_div_ui(t, t, 18, MPFR_RNDN); mpfr_cbrt(t, t, MPFR_RNDN);
    mpfr_add(m, m, t, MPFR_RNDN);
    check_double(&a, m, "ρ");
    /* ρ^7 − 2ρ (expansão pela equação) */
    snam_num_pow_si(&r, &a, 7);
    snam_num_sub(&r, &r, &a);
    snam_num_sub(&r, &r, &a);
    mpfr_pow_ui(t, m, 7, MPFR_RNDN);
    mpfr_mul_ui(m, m, 2, MPFR_RNDN);
    mpfr_sub(m, t, m, MPFR_RNDN);
    check_double(&r, m, "ρ^7 − 2ρ");
    /* mistura com radicais: (ρ + √2)⁻¹ */
    snam_num s2, x;
    snam_num_init(&s2); snam_num_init(&x);
    snam_num_set_sqrt2(&s2);
    snam_num_add(&x, &a, &s2);
    CHECK_OK(snam_num_inv(&r, &x));
    CHECK_OK(snam_num_mul(&r, &r, &x));
    CHECK(snam_num_equal(&r, &one));
    snam_num_clear(&s2); snam_num_clear(&x);

    /* recusas */
    const long sw[4] = {1, 0, -10, 0};            /* x⁴ − 10x² + 1: redutível mod todo p */
    mpq_set_ui(lo, 3, 1); mpq_set_ui(hi, 4, 1);
    CHECK(snam_sym_algebraic(&bad, sw, 4, lo, hi, "θ") == SNAM_EINVAL);
    const long cube2[3] = {-2, 0, 0};             /* binômio: use ∛2 */
    mpq_set_ui(lo, 1, 1); mpq_set_ui(hi, 2, 1);
    CHECK(snam_sym_algebraic(&bad, cube2, 3, lo, hi, "κ") == SNAM_EINVAL);
    const long red[3] = {-6, 11, -6};             /* (x−1)(x−2)(x−3) */
    mpq_set_ui(lo, 3, 2); mpq_set_ui(hi, 5, 2);
    CHECK(snam_sym_algebraic(&bad, red, 3, lo, hi, "r") == SNAM_EINVAL);
    const long two_roots[3] = {1, -3, 0};         /* x³ − 3x + 1: três raízes reais */
    mpq_set_ui(lo, 0, 1); mpq_set_ui(hi, 2, 1);   /* (0, 2) tem duas */
    CHECK(snam_sym_algebraic(&bad, two_roots, 3, lo, hi, "t") == SNAM_EINVAL);
    mpq_set_ui(lo, 3, 2); mpq_set_ui(hi, 2, 1);   /* (1,5; 2) tem uma: 2cos(2π/9)·… */
    CHECK_OK(snam_sym_algebraic(&bad, two_roots, 3, lo, hi, "τ"));

    mpfr_clears(m, t, s69, (mpfr_ptr)0);
    mpq_clear(lo); mpq_clear(hi);
    snam_num_clear(&a); snam_num_clear(&r); snam_num_clear(&one);
}

static void transcendentals(void) {
    snam_num a, b, r;
    snam_num_init(&a); snam_num_init(&b); snam_num_init(&r);
    mpfr_t m, t;
    mpfr_inits2(3000, m, t, (mpfr_ptr)0);
    snam_num_set_ln2(&a);
    mpfr_const_log2(m, MPFR_RNDN);
    check_double(&a, m, "ln2");
    /* ln2^-5 · π^3 */
    snam_num_pow_si(&r, &a, -5);
    snam_num_set_pi(&b);
    snam_num_pow_si(&b, &b, 3);
    snam_num_mul(&r, &r, &b);
    mpfr_pow_si(m, m, -5, MPFR_RNDN);
    mpfr_const_pi(t, MPFR_RNDN);
    mpfr_pow_ui(t, t, 3, MPFR_RNDN);
    mpfr_mul(m, m, t, MPFR_RNDN);
    check_double(&r, m, "ln2^-5·π^3");
    /* sinal exato de π − 355/113 */
    snam_num_set_pi(&a);
    snam_num_set_q(&b, 355, 113);
    snam_num_sub(&r, &a, &b);
    int sg = 0;
    CHECK_OK(snam_num_sgn(&sg, &r));
    CHECK(sg == -1);
    mpfr_clears(m, t, (mpfr_ptr)0);
    snam_num_clear(&a); snam_num_clear(&b); snam_num_clear(&r);
}

/* (√2 − 1)^k = a − b√2: cancelamento de ~2,5k bits. A versão anterior
 * desiste (SNAM_EPREC) a partir de ~26000; a cota de separação decide. */
static void separation(void) {
    snam_num x, r;
    snam_num_init(&x); snam_num_init(&r);
    snam_num_set_sqrt2(&x);
    snam_num one;
    snam_num_init(&one);
    snam_num_set_si(&one, 1);
    snam_num_sub(&x, &x, &one);
    const long ks[] = {50, 200, 400, 700};
    mpfr_t m;
    mpfr_init2(m, 8000);
    for (size_t i = 0; i < sizeof ks / sizeof *ks; i++) {
        CHECK_OK(snam_num_pow_si(&r, &x, ks[i]));
        mpfr_sqrt_ui(m, 2, MPFR_RNDN);
        mpfr_sub_ui(m, m, 1, MPFR_RNDN);
        mpfr_pow_ui(m, m, (unsigned long)ks[i], MPFR_RNDN);
        check_double(&r, m, "(√2−1)^k");
    }
    /* muito abaixo de subnormal: decide o sinal do zero */
    double d = 1;
    CHECK_OK(snam_num_pow_si(&r, &x, 30001));
    CHECK_OK(snam_num_to_double(&d, &r));
    CHECK(d == 0.0 && !signbit(d));
    snam_num_neg(&r, &r);
    CHECK_OK(snam_num_to_double(&d, &r));
    CHECK(d == 0.0 && signbit(d));
    int sg = 0;
    CHECK_OK(snam_num_sgn(&sg, &r));
    CHECK(sg == -1);
    mpfr_clear(m);
    snam_num_clear(&x); snam_num_clear(&r); snam_num_clear(&one);
}

static void coordinates(void) {
    snam_num x, t;
    snam_num_init(&x); snam_num_init(&t);
    snam_num_set_q(&x, 1, 3);
    snam_num_set_sqrt2(&t);
    mpq_t q;
    mpq_init(q);
    mpq_set_ui(q, 1, 5);
    snam_num one_fifth;
    snam_num_init(&one_fifth);
    snam_num_set_mpq(&one_fifth, q);
    snam_num_mul(&t, &t, &one_fifth);
    snam_num_add(&x, &x, &t);                    /* 1/3 + √2/5 = (5 + 3√2)/15 */
    CHECK(snam_num_terms(&x) == 2);
    mpz_t a;
    mpz_init(a);
    snam_num_den(a, &x);
    CHECK(mpz_cmp_ui(a, 15) == 0);
    snam_num_coord(a, &x, 0);
    CHECK(mpz_cmp_ui(a, 5) == 0);
    snam_num_coord(a, &x, 1);
    CHECK(mpz_cmp_ui(a, 3) == 0);
    char *s = snam_num_axis_str(&x, 1, SNAM_FMT_UTF8);
    CHECK(s && strcmp(s, "√2") == 0);
    free(s);
    s = snam_num_axis_str(&x, 0, SNAM_FMT_UTF8);
    CHECK(s && strcmp(s, "1") == 0);
    free(s);
    mpz_clear(a);
    mpq_clear(q);
    snam_num_clear(&x); snam_num_clear(&t); snam_num_clear(&one_fifth);
}

/* Cancelamento grande no modo grande: x = u^k·2^m perto de 1, com u em
 * Q(√2), Q(√2, √3) ou Q(√2, √3, √5). Exercita o núcleo denso de mpz (produto,
 * quadrado, inverso) e o arredondamento por x = N/(D·y). Referência: MPFR. */
typedef struct { const char *nome; int c[8]; int den; } base_t;   /* c[m]: coordenada do eixo da máscara m */

static void base_snam(snam_num *u, const base_t *b) {
    static const long pr[3] = {2, 3, 5};
    snam_num ax, t;
    snam_num_init(&ax);
    snam_num_init(&t);
    snam_num_set_zero(u);
    for (int m = 0; m < 8; m++) {
        if (!b->c[m]) continue;
        long prod = 1;
        for (int j = 0; j < 3; j++) if (m >> j & 1) prod *= pr[j];
        snam_num_set_root_q(&ax, prod, 1, 2);
        snam_num_set_q(&t, b->c[m], (unsigned long)b->den);
        snam_num_mul(&t, &t, &ax);
        snam_num_add(u, u, &t);
    }
    snam_num_clear(&ax);
    snam_num_clear(&t);
}

static void base_mpfr(mpfr_t u, const base_t *b) {
    static const unsigned long pr[3] = {2, 3, 5};
    mpfr_t ax;
    mpfr_init2(ax, mpfr_get_prec(u));
    mpfr_set_ui(u, 0, MPFR_RNDN);
    for (int m = 0; m < 8; m++) {
        if (!b->c[m]) continue;
        unsigned long prod = 1;
        for (int j = 0; j < 3; j++) if (m >> j & 1) prod *= pr[j];
        mpfr_sqrt_ui(ax, prod, MPFR_RNDN);
        mpfr_mul_si(ax, ax, b->c[m], MPFR_RNDN);
        mpfr_add(u, u, ax, MPFR_RNDN);
    }
    mpfr_div_ui(u, u, (unsigned long)b->den, MPFR_RNDN);
    mpfr_clear(ax);
}

static void cancelamento(void) {
    static const base_t bases[] = {
        {"√2 − 1", {-1, 1}, 1},
        {"1 − √2", {1, -1}, 1},
        {"(3 − 2√2)/7", {3, -2}, 7},
        {"√3 − √2", {0, -1, 1}, 1},
        {"(1 − 2√2 + √3 − √6)/5", {1, -2, 1, -1}, 5},
        {"5 + 2√6 − 3√3 − √2 (Q(√2,√3))", {5, -1, -3, 2}, 1},
        {"√5 − √3 + √2 − 1", {-1, 1, -1, 0, 1}, 1},
        {"(√30 − √15 + √10 − 4)/3", {-4, 0, 0, 0, 0, 1, -1, 1}, 3},
    };
    static const long ks[] = {7, 60, 300, 1500};
    snam_num u, x, t, inv, one;
    snam_num_init(&u); snam_num_init(&x); snam_num_init(&t); snam_num_init(&inv); snam_num_init(&one);
    snam_num_set_si(&one, 1);
    for (size_t b = 0; b < sizeof bases / sizeof *bases; b++) {
        base_snam(&u, &bases[b]);
        for (size_t q = 0; q < sizeof ks / sizeof *ks; q++) {
            const long k = ks[q];
            const mpfr_prec_t prec = (mpfr_prec_t)(8 * k + 512);
            mpfr_t mu, mx;
            mpfr_inits2(prec, mu, mx, (mpfr_ptr)0);
            base_mpfr(mu, &bases[b]);
            mpfr_pow_ui(mx, mu, (unsigned long)k, MPFR_RNDN);
            const long m = -mpfr_get_exp(mx);              /* x·2^m em [1/2, 1) */
            mpfr_mul_2si(mx, mx, m, MPFR_RNDN);
            CHECK(snam_num_pow_si(&x, &u, k) == SNAM_OK);
            snam_num_set_si(&t, 2);
            CHECK(snam_num_pow_si(&t, &t, m) == SNAM_OK);
            CHECK(snam_num_mul(&x, &x, &t) == SNAM_OK);
            char what[96];
            snprintf(what, sizeof what, "(%s)^%ld·2^%ld", bases[b].nome, k, m);
            check_double(&x, mx, what);
            float f;
            CHECK(snam_num_to_float(&f, &x) == SNAM_OK);
            if (f != mpfr_get_flt(mx, MPFR_RNDN)) { fprintf(stderr, "float: %s\n", what); CHECK(0); }
            int sg;
            CHECK(snam_num_sgn(&sg, &x) == SNAM_OK);
            CHECK(sg == mpfr_sgn(mx));
            /* inverso no modo grande: x·(1/x) = 1 */
            CHECK(snam_num_inv(&inv, &x) == SNAM_OK);
            CHECK(snam_num_mul(&t, &x, &inv) == SNAM_OK);
            CHECK(snam_num_equal(&t, &one));
            mpfr_clears(mu, mx, (mpfr_ptr)0);
        }
    }
    snam_num_clear(&u); snam_num_clear(&x); snam_num_clear(&t); snam_num_clear(&inv); snam_num_clear(&one);
}

int main(void) {
    cancelamento();
    radicals();
    generators();
    transcendentals();
    separation();
    coordinates();
    snam_free_cache();
    mpfr_free_cache();
    CHECK_DONE();
}
