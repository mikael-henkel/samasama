/*
 * SNAM — projeção com arredondamento correto (f64/f32).
 *
 * Cada termo vira um intervalo [lo, hi] calculado com arredondamento dirigido
 * do MPFR. Todos os símbolos (√2, √3, π, e) são positivos, então os limites
 * dos monômios são monótonos. Se lo e hi arredondam para o mesmo valor
 * binário, esse é o arredondamento correto do valor exato. Senão, dobra a
 * precisão (estratégia de Ziv) até SNAM_ROUND_MAX_PREC.
 */
#include "snam/num.h"
#include "coef.h"

#include <fenv.h>
#include <float.h>
#include <math.h>
#include <mpfr.h>

/* x87 (FLT_EVAL_METHOD 2) avalia em precisão estendida e quebra o contrato. */
/* 16 (GCC em modo GNU com AVX-512 FP16) só muda _Float16; float e double
   continuam como em 0. */
_Static_assert(FLT_EVAL_METHOD == 0 || FLT_EVAL_METHOD == 16,
               "SNAM exige FLT_EVAL_METHOD 0 ou 16 (use SSE2)");

#ifndef SNAM_ROUND_MAX_PREC
#define SNAM_ROUND_MAX_PREC 65536
#endif

/* lo/hi de base^k para base > 0 dada por [blo, bhi]. */
static void pow_bounds(mpfr_t lo, mpfr_t hi, const mpfr_t blo, const mpfr_t bhi, long k) {
    if (k >= 0) {
        mpfr_pow_si(lo, blo, k, MPFR_RNDD);
        mpfr_pow_si(hi, bhi, k, MPFR_RNDU);
    } else {
        mpfr_pow_si(lo, bhi, k, MPFR_RNDD);
        mpfr_pow_si(hi, blo, k, MPFR_RNDU);
    }
}

typedef struct {
    mpfr_t s2[2], s3[2], pi[2], e[2];  /* [0] = limite inferior, [1] = superior */
    mpfr_t tlo, thi, flo, fhi, slo, shi, cq_lo, cq_hi, tmp;
    int have;                          /* bits: quais constantes já foram calculadas */
    mpq_t q;
} bounds;

enum { HAVE_S2 = 1, HAVE_S3 = 2, HAVE_PI = 4, HAVE_E = 8 };

/* Calcula cada constante só quando algum termo precisa dela. */
static void need(bounds *b, int which) {
    if (b->have & which) return;
    b->have |= which;
    switch (which) {
    case HAVE_S2: mpfr_sqrt_ui(b->s2[0], 2, MPFR_RNDD); mpfr_sqrt_ui(b->s2[1], 2, MPFR_RNDU); break;
    case HAVE_S3: mpfr_sqrt_ui(b->s3[0], 3, MPFR_RNDD); mpfr_sqrt_ui(b->s3[1], 3, MPFR_RNDU); break;
    case HAVE_PI: mpfr_const_pi(b->pi[0], MPFR_RNDD); mpfr_const_pi(b->pi[1], MPFR_RNDU); break;
    case HAVE_E:
        mpfr_set_ui(b->tmp, 1, MPFR_RNDN);
        mpfr_exp(b->e[0], b->tmp, MPFR_RNDD); mpfr_exp(b->e[1], b->tmp, MPFR_RNDU);
        break;
    }
}

static void bounds_init(bounds *b, mpfr_prec_t p) {
    mpfr_inits2(p, b->s2[0], b->s2[1], b->s3[0], b->s3[1], b->pi[0], b->pi[1],
                b->e[0], b->e[1], b->tlo, b->thi, b->flo, b->fhi, b->slo, b->shi,
                b->cq_lo, b->cq_hi, b->tmp, (mpfr_ptr)0);
    b->have = 0;
    mpq_init(b->q);
}

static void bounds_clear(bounds *b) {
    mpfr_clears(b->s2[0], b->s2[1], b->s3[0], b->s3[1], b->pi[0], b->pi[1],
                b->e[0], b->e[1], b->tlo, b->thi, b->flo, b->fhi, b->slo, b->shi,
                b->cq_lo, b->cq_hi, b->tmp, (mpfr_ptr)0);
    mpq_clear(b->q);
}

/* Intervalo do valor exato de x com precisão p. */
static void enclose(bounds *b, const snam_num *x) {
    mpfr_set_zero(b->slo, 1);
    mpfr_set_zero(b->shi, 1);
    for (size_t i = 0; i < x->n; i++) {
        const snam_term *t = &x->t[i];
        mpfr_set_ui(b->tlo, 1, MPFR_RNDN);
        mpfr_set_ui(b->thi, 1, MPFR_RNDN);
        if (t->m.r2) { need(b, HAVE_S2); mpfr_mul(b->tlo, b->tlo, b->s2[0], MPFR_RNDD); mpfr_mul(b->thi, b->thi, b->s2[1], MPFR_RNDU); }
        if (t->m.r3) { need(b, HAVE_S3); mpfr_mul(b->tlo, b->tlo, b->s3[0], MPFR_RNDD); mpfr_mul(b->thi, b->thi, b->s3[1], MPFR_RNDU); }
        if (t->m.pi) {
            need(b, HAVE_PI);
            pow_bounds(b->flo, b->fhi, b->pi[0], b->pi[1], t->m.pi);
            mpfr_mul(b->tlo, b->tlo, b->flo, MPFR_RNDD); mpfr_mul(b->thi, b->thi, b->fhi, MPFR_RNDU);
        }
        if (t->m.e) {
            need(b, HAVE_E);
            pow_bounds(b->flo, b->fhi, b->e[0], b->e[1], t->m.e);
            mpfr_mul(b->tlo, b->tlo, b->flo, MPFR_RNDD); mpfr_mul(b->thi, b->thi, b->fhi, MPFR_RNDU);
        }
        /* monômio ∈ [tlo, thi] com tlo > 0; agora multiplica por c. */
        coef_get_mpq(b->q, &t->c);
        mpfr_set_q(b->cq_lo, b->q, MPFR_RNDD);
        mpfr_set_q(b->cq_hi, b->q, MPFR_RNDU);
        if (coef_sgn(&t->c) > 0) {
            mpfr_mul(b->flo, b->cq_lo, b->tlo, MPFR_RNDD);
            mpfr_mul(b->fhi, b->cq_hi, b->thi, MPFR_RNDU);
        } else {
            mpfr_mul(b->flo, b->cq_lo, b->thi, MPFR_RNDD);
            mpfr_mul(b->fhi, b->cq_hi, b->tlo, MPFR_RNDU);
        }
        mpfr_add(b->slo, b->slo, b->flo, MPFR_RNDD);
        mpfr_add(b->shi, b->shi, b->fhi, MPFR_RNDU);
    }
}

static snam_status round_to(double *od, float *of, const snam_num *x) {
    if (x->n == 0) { if (od) *od = 0.0; if (of) *of = 0.0f; return SNAM_OK; }
    /* A divisão de operandos exatos é suficiente no modo mais próximo.
       Outros modos usam MPFR sem alterar o ambiente do chamador. */
    if (x->n == 1 && !x->t[0].c.big && !x->t[0].m.r2 && !x->t[0].m.r3 && !x->t[0].m.pi && !x->t[0].m.e) {
        const snam_coef *c = &x->t[0].c;
        uint64_t an = abs_i64(c->n);
        int fd = !od || (an <= (1ull << 53) && c->d <= (1ull << 53));
        int ff = !of || (an <= (1ull << 24) && c->d <= (1ull << 24));
        if (fd && ff && fegetround() == FE_TONEAREST) {
            if (od) *od = (double)c->n / (double)c->d;
            if (of) *of = (float)c->n / (float)c->d;
            return SNAM_OK;
        }
    }
    /* Racionais também passam pelos intervalos: mpfr_get_d arredonda
       corretamente inclusive para subnormais, sem duplo arredondamento. */
    for (mpfr_prec_t p = 96; p <= SNAM_ROUND_MAX_PREC; p *= 2) {
        bounds b;
        bounds_init(&b, p);
        enclose(&b, x);
        int done = 1;
        /* Zeros com sinais opostos ainda deixam o sinal do resultado em aberto. */
        if (od) {
            double lo = mpfr_get_d(b.slo, MPFR_RNDN), hi = mpfr_get_d(b.shi, MPFR_RNDN);
            if (lo == hi && (lo != 0.0 || !!signbit(lo) == !!signbit(hi))) *od = lo;
            else done = 0;
        }
        if (of && done) {
            float lo = mpfr_get_flt(b.slo, MPFR_RNDN), hi = mpfr_get_flt(b.shi, MPFR_RNDN);
            if (lo == hi && (lo != 0.0f || !!signbit(lo) == !!signbit(hi))) *of = lo;
            else done = 0;
        }
        bounds_clear(&b);
        if (done) return SNAM_OK;
    }
    return SNAM_EPREC;
}

snam_status snam_num_to_double(double *out, const snam_num *x) { return round_to(out, NULL, x); }
snam_status snam_num_to_float(float *out, const snam_num *x) { return round_to(NULL, out, x); }
