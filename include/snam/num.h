/*
 * SNAM — número exato simbólico.
 *
 * Um snam_num é uma soma finita de termos  c · √2^a · √3^b · π^p · e^q
 * com c racional (GMP mpq_t), a,b ∈ {0,1} e p,q inteiros (podem ser negativos).
 *
 * Forma canônica (invariante de todas as funções públicas):
 *   - termos ordenados pela chave do monômio (snam_mono_cmp);
 *   - no máximo um termo por monômio;
 *   - nenhum coeficiente zero (o zero é a soma vazia).
 *
 * A parte algébrica é o corpo Q(√2, √3), com base {1, √2, √3, √6}; por isso
 * a divisão por qualquer valor algébrico não nulo é exata. π e e são tratados
 * como símbolos formais independentes (ver docs: risco R2).
 */
#ifndef SNAM_NUM_H
#define SNAM_NUM_H

#include <stddef.h>
#include <stdint.h>
#include <gmp.h>
#include "snam/status.h"

typedef struct snam_mono {
    uint8_t r2;  /* expoente de √2: 0 ou 1 */
    uint8_t r3;  /* expoente de √3: 0 ou 1 */
    int16_t pi;  /* expoente de π */
    int16_t e;   /* expoente de e */
} snam_mono;

/* Coeficiente racional. Interno: use as funções da API, não os campos.
 * Pequeno (big = 0): n/d em 64 bits. Grande (big = 1): mpq do GMP. */
typedef struct snam_coef {
    int64_t n;
    uint64_t d;
    mpq_t q;
    uint8_t big;
} snam_coef;

typedef struct snam_term {
    snam_mono m;
    snam_coef c;
} snam_term;

typedef struct snam_num {
    size_t n, cap;
    snam_term *t;
} snam_num;

int snam_mono_cmp(const snam_mono *a, const snam_mono *b);

/* Ciclo de vida */
void snam_num_init(snam_num *x);
void snam_num_clear(snam_num *x);
snam_status snam_num_copy(snam_num *dst, const snam_num *src);
void snam_num_swap(snam_num *a, snam_num *b);

/* Construção */
void snam_num_set_zero(snam_num *x);
snam_status snam_num_set_si(snam_num *x, long v);
snam_status snam_num_set_q(snam_num *x, long num, unsigned long den);
snam_status snam_num_set_mpq(snam_num *x, const mpq_t q);
/* Decimal exato ("0.1" → 1/10) ou fração ("-7/3"). */
snam_status snam_num_set_str(snam_num *x, const char *s);
snam_status snam_num_set_sqrt2(snam_num *x);
snam_status snam_num_set_sqrt3(snam_num *x);
snam_status snam_num_set_pi(snam_num *x);
snam_status snam_num_set_e(snam_num *x);
/* x = c · monômio */
snam_status snam_num_set_term(snam_num *x, const mpq_t c, snam_mono m);

/* Aritmética exata. dst pode coincidir com qualquer operando. */
snam_status snam_num_add(snam_num *dst, const snam_num *a, const snam_num *b);
snam_status snam_num_sub(snam_num *dst, const snam_num *a, const snam_num *b);
snam_status snam_num_neg(snam_num *dst, const snam_num *a);
snam_status snam_num_mul(snam_num *dst, const snam_num *a, const snam_num *b);
/* Inverso exato: funciona quando a·conjugados se reduz a um único termo. */
snam_status snam_num_inv(snam_num *dst, const snam_num *a);
snam_status snam_num_div(snam_num *dst, const snam_num *a, const snam_num *b);
snam_status snam_num_pow_si(snam_num *dst, const snam_num *a, long k);

/* Consultas */
int snam_num_is_zero(const snam_num *x);
int snam_num_is_rational(const snam_num *x);
/* Igualdade formal da forma canônica. */
int snam_num_equal(const snam_num *a, const snam_num *b);
/* Se x é racional, copia para q e devolve 1. */
int snam_num_get_mpq(mpq_t q, const snam_num *x);

/*
 * Projeção para ponto flutuante com arredondamento correto (para o mais
 * próximo, empate para o par). Usa intervalos MPFR e aumenta a precisão até
 * decidir o arredondamento (estratégia de Ziv). SNAM_EPREC se não decidir.
 */
snam_status snam_num_to_double(double *out, const snam_num *x);
snam_status snam_num_to_float(float *out, const snam_num *x);

/* Coeficiente do termo i, copiado para q (já inicializado). */
void snam_num_term_coef(mpq_t q, const snam_num *x, size_t i);

/*
 * Limites contra explosão de termos e de coeficientes. Uma operação cujo
 * resultado passe deles devolve SNAM_ELIMIT. 0 = sem limite.
 * Padrão: 65536 termos e 1 Mbit por numerador ou denominador.
 * Configuração global do processo: ajuste antes de abrir threads.
 */
typedef struct snam_limits { size_t max_terms; size_t max_coef_bits; } snam_limits;
void snam_set_limits(snam_limits lim);
snam_limits snam_get_limits(void);

/* Só para testes: 1 força todos os coeficientes para GMP. */
void snam_debug_force_big(int on);

/* Texto: "1/3 + 2·√2 - π" (UTF-8) ou ASCII ("1/3 + 2*sqrt2 - pi"). */
typedef enum { SNAM_FMT_UTF8, SNAM_FMT_ASCII } snam_fmt;
/* Devolve string alocada com malloc; o chamador libera com free. */
char *snam_num_to_str(const snam_num *x, snam_fmt fmt);

#endif
