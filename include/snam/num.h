/*
 * SNAM — número exato como ponto numa grade (ver docs/EQUACAO.md).
 *
 *   x = (a₁·b₁ + … + aₙ·bₙ) / D
 *
 * bᵢ são eixos (produtos de símbolos: radicais de primos, geradores algébricos
 * definidos por equação, π, e, ln 2), aᵢ são coordenadas inteiras e D é um
 * denominador comum. Forma canônica (invariante de toda função pública):
 *   - eixos em ordem crescente de chave, sem repetição;
 *   - nenhuma coordenada zero (o zero é o ponto vazio, D = 1);
 *   - D > 0 e mdc(D, a₁, …, aₙ) = 1.
 *
 * Os campos da struct são internos: use as funções.
 */
#ifndef SNAM_NUM_H
#define SNAM_NUM_H

#include <stddef.h>
#include <stdint.h>
#include <gmp.h>
#include "snam/status.h"

#if !defined(__SIZEOF_INT128__)
#error "o núcleo do SNAM precisa de __int128 (GCC ou Clang)"
#endif

/* Chave de um eixo.
 *   t: expoentes de π, e, ln 2 e de um quarto transcendente, 16 bits cada,
 *      com viés de 2^15 (π nos bits altos: a ordem é por π primeiro).
 *   a: até 5 fatores algébricos de 23 bits, do mais significativo para o
 *      menos: [tipo:1][valor:16][expoente:6]. Tipo 0 = primo p com expoente
 *      em sextagésimos (p^(k/60)); tipo 1 = gerador registrado (valor = id).
 */
__extension__ typedef unsigned __int128 snam_u128_t;
typedef struct snam_key {
    snam_u128_t a;
    uint64_t t;
} snam_key;

typedef struct snam_num {
    uint32_t n, cap;     /* termos e capacidade de k[]/c[] */
    uint32_t big;        /* 0: coordenadas em c[] e den; 1: em z[] (z[0] = D) */
    uint32_t zcap;       /* mpz inicializados em z[] */
    int64_t den;
    snam_key *k;
    int64_t *c;
    mpz_t *z;
} snam_num;

/* ---- compatibilidade com a versão anterior ---- */
typedef struct snam_mono {
    uint8_t r2;  /* expoente de √2: 0 ou 1 */
    uint8_t r3;  /* expoente de √3: 0 ou 1 */
    int16_t pi;  /* expoente de π */
    int16_t e;   /* expoente de e */
} snam_mono;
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
snam_status snam_num_set_ln2(snam_num *x);
/* x = c · monômio antigo (√2^r2 · √3^r3 · π^pi · e^e) */
snam_status snam_num_set_term(snam_num *x, const mpq_t c, snam_mono m);

/*
 * Raiz real positiva de ordem n de um racional a ≥ 0: x = a^(1/n).
 * n precisa dividir 60 (1, 2, 3, 4, 5, 6, 10, 12, 15, 20, 30, 60). Os primos
 * que sobram sob a raiz precisam ser menores que 65536 (senão SNAM_ERANGE).
 *   snam_num_set_root_q(x, 54, 1, 3) → 3·∛2
 */
snam_status snam_num_set_root_q(snam_num *x, long num, unsigned long den, unsigned n);
snam_status snam_num_set_root(snam_num *x, const mpq_t a, unsigned n);

/* ---- símbolos definidos por equação ---- */
typedef uint32_t snam_sym;

/*
 * Registra a raiz real α de  x^deg + c[deg-1]·x^(deg-1) + … + c[0]  que está
 * no intervalo aberto (lo, hi), com 0 ≤ lo < hi. Exige 3 ≤ deg ≤ 16,
 * polinômio sem fator repetido, exatamente uma raiz no intervalo e
 * irredutibilidade comprovada (senão SNAM_EINVAL). name é copiado.
 * O registro é global: faça antes de abrir threads.
 * Grau 2 e binômios x^n − a ficam com os radicais (snam_num_set_root*).
 *   número plástico, ρ³ = ρ + 1:  c = {-1, -1, 0}, deg = 3, lo = 1, hi = 2
 */
snam_status snam_sym_algebraic(snam_sym *out, const long *c, unsigned deg,
                               const mpq_t lo, const mpq_t hi, const char *name);
snam_status snam_num_set_sym(snam_num *x, snam_sym s);

/* Aritmética exata. dst pode coincidir com qualquer operando. */
snam_status snam_num_add(snam_num *dst, const snam_num *a, const snam_num *b);
snam_status snam_num_sub(snam_num *dst, const snam_num *a, const snam_num *b);
snam_status snam_num_neg(snam_num *dst, const snam_num *a);
snam_status snam_num_mul(snam_num *dst, const snam_num *a, const snam_num *b);
/* Inverso exato de (algébrico não nulo) · (monômio transcendente).
 * 1/(1+π) não tem forma canônica: SNAM_ENOTREPR. */
snam_status snam_num_inv(snam_num *dst, const snam_num *a);
snam_status snam_num_div(snam_num *dst, const snam_num *a, const snam_num *b);
snam_status snam_num_pow_si(snam_num *dst, const snam_num *a, long k);

/* Consultas */
int snam_num_is_zero(const snam_num *x);
int snam_num_is_rational(const snam_num *x);
/* Só símbolos algébricos (sem π, e, ln 2)? */
int snam_num_is_algebraic(const snam_num *x);
int snam_num_equal(const snam_num *a, const snam_num *b);
int snam_num_get_mpq(mpq_t q, const snam_num *x);
/* Sinal exato (-1, 0, 1). Para números algébricos é sempre decidido. */
snam_status snam_num_sgn(int *sgn, const snam_num *x);

/*
 * Projeção para ponto flutuante com arredondamento correto (para o mais
 * próximo, empate para o par), independente do modo do chamador.
 * Números algébricos nunca devolvem SNAM_EPREC (cota de separação).
 */
snam_status snam_num_to_double(double *out, const snam_num *x);
snam_status snam_num_to_float(float *out, const snam_num *x);

/* ---- o ponto: eixos e coordenadas ---- */
typedef enum { SNAM_FMT_UTF8, SNAM_FMT_ASCII } snam_fmt;
/* Número de eixos com coordenada não nula. */
size_t snam_num_terms(const snam_num *x);
/* Coeficiente do termo i (coordenada / D, reduzida). q já inicializado. */
void snam_num_term_coef(mpq_t q, const snam_num *x, size_t i);
/* Coordenada inteira do eixo i e o denominador comum. */
void snam_num_coord(mpz_t a, const snam_num *x, size_t i);
void snam_num_den(mpz_t d, const snam_num *x);
/* Nome do eixo i ("1", "√2·√3", "π^2"). malloc; o chamador libera. */
char *snam_num_axis_str(const snam_num *x, size_t i, snam_fmt fmt);

/*
 * Limites contra explosão de termos e de coeficientes. Uma operação cujo
 * resultado passe deles devolve SNAM_ELIMIT. 0 = sem limite.
 * Padrão: 65536 termos e 1 Mbit por coordenada ou denominador.
 */
typedef struct snam_limits { size_t max_terms; size_t max_coef_bits; } snam_limits;
void snam_set_limits(snam_limits lim);
snam_limits snam_get_limits(void);

/* Só para testes: 1 força as coordenadas para GMP. */
void snam_debug_force_big(int on);

/* Libera os caches de constantes da thread atual. */
void snam_free_cache(void);

/* Texto: "1/3 + 2·√2 - π" (UTF-8) ou ASCII ("1/3 + 2*sqrt2 - pi"). */
char *snam_num_to_str(const snam_num *x, snam_fmt fmt);

#endif
