/*
 * SNAM IR — grafo SSA de expressões, com nós únicos (hash-consing).
 *
 * O construtor já faz:
 *   - dobra de constantes com aritmética exata (snam_num);
 *   - identidades seguras (x·1, x+0, x·0 só para constantes exatas);
 *   - reuso de nós idênticos.
 * Saídas: interpretador exato (referência), emissores de C e de SPIR-V.
 */
#ifndef SNAM_IR_H
#define SNAM_IR_H

#include <stdio.h>
#include <stdint.h>
#include "snam/num.h"

typedef uint32_t snam_ref;
#define SNAM_REF_NONE UINT32_MAX

typedef enum snam_op {
    SNAM_OP_CONST,
    SNAM_OP_INPUT,
    SNAM_OP_ADD,
    SNAM_OP_SUB,
    SNAM_OP_MUL,
    SNAM_OP_NEG,
    SNAM_OP_FMA   /* a·b + c com um único arredondamento */
} snam_op;

typedef struct snam_node {
    snam_op op;
    snam_ref a, b, c;
    uint32_t aux;   /* índice da entrada ou da constante */
} snam_node;

/* Política de ponto flutuante do código gerado. */
typedef enum snam_fp_policy {
    SNAM_FP_STRICT,    /* um arredondamento por operação, sem FMA */
    SNAM_FP_CONTRACT   /* permite FMA quando o produto tem um só uso */
} snam_fp_policy;

typedef struct snam_ir {
    snam_node *nodes;
    uint32_t n, cap;
    snam_num *consts;
    uint32_t nconst, constcap;
    uint32_t ninputs;
    snam_ref *outputs;
    uint32_t noutputs, outcap;
    int64_t *in_lo, *in_hi;  /* faixa declarada de cada entrada inteira */
    uint8_t *in_has;
    uint32_t in_cap;
    uint32_t *hash;      /* tabela aberta: índice do nó + 1, 0 = vazio */
    uint32_t hashcap;
    snam_status err;     /* primeiro erro encontrado pelo construtor */
} snam_ir;

void snam_ir_init(snam_ir *ir);
void snam_ir_clear(snam_ir *ir);

snam_ref snam_ir_const(snam_ir *ir, const snam_num *v);
snam_ref snam_ir_const_q(snam_ir *ir, long num, unsigned long den);
snam_ref snam_ir_input(snam_ir *ir, uint32_t index);
snam_ref snam_ir_add(snam_ir *ir, snam_ref a, snam_ref b);
snam_ref snam_ir_sub(snam_ir *ir, snam_ref a, snam_ref b);
snam_ref snam_ir_mul(snam_ir *ir, snam_ref a, snam_ref b);
snam_ref snam_ir_neg(snam_ir *ir, snam_ref a);
void     snam_ir_output(snam_ir *ir, snam_ref r);

/* Transforma mul+add com produto de uso único em FMA. */
void snam_ir_contract_fma(snam_ir *ir);

/* Avaliação exata: in[ninputs] → out[noutputs]. Visita só os nós alcançáveis
 * a partir das saídas. */
snam_status snam_ir_eval(const snam_ir *ir, const snam_num *in, snam_num *out);

/* Emite  void name(const double *restrict in, double *restrict out)  em C99,
 * e  void name_n(const double *in, double *out, size_t count)  para lotes
 * contíguos (in avança ninputs e out avança noutputs por elemento).
 * Constantes saem como literais hexadecimais com arredondamento correto.
 * Uma constante que não cabe em f64 finito devolve SNAM_ERANGE.
 * Só emite nós alcançáveis a partir das saídas. */
snam_status snam_ir_emit_c(const snam_ir *ir, FILE *f, const char *name, snam_fp_policy pol);

/*
 * Modo racional (caminho inteiro exato).
 *
 * Declara que a entrada index é um inteiro em [lo, hi]. Com todas as entradas
 * vivas declaradas e todas as constantes racionais, snam_ir_emit_c_ratio
 * emite  void name(const int64_t *restrict in, double *restrict out)  e a
 * versão em lote  name_n(in, out, count), que
 * calcula cada saída como numerador inteiro sobre um denominador fixo e só
 * arredonda uma vez, no fim. Uma análise de intervalos exata prova que nenhum
 * intermediário passa de 128 bits; cada nó usa int64 quando a faixa permite.
 * Para uma expressão afim elegível com uma entrada e uma saída, o lote
 * pode usar AVX2 e FMA para quatro resultados, com fallback escalar.
 *
 * Erros: SNAM_ENOTREPR (constante irracional), SNAM_EINVAL (entrada sem
 * faixa ou nó FMA), SNAM_ERANGE (algum intermediário não cabe em 128 bits).
 * O runtime do código gerado fica em "snam/rt.h" e "snam/rt_simd.h" e
 * precisa de __int128 (GCC/Clang).
 */
void snam_ir_input_range(snam_ir *ir, uint32_t index, int64_t lo, int64_t hi);
snam_status snam_ir_emit_c_ratio(const snam_ir *ir, FILE *f, const char *name);

/*
 * SPIR-V para Vulkan: compute shader em float32 estrito.
 *
 * Cada operação sai com a decoração NoContraction (o driver não pode fundir
 * em FMA nem reassociar) e o módulo declara RoundingModeRTE de
 * SPV_KHR_float_controls. Constantes são arredondadas uma vez para f32.
 * Com isso, qualquer GPU que aceite o módulo produz exatamente os bits de
 * snam_ir_eval_f32. Nó FMA devolve SNAM_EINVAL (o Vulkan não garante FMA
 * fundida); constante fora de f32 finito, SNAM_ERANGE.
 *
 * Interface (descriptor set 0, ponto de entrada "main"):
 *   binding 0: buffer só de leitura, float in[]  (in[idx·ninputs + k])
 *   binding 1: buffer float out[]                (out[idx·noutputs + k])
 *   push constant: uint count (e uint height com SNAM_SPV_GRID2D)
 * Modo normal: local_size 64, idx = gl_GlobalInvocationID.x < count.
 * SNAM_SPV_GRID2D: sem buffer de entrada; as entradas 0 e 1 são
 *   gl_GlobalInvocationID.x e .y convertidos para float (exatos até 2^24),
 *   local_size 8×8, idx = y·count + x para x < count e y < height.
 * Requer do dispositivo shaderRoundingModeRTEFloat32 e, salvo
 * SNAM_SPV_NO_SZ_INF_NAN, shaderSignedZeroInfNanPreserveFloat32.
 * SNAM_SPV_DENORM_PRESERVE pede também subnormais preservados (sem ele
 * a GPU pode zerar subnormais; os bits só diferem se algum valor for
 * subnormal).
 *
 * *words recebe um bloco de malloc (o chamador libera) com *nwords palavras.
 */
enum {
    SNAM_SPV_GRID2D = 1u,
    SNAM_SPV_DENORM_PRESERVE = 2u,
    SNAM_SPV_NO_SZ_INF_NAN = 4u,
    /* Só para comparação: sem NoContraction e sem RTE, como um shader
       comum. O driver fica livre para fundir e o resultado pode mudar. */
    SNAM_SPV_RELAXED = 8u
};
snam_status snam_ir_emit_spirv(const snam_ir *ir, unsigned flags, uint32_t **words, size_t *nwords);

/* Referência do shader: avalia em float32 com um arredondamento por
 * operação (FE_TONEAREST), na ordem do grafo. */
snam_status snam_ir_eval_f32(const snam_ir *ir, const float *in, float *out);

void snam_ir_dump(const snam_ir *ir, FILE *f);

#endif
