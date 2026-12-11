/*
 * Programas de exemplo do modo algébrico, usados pelo gerador (tools/gen_alg.c)
 * e pelo teste (tests/test_alg.c), que reconstrói o mesmo IR para ter a
 * referência exata.
 *
 * rot   grade equilátera girada 15°: o ponto (i, j) da rede triangular,
 *       X = i + j/2, Y = j·√3/2, girado por cos 15° = (√6 + √2)/4 e
 *       sin 15° = (√6 − √2)/4. Saídas X', Y' em Q(√2, √3).
 *       Entradas i, j ∈ [−2^20, 2^20].
 * wide  coordenadas de ~90 bits (__int128) e três primos:
 *       y0 = (x·√2 + √3)²·(x − √6)/7,  y1 = (x + √5)·(√2 − √3)·x/3,
 *       y2 = (x + √2)·(x − √2)/5 (racional, mas a análise de faixas não sabe).
 *       Entrada x ∈ [−2^30, 2^30].
 *
 * Com ratio = 0 as entradas são double, para o emissor f64 estrito.
 */
#ifndef SNAM_ALG_PROGS_H
#define SNAM_ALG_PROGS_H
#include <string.h>
#include "snam/snam.h"

static inline snam_ref alg_const_root(snam_ir *ir, long p, long num, unsigned long den) {
    snam_num v, q;
    snam_num_init(&v);
    snam_num_init(&q);
    snam_num_set_root_q(&v, p, 1, 2);
    snam_num_set_q(&q, num, den);
    snam_num_mul(&v, &v, &q);
    snam_ref r = snam_ir_const(ir, &v);
    snam_num_clear(&v);
    snam_num_clear(&q);
    return r;
}

/* Cada nó numa instrução própria: a ordem de avaliação dos argumentos em C
 * não é especificada, e a numeração dos nós (logo o código gerado) mudaria
 * entre compiladores. */
static inline void alg_build_rot(snam_ir *ir, int ratio) {
    snam_ref i = snam_ir_input(ir, 0);
    snam_ref j = snam_ir_input(ir, 1);
    if (ratio) {
        snam_ir_input_range(ir, 0, -(1l << 20), 1l << 20);
        snam_ir_input_range(ir, 1, -(1l << 20), 1l << 20);
    }
    snam_ref half = snam_ir_const_q(ir, 1, 2);
    snam_ref X = snam_ir_add(ir, i, snam_ir_mul(ir, j, half));
    snam_ref h3 = alg_const_root(ir, 3, 1, 2);
    snam_ref Y = snam_ir_mul(ir, j, h3);
    snam_ref r6 = alg_const_root(ir, 6, 1, 4);
    snam_ref r2 = alg_const_root(ir, 2, 1, 4);
    snam_ref c = snam_ir_add(ir, r6, r2);
    snam_ref s = snam_ir_sub(ir, r6, r2);
    snam_ref cX = snam_ir_mul(ir, c, X);
    snam_ref sY = snam_ir_mul(ir, s, Y);
    snam_ir_output(ir, snam_ir_sub(ir, cX, sY));
    snam_ref sX = snam_ir_mul(ir, s, X);
    snam_ref cY = snam_ir_mul(ir, c, Y);
    snam_ir_output(ir, snam_ir_add(ir, sX, cY));
}

static inline void alg_build_wide(snam_ir *ir, int ratio) {
    snam_ref x = snam_ir_input(ir, 0);
    if (ratio) snam_ir_input_range(ir, 0, -(1l << 30), 1l << 30);
    snam_ref s2 = alg_const_root(ir, 2, 1, 1);
    snam_ref s3 = alg_const_root(ir, 3, 1, 1);
    snam_ref s5 = alg_const_root(ir, 5, 1, 1);
    snam_ref s6 = alg_const_root(ir, 6, 1, 1);
    snam_ref a = snam_ir_add(ir, snam_ir_mul(ir, x, s2), s3);
    snam_ref a2 = snam_ir_mul(ir, a, a);
    snam_ref y0 = snam_ir_mul(ir, a2, snam_ir_sub(ir, x, s6));
    snam_ref q7 = snam_ir_const_q(ir, 1, 7);
    snam_ir_output(ir, snam_ir_mul(ir, y0, q7));
    snam_ref b = snam_ir_sub(ir, s2, s3);
    snam_ref xb = snam_ir_mul(ir, snam_ir_add(ir, x, s5), b);
    snam_ref y1 = snam_ir_mul(ir, xb, x);
    snam_ref q3 = snam_ir_const_q(ir, 1, 3);
    snam_ir_output(ir, snam_ir_mul(ir, y1, q3));
    snam_ref xp = snam_ir_add(ir, x, s2);
    snam_ref xm = snam_ir_sub(ir, x, s2);
    snam_ref y2 = snam_ir_mul(ir, xp, xm);
    snam_ref q5 = snam_ir_const_q(ir, 1, 5);
    snam_ir_output(ir, snam_ir_mul(ir, y2, q5));
}

static inline int alg_build(snam_ir *ir, const char *which, int ratio) {
    if (!strcmp(which, "rot")) { alg_build_rot(ir, ratio); return 0; }
    if (!strcmp(which, "wide")) { alg_build_wide(ir, ratio); return 0; }
    return -1;
}
#endif
