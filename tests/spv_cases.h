/* Grafos usados pelos testes de SPIR-V (validação e execução no Vulkan). */
#ifndef SNAM_SPV_CASES_H
#define SNAM_SPV_CASES_H
#include "snam/snam.h"

static snam_ref spv_const_fn(snam_ir *ir, snam_status (*set)(snam_num *)) {
    snam_num v;
    snam_num_init(&v);
    set(&v);
    snam_ref r = snam_ir_const(ir, &v);
    snam_num_clear(&v);
    return r;
}

/* ((x·√3 + 1/3)·x − √2)·x + π : cadeias mul+add que um driver fundiria. */
static void spv_case_poly(snam_ir *ir) {
    snam_ref x = snam_ir_input(ir, 0);
    snam_ref s3 = spv_const_fn(ir, snam_num_set_sqrt3), s2 = spv_const_fn(ir, snam_num_set_sqrt2);
    snam_ref pi = spv_const_fn(ir, snam_num_set_pi);
    snam_ref t = snam_ir_add(ir, snam_ir_mul(ir, x, s3), snam_ir_const_q(ir, 1, 3));
    t = snam_ir_sub(ir, snam_ir_mul(ir, t, x), s2);
    t = snam_ir_add(ir, snam_ir_mul(ir, t, x), pi);
    snam_ir_output(ir, t);
}

/*
 * Grade triangular de nível L (N = 2^L) do triângulo equilátero de lado 1
 * girado 30°: A = (1000 + 1/3, 2000), B = A + (√3/2, 1/2), C = A + (0, 1).
 * Vértice (i, j): P = A + i·(B − A)/N + j·(C − B)/N. Os coeficientes são
 * exatos (em Q(√3)) e só arredondam uma vez, para f32.
 */
static void spv_case_tri(snam_ir *ir, unsigned level) {
    const unsigned long n = 1ul << level;
    snam_ref i = snam_ir_input(ir, 0), j = snam_ir_input(ir, 1);
    snam_num s3h, k;
    snam_num_init(&s3h);
    snam_num_init(&k);
    snam_num_set_sqrt3(&s3h);
    snam_num_set_q(&k, 1, 2 * n);
    snam_num_mul(&s3h, &s3h, &k);                       /* √3/(2N) */
    const snam_ref bx = snam_ir_const(ir, &s3h);
    const snam_ref by = snam_ir_const_q(ir, 1, 2 * n);   /* (B − A).y / N */
    const snam_ref cy = snam_ir_const_q(ir, 1, 2 * n);   /* (C − B).y / N */
    snam_num_neg(&s3h, &s3h);
    const snam_ref cx = snam_ir_const(ir, &s3h);         /* (C − B).x / N */
    const snam_ref ax = snam_ir_const_q(ir, 3001, 3), ay = snam_ir_const_q(ir, 2000, 1);
    snam_ir_output(ir, snam_ir_add(ir, ax, snam_ir_add(ir, snam_ir_mul(ir, i, bx), snam_ir_mul(ir, j, cx))));
    snam_ir_output(ir, snam_ir_add(ir, ay, snam_ir_add(ir, snam_ir_mul(ir, i, by), snam_ir_mul(ir, j, cy))));
    snam_num_clear(&s3h);
    snam_num_clear(&k);
}

/* Grafo aleatório com nin entradas, ~nodes operações e nout saídas. */
static uint64_t spv_rng = 0x2545f4914f6cdd1dull;
static uint64_t spv_rnd(void) {
    spv_rng ^= spv_rng << 13; spv_rng ^= spv_rng >> 7; spv_rng ^= spv_rng << 17;
    return spv_rng;
}
static void spv_case_random(snam_ir *ir, unsigned nin, unsigned nodes, unsigned nout) {
    snam_ref pool[256];
    unsigned np = 0;
    for (unsigned k = 0; k < nin; k++) pool[np++] = snam_ir_input(ir, k);
    pool[np++] = spv_const_fn(ir, snam_num_set_sqrt2);
    pool[np++] = spv_const_fn(ir, snam_num_set_sqrt3);
    pool[np++] = snam_ir_const_q(ir, 1, 7);
    pool[np++] = snam_ir_const_q(ir, -5, 3);
    while (np < nodes && np < 256) {
        const snam_ref a = pool[spv_rnd() % np], b = pool[spv_rnd() % np];
        snam_ref r;
        switch (spv_rnd() % 4) {
        case 0: r = snam_ir_add(ir, a, b); break;
        case 1: r = snam_ir_sub(ir, a, b); break;
        case 2: r = snam_ir_mul(ir, a, b); break;
        default: r = snam_ir_neg(ir, a); break;
        }
        pool[np++] = r;
    }
    for (unsigned k = 0; k < nout; k++) snam_ir_output(ir, pool[np - 1 - k]);
}
#endif
