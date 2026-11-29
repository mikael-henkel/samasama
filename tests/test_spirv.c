/*
 * Emissor SPIR-V: estrutura do módulo, erros e referência f32.
 * Com um diretório como argumento, grava os módulos ali (.spv) para o
 * spirv-val conferir no ctest.
 */
#include <string.h>
#include "snam/snam.h"
#include "spv_cases.h"
#include "check.h"

/* Conta instruções com um opcode e, se dec >= 0, OpDecorate com essa decoração. */
static unsigned count_ins(const uint32_t *w, size_t n, uint32_t op, int dec) {
    unsigned c = 0;
    for (size_t at = 5; at < n;) {
        const uint32_t len = w[at] >> 16, code = w[at] & 0xffff;
        if (len == 0) return 0;
        if (code == op && (dec < 0 || (at + 2 < n && w[at + 2] == (uint32_t)dec))) c++;
        at += len;
    }
    return c;
}

static void save(const char *dir, const char *name, const uint32_t *w, size_t n) {
    if (!dir) return;
    char path[1024];
    snprintf(path, sizeof path, "%s/%s.spv", dir, name);
    FILE *f = fopen(path, "wb");
    CHECK(f != NULL);
    if (!f) return;
    CHECK(fwrite(w, sizeof *w, n, f) == n);
    fclose(f);
}

static void emit_case(const char *dir, const char *name, snam_ir *ir, unsigned flags, unsigned arith) {
    uint32_t *w = NULL;
    size_t n = 0;
    CHECK_OK(snam_ir_emit_spirv(ir, flags, &w, &n));
    if (!w) return;
    CHECK(n > 5 && w[0] == 0x07230203u && w[1] == 0x00010300u);
    CHECK(w[3] > 1);
    const unsigned nocontract = count_ins(w, n, 71, 42);
    const unsigned rte = count_ins(w, n, 16, 4462);
    if (flags & SNAM_SPV_RELAXED) {
        CHECK(nocontract == 0);
        CHECK(rte == 0);
    } else {
        CHECK(nocontract == arith);   /* toda operação aritmética decorada */
        CHECK(rte == 1);
    }
    save(dir, name, w, n);
    free(w);
}

int main(int argc, char **argv) {
    const char *dir = argc > 1 ? argv[1] : NULL;
    snam_ir ir;

    snam_ir_init(&ir);
    spv_case_poly(&ir);
    emit_case(dir, "poly", &ir, 0, 6);
    emit_case(dir, "poly_relaxed", &ir, SNAM_SPV_RELAXED, 0);
    emit_case(dir, "poly_denorm", &ir, SNAM_SPV_DENORM_PRESERVE, 6);
    /* referência f32: um arredondamento por operação */
    {
        const float x = 1.25f;
        float y;
        CHECK_OK(snam_ir_eval_f32(&ir, &x, &y));
        float s3, s2, pi, third;
        snam_num v;
        snam_num_init(&v);
        snam_num_set_sqrt3(&v); snam_num_to_float(&s3, &v);
        snam_num_set_sqrt2(&v); snam_num_to_float(&s2, &v);
        snam_num_set_pi(&v); snam_num_to_float(&pi, &v);
        snam_num_set_q(&v, 1, 3); snam_num_to_float(&third, &v);
        snam_num_clear(&v);
        volatile float t = x * s3;
        t = t + third; t = t * x; t = t - s2; t = t * x; t = t + pi;
        CHECK(memcmp(&y, (const void *)&t, sizeof y) == 0);
    }
    snam_ir_clear(&ir);

    snam_ir_init(&ir);
    spv_case_tri(&ir, 8);
    emit_case(dir, "tri_grid", &ir, SNAM_SPV_GRID2D, 8);
    emit_case(dir, "tri_buffer", &ir, 0, 8);
    snam_ir_clear(&ir);

    for (int k = 0; k < 8; k++) {
        snam_ir_init(&ir);
        spv_case_random(&ir, 1 + (unsigned)(k % 3), 30, 1 + (unsigned)(k % 2));
        uint32_t *w = NULL;
        size_t n = 0;
        CHECK_OK(snam_ir_emit_spirv(&ir, 0, &w, &n));
        char name[32];
        snprintf(name, sizeof name, "random%d", k);
        if (w) save(dir, name, w, n);
        free(w);
        snam_ir_clear(&ir);
    }

    /* erros: FMA, grade com 3 entradas, constante fora de f32 */
    snam_ir_init(&ir);
    {
        snam_ref a = snam_ir_input(&ir, 0), b = snam_ir_input(&ir, 1), c = snam_ir_input(&ir, 2);
        snam_ir_output(&ir, snam_ir_add(&ir, snam_ir_mul(&ir, a, b), c));
        uint32_t *w = (uint32_t *)1;
        size_t n = 7;
        CHECK(snam_ir_emit_spirv(&ir, SNAM_SPV_GRID2D, &w, &n) == SNAM_EINVAL);
        CHECK(w == NULL && n == 0);
        snam_ir_contract_fma(&ir);
        CHECK(snam_ir_emit_spirv(&ir, 0, &w, &n) == SNAM_EINVAL);
        CHECK(snam_ir_emit_spirv(&ir, 0, NULL, &n) == SNAM_EINVAL);
    }
    snam_ir_clear(&ir);
    snam_ir_init(&ir);
    {
        snam_num big;
        snam_num_init(&big);
        mpq_t q;
        mpq_init(q);
        mpz_ui_pow_ui(mpq_numref(q), 10, 39);
        snam_num_set_mpq(&big, q);
        mpq_clear(q);
        snam_ir_output(&ir, snam_ir_mul(&ir, snam_ir_input(&ir, 0), snam_ir_const(&ir, &big)));
        uint32_t *w = NULL;
        size_t n = 0;
        CHECK(snam_ir_emit_spirv(&ir, 0, &w, &n) == SNAM_ERANGE);
        snam_num_clear(&big);
    }
    snam_ir_clear(&ir);
    CHECK_DONE();
}
