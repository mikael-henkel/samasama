/*
 * Fuzzing do emissor (modo racional/algébrico): gera um programa aleatório
 * com constantes em Q(√2, √3, √5), emite o C, e grava entradas e saídas
 * esperadas (biblioteca: avaliação exata + arredondamento correto).
 * fuzz/fuzz_emit.sh compila o C gerado com fuzz_emit_main.c e compara bit a
 * bit, no caminho normal e com SNAM_RT_ALG_EXACT_ONLY.
 *
 *   fuzz_emit <semente> saida.c dados.txt     (sai 3 se o emissor recusou)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "snam/snam.h"

static uint64_t rng;
static uint64_t rnd(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static long rr(long lo, long hi) { return lo + (long)(rnd() % (uint64_t)(hi - lo + 1)); }

static int64_t lo_in[2], hi_in[2];
static int nin;

static snam_ref leaf(snam_ir *ir) {
    const int r = (int)(rnd() % 10);
    if (r < 3) return snam_ir_input(ir, (uint32_t)(rnd() % (uint64_t)nin));
    snam_num v, q;
    snam_num_init(&v);
    snam_num_init(&q);
    snam_num_set_q(&v, rr(-9, 9), (unsigned long)rr(1, 12));
    static const long primes[] = {2, 3, 5, 6, 10, 15};
    const int nr = r < 5 ? 0 : r < 8 ? 1 : 2;
    for (int k = 0; k < nr; k++) {
        snam_num_set_root_q(&q, primes[rnd() % 6], 1, 2);
        snam_num t;
        snam_num_init(&t);
        snam_num_set_q(&t, rr(-7, 7), (unsigned long)rr(1, 6));
        snam_num_mul(&q, &q, &t);
        snam_num_add(&v, &v, &q);
        snam_num_clear(&t);
    }
    snam_ref ref = snam_ir_const(ir, &v);
    snam_num_clear(&v);
    snam_num_clear(&q);
    return ref;
}

static snam_ref expr(snam_ir *ir, int depth) {
    if (depth == 0 || rnd() % 4 == 0) return leaf(ir);
    const int r = (int)(rnd() % 10);
    snam_ref a = expr(ir, depth - 1);
    if (r == 9) return snam_ir_neg(ir, a);
    snam_ref b = expr(ir, depth - 1);
    return r < 3 ? snam_ir_add(ir, a, b) : r < 5 ? snam_ir_sub(ir, a, b) : snam_ir_mul(ir, a, b);
}

int main(int argc, char **argv) {
    if (argc != 4) { fprintf(stderr, "uso: %s semente saida.c dados.txt\n", argv[0]); return 2; }
    rng = strtoull(argv[1], NULL, 10) * 2654435761u + 1;
    for (int k = 0; k < 4; k++) rnd();
    snam_ir ir;
    snam_ir_init(&ir);
    nin = (int)rr(1, 2);
    for (int i = 0; i < nin; i++) {
        snam_ir_input(&ir, (uint32_t)i);
        const int bits = (int)rr(1, 40);
        hi_in[i] = (int64_t)1 << bits;
        lo_in[i] = rnd() % 3 ? -hi_in[i] : rr(0, 3);
        if (lo_in[i] > hi_in[i]) lo_in[i] = hi_in[i];
        snam_ir_input_range(&ir, (uint32_t)i, lo_in[i], hi_in[i]);
    }
    const int nout = (int)rr(1, 3);
    for (int k = 0; k < nout; k++) snam_ir_output(&ir, expr(&ir, (int)rr(1, 4)));
    FILE *f = fopen(argv[2], "w");
    if (!f) return 1;
    snam_status s = snam_ir_emit_c_ratio(&ir, f, "fz");
    fclose(f);
    if (s == SNAM_ERANGE || s == SNAM_ENOTREPR) { snam_ir_clear(&ir); return 3; }
    if (s) { fprintf(stderr, "emissor: %s\n", snam_status_str(s)); return 1; }
    FILE *d = fopen(argv[3], "w");
    if (!d) return 1;
    fprintf(d, "%d %d\n", nin, nout);
    snam_num vi[2], vo[3];
    for (int i = 0; i < 2; i++) snam_num_init(&vi[i]);
    for (int k = 0; k < 3; k++) snam_num_init(&vo[k]);
    for (int n = 0; n < 300; n++) {
        int64_t in[2];
        for (int i = 0; i < nin; i++) {
            const uint64_t span = (uint64_t)(hi_in[i] - lo_in[i]);
            const int e = (int)(rnd() % 8);
            in[i] = e == 0 ? lo_in[i] : e == 1 ? hi_in[i] : e == 2 ? (lo_in[i] <= 0 ? 0 : lo_in[i])
                  : lo_in[i] + (int64_t)(rnd() % (span + 1));
            snam_num_set_si(&vi[i], in[i]);
            fprintf(d, "%lld ", (long long)in[i]);
        }
        if (snam_ir_eval(&ir, vi, vo)) { fprintf(stderr, "eval falhou\n"); return 1; }
        for (int k = 0; k < nout; k++) {
            double x;
            if (snam_num_to_double(&x, &vo[k])) { fprintf(stderr, "to_double falhou\n"); return 1; }
            uint64_t b;
            memcpy(&b, &x, sizeof b);
            fprintf(d, "%016llx ", (unsigned long long)b);
        }
        fputc('\n', d);
    }
    fclose(d);
    for (int i = 0; i < 2; i++) snam_num_clear(&vi[i]);
    for (int k = 0; k < 3; k++) snam_num_clear(&vo[k]);
    snam_ir_clear(&ir);
    return 0;
}
