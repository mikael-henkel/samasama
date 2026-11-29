/*
 * Gera, em tempo de build, o C do teste dos conjugados do documento antigo:
 *   y = x · (3 + 2√2)(3 − 2√2) + 1/3,   x = n · 2^-27
 * O IR resolve o produto exato antes de existir qualquer entrada.
 *
 *   snam_gen_conj strict saida.c   entrada double x, f64 estrito
 *   snam_gen_conj ratio  saida.c   entrada int64 n, caminho inteiro exato
 */
#include <stdio.h>
#include <string.h>
#include "snam/snam.h"

int main(int argc, char **argv) {
    if (argc != 3 || (strcmp(argv[1], "strict") && strcmp(argv[1], "ratio"))) {
        fprintf(stderr, "uso: %s strict|ratio saida.c\n", argv[0]);
        return 2;
    }
    int ratio = strcmp(argv[1], "ratio") == 0;
    snam_num s2, k;
    snam_num_init(&s2); snam_num_init(&k);
    snam_num_set_sqrt2(&s2);

    snam_ir ir;
    snam_ir_init(&ir);
    snam_ref x = snam_ir_input(&ir, 0);
    if (ratio) {
        snam_ir_input_range(&ir, 0, -INT64_MAX, INT64_MAX);
        x = snam_ir_mul(&ir, x, snam_ir_const_q(&ir, 1, 1ul << 27));
    }
    snam_num_set_si(&k, 3);
    snam_ref three = snam_ir_const(&ir, &k);
    snam_num_set_si(&k, 2);
    snam_ref t = snam_ir_mul(&ir, snam_ir_const(&ir, &k), snam_ir_const(&ir, &s2));
    snam_ref prod = snam_ir_mul(&ir, snam_ir_add(&ir, three, t), snam_ir_sub(&ir, three, t));
    snam_ir_output(&ir, snam_ir_add(&ir, snam_ir_mul(&ir, x, prod), snam_ir_const_q(&ir, 1, 3)));

    FILE *f = fopen(argv[2], "w");
    if (!f) { perror(argv[2]); return 1; }
    snam_status s = ratio ? snam_ir_emit_c_ratio(&ir, f, "snam_conj_ratio")
                          : snam_ir_emit_c(&ir, f, "snam_conj", SNAM_FP_STRICT);
    fclose(f);
    snam_ir_clear(&ir);
    snam_num_clear(&s2); snam_num_clear(&k);
    if (s) { fprintf(stderr, "erro: %s\n", snam_status_str(s)); return 1; }
    return 0;
}
