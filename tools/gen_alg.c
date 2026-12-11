/*
 * Gera, em tempo de build, o C dos exemplos do modo algébrico.
 *
 *   snam_gen_alg rot|wide alg|strict saida.c nome
 *
 * alg     entradas int64, coordenadas inteiras e uma projeção exata
 * strict  entradas double, f64 estrito (as constantes já arredondadas)
 */
#include <stdio.h>
#include <string.h>
#include "snam/snam.h"
#include "alg_progs.h"

int main(int argc, char **argv) {
    if (argc != 5 || (strcmp(argv[2], "alg") && strcmp(argv[2], "strict"))) {
        fprintf(stderr, "uso: %s rot|wide alg|strict saida.c nome\n", argv[0]);
        return 2;
    }
    const int ratio = strcmp(argv[2], "alg") == 0;
    snam_ir ir;
    snam_ir_init(&ir);
    if (alg_build(&ir, argv[1], ratio)) { fprintf(stderr, "programa desconhecido: %s\n", argv[1]); return 2; }
    FILE *f = fopen(argv[3], "w");
    if (!f) { perror(argv[3]); return 1; }
    snam_status s = ratio ? snam_ir_emit_c_ratio(&ir, f, argv[4]) : snam_ir_emit_c(&ir, f, argv[4], SNAM_FP_STRICT);
    fclose(f);
    snam_ir_clear(&ir);
    if (s) { fprintf(stderr, "erro: %s\n", snam_status_str(s)); return 1; }
    return 0;
}
