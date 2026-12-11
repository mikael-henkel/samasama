#ifndef SNAM_IR_INTERNAL_H
#define SNAM_IR_INTERNAL_H

#include "snam/ir.h"

/* Mapa de alcançabilidade a partir das saídas. O chamador libera o resultado. */
unsigned char *snam_ir_live_nodes(const snam_ir *ir);

/* Emite as entradas públicas escalar e em lote depois do corpo <name>_one.
 * Com simd4, tenta <name>_four antes de processar o restante no laço escalar. */
void snam_ir_emit_wrappers(FILE *f, const snam_ir *ir, const char *name, const char *in_type,
                           int simd4);

/* Modo algébrico (emit_alg.c): constantes com raízes quadradas de até 3
 * primos. snam_ir_emit_c_ratio chama quando alguma constante viva não é
 * racional. */
snam_status snam_ir_emit_c_alg(const snam_ir *ir, FILE *f, const char *name);

#endif
