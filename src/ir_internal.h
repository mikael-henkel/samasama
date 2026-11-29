#ifndef SNAM_IR_INTERNAL_H
#define SNAM_IR_INTERNAL_H

#include "snam/ir.h"

/* Mapa de alcançabilidade a partir das saídas. O chamador libera o resultado. */
unsigned char *snam_ir_live_nodes(const snam_ir *ir);

#include <stdio.h>

/* Fecha o corpo  static inline void <name>_one(...)  e emite as duas
 * funções públicas: <name>(in, out) para um elemento e
 * <name>_n(in, out, count) para um lote contíguo (in avança ninputs,
 * out avança noutputs por elemento). O lote fica no mesmo arquivo do corpo,
 * então o compilador expande o corpo no laço e não há chamada por elemento. */
void snam_ir_emit_wrappers(FILE *f, const snam_ir *ir, const char *name, const char *in_type);

#endif
