#ifndef SNAM_IR_INTERNAL_H
#define SNAM_IR_INTERNAL_H

#include "snam/ir.h"

/* Mapa de alcançabilidade a partir das saídas. O chamador libera o resultado. */
unsigned char *snam_ir_live_nodes(const snam_ir *ir);

#endif
