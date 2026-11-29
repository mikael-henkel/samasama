/* SNAM IR → C99. */
#include "snam/ir.h"

#include <stdlib.h>

snam_status snam_ir_emit_c(const snam_ir *ir, FILE *f, const char *name, snam_fp_policy pol) {
    if (ir->err) return ir->err;
    unsigned char *live = calloc(ir->n ? ir->n : 1, 1);
    if (!live) return SNAM_ENOMEM;
    for (uint32_t k = 0; k < ir->noutputs; k++) live[ir->outputs[k]] = 1;
    /* operandos sempre têm índice menor: uma varredura reversa basta */
    int uses_fma = 0;
    for (uint32_t i = ir->n; i-- > 0;) {
        if (!live[i]) continue;
        const snam_node *n = &ir->nodes[i];
        if (n->op == SNAM_OP_CONST || n->op == SNAM_OP_INPUT) continue;
        if (n->op == SNAM_OP_FMA) uses_fma = 1;
        if (n->a != SNAM_REF_NONE) live[n->a] = 1;
        if (n->b != SNAM_REF_NONE) live[n->b] = 1;
        if (n->c != SNAM_REF_NONE) live[n->c] = 1;
    }
    if (uses_fma && pol == SNAM_FP_STRICT) { free(live); return SNAM_EINVAL; }

    fprintf(f, "/* Gerado pelo SNAM. Não edite.\n"
               " * Compile com contração de FP desligada (-ffp-contract=off no GCC/Clang,\n"
               " * /fp:precise no MSVC): o GCC usa -ffp-contract=fast por padrão e\n"
               " * mudaria os arredondamentos. FMA explícita usa fma() de <math.h>. */\n");
    if (uses_fma) fprintf(f, "#include <math.h>\n");
    fprintf(f, "\nvoid %s(const double *restrict in, double *restrict out)\n{\n", name);
    snam_status s = SNAM_OK;
    for (uint32_t i = 0; !s && i < ir->n; i++) {
        if (!live[i]) continue;
        const snam_node *n = &ir->nodes[i];
        fprintf(f, "    const double t%u = ", i);
        switch (n->op) {
        case SNAM_OP_CONST: {
            double d;
            s = snam_num_to_double(&d, &ir->consts[n->aux]);
            char *txt = snam_num_to_str(&ir->consts[n->aux], SNAM_FMT_ASCII);
            fprintf(f, "%a; /* %s */\n", d, txt ? txt : "?");
            free(txt);
            break;
        }
        case SNAM_OP_INPUT: fprintf(f, "in[%u];\n", n->aux); break;
        case SNAM_OP_ADD: fprintf(f, "t%u + t%u;\n", n->a, n->b); break;
        case SNAM_OP_SUB: fprintf(f, "t%u - t%u;\n", n->a, n->b); break;
        case SNAM_OP_MUL: fprintf(f, "t%u * t%u;\n", n->a, n->b); break;
        case SNAM_OP_NEG: fprintf(f, "-t%u;\n", n->a); break;
        case SNAM_OP_FMA: fprintf(f, "fma(t%u, t%u, t%u);\n", n->a, n->b, n->c); break;
        }
    }
    for (uint32_t k = 0; !s && k < ir->noutputs; k++) fprintf(f, "    out[%u] = t%u;\n", k, ir->outputs[k]);
    fprintf(f, "}\n");
    free(live);
    return s;
}
