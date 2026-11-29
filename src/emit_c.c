/* SNAM IR → C99. */
#include "ir_internal.h"

#include <math.h>
#include <stdlib.h>

snam_status snam_ir_emit_c(const snam_ir *ir, FILE *f, const char *name, snam_fp_policy pol) {
    if (ir->err) return ir->err;
    unsigned char *live = snam_ir_live_nodes(ir);
    if (!live) return SNAM_ENOMEM;

    double *constants = ir->nconst ? malloc(ir->nconst * sizeof *constants) : NULL;
    if (ir->nconst && !constants) { free(live); return SNAM_ENOMEM; }

    snam_status s = SNAM_OK;
    int uses_fma = 0, reads_input = 0;
    for (uint32_t i = 0; !s && i < ir->n; i++) {
        if (!live[i]) continue;
        const snam_node *n = &ir->nodes[i];
        if (n->op == SNAM_OP_CONST) {
            s = snam_num_to_double(&constants[n->aux], &ir->consts[n->aux]);
            if (!s && !isfinite(constants[n->aux])) s = SNAM_ERANGE;
        } else if (n->op == SNAM_OP_FMA) {
            if (pol == SNAM_FP_STRICT) s = SNAM_EINVAL;
            uses_fma = 1;
        } else if (n->op == SNAM_OP_INPUT) {
            reads_input = 1;
        }
    }
    if (s) { free(constants); free(live); return s; }

    fprintf(f, "/* Gerado pelo SNAM. Não edite.\n"
               " * Compile com contração de FP desligada (-ffp-contract=off no GCC/Clang,\n"
               " * /fp:precise no MSVC): o GCC usa -ffp-contract=fast por padrão e\n"
               " * mudaria os arredondamentos. FMA explícita usa fma() de <math.h>. */\n");
    if (uses_fma) fprintf(f, "#include <math.h>\n");
    fprintf(f, "#include <stddef.h>\n");
    fprintf(f, "\nstatic inline void %s_one(const double *restrict in, double *restrict out)\n{\n", name);
    if (!reads_input) fputs("    (void)in;\n", f);
    if (!ir->noutputs) fputs("    (void)out;\n", f);
    for (uint32_t i = 0; i < ir->n; i++) {
        if (!live[i]) continue;
        const snam_node *n = &ir->nodes[i];
        fprintf(f, "    const double t%u = ", i);
        switch (n->op) {
        case SNAM_OP_CONST: {
            char *txt = snam_num_to_str(&ir->consts[n->aux], SNAM_FMT_ASCII);
            fprintf(f, "%a; /* %s */\n", constants[n->aux], txt ? txt : "?");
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
    for (uint32_t k = 0; k < ir->noutputs; k++) fprintf(f, "    out[%u] = t%u;\n", k, ir->outputs[k]);
    fputs("}\n", f);
    snam_ir_emit_wrappers(f, ir, name, "double", 0);
    free(constants);
    free(live);
    return SNAM_OK;
}
