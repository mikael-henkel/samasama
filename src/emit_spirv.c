/*
 * SNAM IR → SPIR-V (compute shader para Vulkan), f32 estrito.
 *
 * Cada operação vira uma instrução float32 com a decoração NoContraction,
 * para o driver não fundir mul+add em FMA nem reassociar. O módulo declara
 * RoundingModeRTE (SPV_KHR_float_controls): sem isso o Vulkan deixa o modo
 * de arredondamento a critério da implementação. OpFAdd, OpFSub, OpFMul e
 * OpConvertUToF são corretamente arredondados no Vulkan; com RTE o
 * resultado fica definido bit a bit e igual a snam_ir_eval_f32.
 *
 * O binário é montado direto, palavra por palavra, sem dependências.
 */
#include "ir_internal.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

/* opcodes e enums do SPIR-V usados aqui */
enum {
    OP_NAME = 5, OP_EXTENSION = 10, OP_MEMORY_MODEL = 14, OP_ENTRY_POINT = 15,
    OP_EXECUTION_MODE = 16, OP_CAPABILITY = 17, OP_TYPE_VOID = 19, OP_TYPE_BOOL = 20,
    OP_TYPE_INT = 21, OP_TYPE_FLOAT = 22, OP_TYPE_VECTOR = 23, OP_TYPE_RUNTIME_ARRAY = 29,
    OP_TYPE_STRUCT = 30, OP_TYPE_POINTER = 32, OP_TYPE_FUNCTION = 33, OP_CONSTANT = 43,
    OP_FUNCTION = 54, OP_FUNCTION_END = 56, OP_VARIABLE = 59, OP_LOAD = 61, OP_STORE = 62,
    OP_ACCESS_CHAIN = 65, OP_DECORATE = 71, OP_MEMBER_DECORATE = 72,
    OP_COMPOSITE_EXTRACT = 81, OP_CONVERT_U_TO_F = 112, OP_FNEGATE = 127, OP_IADD = 128,
    OP_FADD = 129, OP_FSUB = 131, OP_IMUL = 132, OP_FMUL = 133, OP_LOGICAL_AND = 167,
    OP_ULESS_THAN = 176, OP_SELECTION_MERGE = 247, OP_LABEL = 248, OP_BRANCH = 249,
    OP_BRANCH_CONDITIONAL = 250, OP_RETURN = 253,

    CAP_SHADER = 1, CAP_DENORM_PRESERVE = 4464, CAP_SZ_INF_NAN = 4466, CAP_RTE = 4467,
    MODE_LOCAL_SIZE = 17, MODE_DENORM_PRESERVE = 4459, MODE_SZ_INF_NAN = 4461, MODE_RTE = 4462,
    DEC_BLOCK = 2, DEC_ARRAY_STRIDE = 6, DEC_BUILTIN = 11, DEC_NON_WRITABLE = 24,
    DEC_BINDING = 33, DEC_DESCRIPTOR_SET = 34, DEC_OFFSET = 35, DEC_NO_CONTRACTION = 42,
    BUILTIN_GLOBAL_INVOCATION_ID = 28,
    SC_INPUT = 1, SC_PUSH_CONSTANT = 9, SC_STORAGE_BUFFER = 12,
    EXEC_GLCOMPUTE = 5, MEM_GLSL450 = 1
};

typedef struct { uint32_t *w; size_t n, cap; int oom; } wbuf;

static void put(wbuf *b, uint32_t v) {
    if (b->oom) return;
    if (b->n == b->cap) {
        size_t cap = b->cap ? 2 * b->cap : 64;
        uint32_t *p = realloc(b->w, cap * sizeof *p);
        if (!p) { b->oom = 1; return; }
        b->w = p;
        b->cap = cap;
    }
    b->w[b->n++] = v;
}
/* instrução com até 8 operandos: palavra 0 = (contagem << 16) | opcode */
static void ins(wbuf *b, uint32_t op, unsigned n, const uint32_t *ops) {
    put(b, ((uint32_t)(n + 1) << 16) | op);
    for (unsigned i = 0; i < n; i++) put(b, ops[i]);
}
#define INS(b, op, ...) do { const uint32_t ops_[] = {__VA_ARGS__}; \
    ins((b), (op), (unsigned)(sizeof ops_ / sizeof ops_[0]), ops_); } while (0)

/* instrução com uma string literal no fim (UTF-8, terminada em zero) */
static void ins_str(wbuf *b, uint32_t op, const uint32_t *pre, unsigned npre, const char *s) {
    const size_t len = strlen(s) + 1, words = (len + 3) / 4;
    put(b, ((uint32_t)(1 + npre + words) << 16) | op);
    for (unsigned i = 0; i < npre; i++) put(b, pre[i]);
    for (size_t k = 0; k < words; k++) {
        uint32_t v = 0;
        for (size_t c = 0; c < 4; c++) {
            const size_t at = 4 * k + c;
            if (at < len) v |= (uint32_t)(unsigned char)s[at] << (8 * c);
        }
        put(b, v);
    }
}

typedef struct {
    wbuf pre, dec, glob, fn;
    uint32_t next;
    uint32_t t_uint, uconst_val[16], uconst_id[16];
    unsigned nuconst;
} spv;

static uint32_t uconst(spv *s, uint32_t v) {
    for (unsigned i = 0; i < s->nuconst; i++) if (s->uconst_val[i] == v) return s->uconst_id[i];
    const uint32_t id = s->next++;
    INS(&s->glob, OP_CONSTANT, s->t_uint, id, v);
    if (s->nuconst < 16) { s->uconst_val[s->nuconst] = v; s->uconst_id[s->nuconst++] = id; }
    return id;
}

snam_status snam_ir_emit_spirv(const snam_ir *ir, unsigned flags, uint32_t **words, size_t *nwords) {
    if (!words || !nwords) return SNAM_EINVAL;
    *words = NULL;
    *nwords = 0;
    if (ir->err) return ir->err;
    const int grid = (flags & SNAM_SPV_GRID2D) != 0;
    const int relaxed = (flags & SNAM_SPV_RELAXED) != 0;
    if (relaxed) flags = (flags & SNAM_SPV_GRID2D) | SNAM_SPV_NO_SZ_INF_NAN;
    if (grid && ir->ninputs > 2) return SNAM_EINVAL;
    unsigned char *live = snam_ir_live_nodes(ir);
    if (!live) return SNAM_ENOMEM;

    float *constants = ir->nconst ? malloc(ir->nconst * sizeof *constants) : NULL;
    uint32_t *id = malloc((ir->n ? ir->n : 1) * sizeof *id);
    snam_status st = (ir->nconst && !constants) || !id ? SNAM_ENOMEM : SNAM_OK;
    for (uint32_t i = 0; !st && i < ir->n; i++) {
        if (!live[i]) continue;
        const snam_node *n = &ir->nodes[i];
        if (n->op == SNAM_OP_FMA) st = SNAM_EINVAL;   /* Vulkan não garante FMA fundida */
        if (n->op == SNAM_OP_CONST) {
            st = snam_num_to_float(&constants[n->aux], &ir->consts[n->aux]);
            if (!st && !isfinite(constants[n->aux])) st = SNAM_ERANGE;
        }
    }
    if (st) { free(constants); free(id); free(live); return st; }

    spv s;
    memset(&s, 0, sizeof s);
    s.next = 1;
    const uint32_t f_main = s.next++, v_gid = s.next++;

    /* preâmbulo */
    INS(&s.pre, OP_CAPABILITY, CAP_SHADER);
    if (!relaxed) INS(&s.pre, OP_CAPABILITY, CAP_RTE);
    if (!(flags & SNAM_SPV_NO_SZ_INF_NAN)) INS(&s.pre, OP_CAPABILITY, CAP_SZ_INF_NAN);
    if (flags & SNAM_SPV_DENORM_PRESERVE) INS(&s.pre, OP_CAPABILITY, CAP_DENORM_PRESERVE);
    if (!relaxed) ins_str(&s.pre, OP_EXTENSION, NULL, 0, "SPV_KHR_float_controls");
    INS(&s.pre, OP_MEMORY_MODEL, 0, MEM_GLSL450);
    {
        const uint32_t pre[] = {EXEC_GLCOMPUTE, f_main};
        const size_t len = strlen("main") + 1, w = (len + 3) / 4;
        put(&s.pre, ((uint32_t)(1 + 2 + w + 1) << 16) | OP_ENTRY_POINT);
        put(&s.pre, pre[0]);
        put(&s.pre, pre[1]);
        put(&s.pre, 0x6e69616du);   /* "main" */
        put(&s.pre, 0);
        put(&s.pre, v_gid);
    }
    if (grid) INS(&s.pre, OP_EXECUTION_MODE, f_main, MODE_LOCAL_SIZE, 8, 8, 1);
    else INS(&s.pre, OP_EXECUTION_MODE, f_main, MODE_LOCAL_SIZE, 64, 1, 1);
    if (!relaxed) INS(&s.pre, OP_EXECUTION_MODE, f_main, MODE_RTE, 32);
    if (!(flags & SNAM_SPV_NO_SZ_INF_NAN)) INS(&s.pre, OP_EXECUTION_MODE, f_main, MODE_SZ_INF_NAN, 32);
    if (flags & SNAM_SPV_DENORM_PRESERVE) INS(&s.pre, OP_EXECUTION_MODE, f_main, MODE_DENORM_PRESERVE, 32);
    ins_str(&s.pre, OP_NAME, &f_main, 1, "main");

    /* tipos */
    const uint32_t t_void = s.next++, t_fn = s.next++, t_bool = s.next++;
    s.t_uint = s.next++;
    const uint32_t t_float = s.next++, t_v3u = s.next++, t_p_in_v3u = s.next++;
    const uint32_t t_rarr = s.next++, t_buf = s.next++, t_p_sb_buf = s.next++, t_p_sb_f = s.next++;
    const uint32_t t_pc = s.next++, t_p_pc = s.next++, t_p_pc_u = s.next++;
    const uint32_t v_in = s.next++, v_out = s.next++, v_pc = s.next++;
    INS(&s.glob, OP_TYPE_VOID, t_void);
    INS(&s.glob, OP_TYPE_FUNCTION, t_fn, t_void);
    INS(&s.glob, OP_TYPE_BOOL, t_bool);
    INS(&s.glob, OP_TYPE_INT, s.t_uint, 32, 0);
    INS(&s.glob, OP_TYPE_FLOAT, t_float, 32);
    INS(&s.glob, OP_TYPE_VECTOR, t_v3u, s.t_uint, 3);
    INS(&s.glob, OP_TYPE_POINTER, t_p_in_v3u, SC_INPUT, t_v3u);
    INS(&s.glob, OP_TYPE_RUNTIME_ARRAY, t_rarr, t_float);
    INS(&s.glob, OP_TYPE_STRUCT, t_buf, t_rarr);
    INS(&s.glob, OP_TYPE_POINTER, t_p_sb_buf, SC_STORAGE_BUFFER, t_buf);
    INS(&s.glob, OP_TYPE_POINTER, t_p_sb_f, SC_STORAGE_BUFFER, t_float);
    INS(&s.glob, OP_TYPE_STRUCT, t_pc, s.t_uint, s.t_uint);
    INS(&s.glob, OP_TYPE_POINTER, t_p_pc, SC_PUSH_CONSTANT, t_pc);
    INS(&s.glob, OP_TYPE_POINTER, t_p_pc_u, SC_PUSH_CONSTANT, s.t_uint);
    INS(&s.glob, OP_VARIABLE, t_p_in_v3u, v_gid, SC_INPUT);
    const int reads_buffer = !grid && ir->ninputs > 0;
    if (reads_buffer) INS(&s.glob, OP_VARIABLE, t_p_sb_buf, v_in, SC_STORAGE_BUFFER);
    INS(&s.glob, OP_VARIABLE, t_p_sb_buf, v_out, SC_STORAGE_BUFFER);
    INS(&s.glob, OP_VARIABLE, t_p_pc, v_pc, SC_PUSH_CONSTANT);

    /* decorações da interface */
    INS(&s.dec, OP_DECORATE, v_gid, DEC_BUILTIN, BUILTIN_GLOBAL_INVOCATION_ID);
    INS(&s.dec, OP_DECORATE, t_rarr, DEC_ARRAY_STRIDE, 4);
    INS(&s.dec, OP_DECORATE, t_buf, DEC_BLOCK);
    INS(&s.dec, OP_MEMBER_DECORATE, t_buf, 0, DEC_OFFSET, 0);
    if (reads_buffer) {
        INS(&s.dec, OP_DECORATE, v_in, DEC_DESCRIPTOR_SET, 0);
        INS(&s.dec, OP_DECORATE, v_in, DEC_BINDING, 0);
        INS(&s.dec, OP_DECORATE, v_in, DEC_NON_WRITABLE);
    }
    INS(&s.dec, OP_DECORATE, v_out, DEC_DESCRIPTOR_SET, 0);
    INS(&s.dec, OP_DECORATE, v_out, DEC_BINDING, 1);
    INS(&s.dec, OP_DECORATE, t_pc, DEC_BLOCK);
    INS(&s.dec, OP_MEMBER_DECORATE, t_pc, 0, DEC_OFFSET, 0);
    INS(&s.dec, OP_MEMBER_DECORATE, t_pc, 1, DEC_OFFSET, 4);

    /* constantes do grafo, arredondadas uma vez para f32 */
    for (uint32_t i = 0; i < ir->n; i++) {
        if (!live[i] || ir->nodes[i].op != SNAM_OP_CONST) continue;
        uint32_t bits;
        memcpy(&bits, &constants[ir->nodes[i].aux], sizeof bits);
        id[i] = s.next++;
        INS(&s.glob, OP_CONSTANT, t_float, id[i], bits);
    }
    const uint32_t c0 = uconst(&s, 0), c1 = uconst(&s, 1);

    /* corpo: if (índice válido) { carrega, calcula, guarda } */
    const uint32_t l_entry = s.next++, l_body = s.next++, l_end = s.next++;
    const uint32_t r_g = s.next++, r_x = s.next++;
    INS(&s.fn, OP_FUNCTION, t_void, f_main, 0, t_fn);
    INS(&s.fn, OP_LABEL, l_entry);
    INS(&s.fn, OP_LOAD, t_v3u, r_g, v_gid);
    INS(&s.fn, OP_COMPOSITE_EXTRACT, s.t_uint, r_x, r_g, 0);
    uint32_t r_ok, r_idx, r_y = 0;
    {
        const uint32_t p0 = s.next++, lim0 = s.next++, ok0 = s.next++;
        INS(&s.fn, OP_ACCESS_CHAIN, t_p_pc_u, p0, v_pc, c0);
        INS(&s.fn, OP_LOAD, s.t_uint, lim0, p0);
        INS(&s.fn, OP_ULESS_THAN, t_bool, ok0, r_x, lim0);
        if (grid) {
            const uint32_t p1 = s.next++, lim1 = s.next++, ok1 = s.next++, both = s.next++;
            const uint32_t row = s.next++, idx = s.next++;
            r_y = s.next++;
            INS(&s.fn, OP_COMPOSITE_EXTRACT, s.t_uint, r_y, r_g, 1);
            INS(&s.fn, OP_ACCESS_CHAIN, t_p_pc_u, p1, v_pc, c1);
            INS(&s.fn, OP_LOAD, s.t_uint, lim1, p1);
            INS(&s.fn, OP_ULESS_THAN, t_bool, ok1, r_y, lim1);
            INS(&s.fn, OP_LOGICAL_AND, t_bool, both, ok0, ok1);
            INS(&s.fn, OP_IMUL, s.t_uint, row, r_y, lim0);
            INS(&s.fn, OP_IADD, s.t_uint, idx, row, r_x);
            r_ok = both;
            r_idx = idx;
        } else {
            r_ok = ok0;
            r_idx = r_x;
        }
    }
    INS(&s.fn, OP_SELECTION_MERGE, l_end, 0);
    INS(&s.fn, OP_BRANCH_CONDITIONAL, r_ok, l_body, l_end);
    INS(&s.fn, OP_LABEL, l_body);

    uint32_t in_base = 0;
    if (reads_buffer) {
        in_base = s.next++;
        INS(&s.fn, OP_IMUL, s.t_uint, in_base, r_idx, uconst(&s, ir->ninputs));
    }
    for (uint32_t i = 0; i < ir->n; i++) {
        if (!live[i]) continue;
        const snam_node *n = &ir->nodes[i];
        if (n->op == SNAM_OP_CONST) continue;
        if (n->op == SNAM_OP_INPUT) {
            id[i] = s.next++;
            if (grid) {
                INS(&s.fn, OP_CONVERT_U_TO_F, t_float, id[i], n->aux == 0 ? r_x : r_y);
            } else {
                const uint32_t at = s.next++, ptr = s.next++;
                INS(&s.fn, OP_IADD, s.t_uint, at, in_base, uconst(&s, n->aux));
                INS(&s.fn, OP_ACCESS_CHAIN, t_p_sb_f, ptr, v_in, c0, at);
                INS(&s.fn, OP_LOAD, t_float, id[i], ptr);
            }
            continue;
        }
        id[i] = s.next++;
        switch (n->op) {
        case SNAM_OP_ADD: INS(&s.fn, OP_FADD, t_float, id[i], id[n->a], id[n->b]); break;
        case SNAM_OP_SUB: INS(&s.fn, OP_FSUB, t_float, id[i], id[n->a], id[n->b]); break;
        case SNAM_OP_MUL: INS(&s.fn, OP_FMUL, t_float, id[i], id[n->a], id[n->b]); break;
        case SNAM_OP_NEG: INS(&s.fn, OP_FNEGATE, t_float, id[i], id[n->a]); break;
        default: break;   /* CONST, INPUT e FMA já tratados */
        }
        if (!relaxed) INS(&s.dec, OP_DECORATE, id[i], DEC_NO_CONTRACTION);
    }
    if (ir->noutputs) {
        const uint32_t out_base = s.next++;
        INS(&s.fn, OP_IMUL, s.t_uint, out_base, r_idx, uconst(&s, ir->noutputs));
        for (uint32_t k = 0; k < ir->noutputs; k++) {
            const uint32_t at = s.next++, ptr = s.next++;
            INS(&s.fn, OP_IADD, s.t_uint, at, out_base, uconst(&s, k));
            INS(&s.fn, OP_ACCESS_CHAIN, t_p_sb_f, ptr, v_out, c0, at);
            INS(&s.fn, OP_STORE, ptr, id[ir->outputs[k]]);
        }
    }
    INS(&s.fn, OP_BRANCH, l_end);
    INS(&s.fn, OP_LABEL, l_end);
    put(&s.fn, (1u << 16) | OP_RETURN);
    put(&s.fn, (1u << 16) | OP_FUNCTION_END);

    st = s.pre.oom || s.dec.oom || s.glob.oom || s.fn.oom ? SNAM_ENOMEM : SNAM_OK;
    const size_t total = 5 + s.pre.n + s.dec.n + s.glob.n + s.fn.n;
    uint32_t *outw = st ? NULL : malloc(total * sizeof *outw);
    if (!st && !outw) st = SNAM_ENOMEM;
    if (!st) {
        outw[0] = 0x07230203u;      /* número mágico */
        outw[1] = 0x00010300u;      /* SPIR-V 1.3 (Vulkan 1.1) */
        outw[2] = 0;                /* gerador */
        outw[3] = s.next;           /* limite de ids */
        outw[4] = 0;
        size_t at = 5;
        memcpy(outw + at, s.pre.w, s.pre.n * sizeof *outw); at += s.pre.n;
        memcpy(outw + at, s.dec.w, s.dec.n * sizeof *outw); at += s.dec.n;
        memcpy(outw + at, s.glob.w, s.glob.n * sizeof *outw); at += s.glob.n;
        memcpy(outw + at, s.fn.w, s.fn.n * sizeof *outw);
        *words = outw;
        *nwords = total;
    }
    free(s.pre.w); free(s.dec.w); free(s.glob.w); free(s.fn.w);
    free(constants); free(id); free(live);
    return st;
}

snam_status snam_ir_eval_f32(const snam_ir *ir, const float *in, float *out) {
    if (ir->err) return ir->err;
    unsigned char *live = snam_ir_live_nodes(ir);
    float *v = malloc((ir->n ? ir->n : 1) * sizeof *v);
    snam_status st = !live || !v ? SNAM_ENOMEM : SNAM_OK;
    for (uint32_t i = 0; !st && i < ir->n; i++) {
        if (!live[i]) continue;
        const snam_node *n = &ir->nodes[i];
        switch (n->op) {
        case SNAM_OP_CONST:
            st = snam_num_to_float(&v[i], &ir->consts[n->aux]);
            if (!st && !isfinite(v[i])) st = SNAM_ERANGE;
            break;
        case SNAM_OP_INPUT: v[i] = in[n->aux]; break;
        case SNAM_OP_ADD: v[i] = v[n->a] + v[n->b]; break;
        case SNAM_OP_SUB: v[i] = v[n->a] - v[n->b]; break;
        case SNAM_OP_MUL: v[i] = v[n->a] * v[n->b]; break;
        case SNAM_OP_NEG: v[i] = -v[n->a]; break;
        case SNAM_OP_FMA: st = SNAM_EINVAL; break;
        }
    }
    if (!st) for (uint32_t k = 0; k < ir->noutputs; k++) out[k] = v[ir->outputs[k]];
    free(v);
    free(live);
    return st;
}
