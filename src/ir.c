/* SNAM IR — construção com dobra exata, reuso de nós e avaliação exata. */
#include "ir_internal.h"

#include <stdlib.h>
#include <string.h>

static void fail(snam_ir *ir, snam_status s) { if (!ir->err) ir->err = s; }

static int valid_ref(snam_ir *ir, snam_ref ref) {
    if (ref < ir->n) return 1;
    fail(ir, SNAM_EINVAL);
    return 0;
}

void snam_ir_init(snam_ir *ir) { memset(ir, 0, sizeof *ir); }

void snam_ir_clear(snam_ir *ir) {
    for (uint32_t i = 0; i < ir->nconst; i++) snam_num_clear(&ir->consts[i]);
    free(ir->consts);
    free(ir->nodes);
    free(ir->outputs);
    free(ir->hash);
    free(ir->in_lo);
    free(ir->in_hi);
    free(ir->in_has);
    memset(ir, 0, sizeof *ir);
}

void snam_ir_input_range(snam_ir *ir, uint32_t index, int64_t lo, int64_t hi) {
    if (ir->err) return;
    if (lo > hi) { fail(ir, SNAM_EINVAL); return; }
    if (index >= ir->in_cap) {
        uint32_t cap = ir->in_cap ? ir->in_cap : 8;
        while (cap <= index) {
            if (cap > UINT32_MAX / 2) { fail(ir, SNAM_ERANGE); return; }
            cap *= 2;
        }
        if ((uint64_t)cap * sizeof(int64_t) > SIZE_MAX) { fail(ir, SNAM_ERANGE); return; }
        int64_t *l = realloc(ir->in_lo, cap * sizeof *l);
        if (l) ir->in_lo = l;
        int64_t *h = realloc(ir->in_hi, cap * sizeof *h);
        if (h) ir->in_hi = h;
        uint8_t *f = realloc(ir->in_has, cap);
        if (f) ir->in_has = f;
        if (!l || !h || !f) { fail(ir, SNAM_ENOMEM); return; }
        memset(ir->in_has + ir->in_cap, 0, cap - ir->in_cap);
        ir->in_cap = cap;
    }
    ir->in_lo[index] = lo;
    ir->in_hi[index] = hi;
    ir->in_has[index] = 1;
}


static int is_commutative(snam_op op) { return op == SNAM_OP_ADD || op == SNAM_OP_MUL; }

static uint32_t node_hash(const snam_node *n) {
    uint64_t h = 1469598103934665603ull;
    uint32_t v[5] = {(uint32_t)n->op, n->a, n->b, n->c, n->aux};
    for (int i = 0; i < 5; i++) { h ^= v[i]; h *= 1099511628211ull; }
    return (uint32_t)(h ^ (h >> 32));
}

static int node_eq(const snam_node *x, const snam_node *y) {
    return x->op == y->op && x->a == y->a && x->b == y->b && x->c == y->c && x->aux == y->aux;
}

static int hash_insert(snam_ir *ir, uint32_t idx);

static int hash_grow(snam_ir *ir) {
    uint32_t cap = ir->hashcap ? ir->hashcap * 2 : 64;
    uint32_t *h = calloc(cap, sizeof *h);
    if (!h) return 0;
    free(ir->hash);
    ir->hash = h;
    ir->hashcap = cap;
    for (uint32_t i = 0; i < ir->n; i++) hash_insert(ir, i);
    return 1;
}

static int hash_insert(snam_ir *ir, uint32_t idx) {
    uint32_t mask = ir->hashcap - 1, i = node_hash(&ir->nodes[idx]) & mask;
    while (ir->hash[i]) i = (i + 1) & mask;
    ir->hash[i] = idx + 1;
    return 1;
}

static snam_ref hash_find(const snam_ir *ir, const snam_node *n) {
    if (!ir->hashcap) return SNAM_REF_NONE;
    uint32_t mask = ir->hashcap - 1, i = node_hash(n) & mask;
    while (ir->hash[i]) {
        if (node_eq(&ir->nodes[ir->hash[i] - 1], n)) return ir->hash[i] - 1;
        i = (i + 1) & mask;
    }
    return SNAM_REF_NONE;
}

static snam_ref intern(snam_ir *ir, snam_node n) {
    if (ir->err) return SNAM_REF_NONE;
    if (is_commutative(n.op) && n.a > n.b) { snam_ref t = n.a; n.a = n.b; n.b = t; }
    snam_ref f = hash_find(ir, &n);
    if (f != SNAM_REF_NONE) return f;
    if (ir->n == ir->cap) {
        uint32_t cap = ir->cap ? ir->cap * 2 : 32;
        snam_node *p = realloc(ir->nodes, cap * sizeof *p);
        if (!p) { fail(ir, SNAM_ENOMEM); return SNAM_REF_NONE; }
        ir->nodes = p;
        ir->cap = cap;
    }
    ir->nodes[ir->n++] = n;
    if (ir->n * 2 > ir->hashcap) {
        /* hash_grow reinsere todos os nós, inclusive o novo */
        if (!hash_grow(ir)) { fail(ir, SNAM_ENOMEM); return SNAM_REF_NONE; }
    } else {
        hash_insert(ir, ir->n - 1);
    }
    return ir->n - 1;
}

static const snam_num *cval(const snam_ir *ir, snam_ref r) {
    if (ir->nodes[r].op != SNAM_OP_CONST) return NULL;
    return &ir->consts[ir->nodes[r].aux];
}

snam_ref snam_ir_const(snam_ir *ir, const snam_num *v) {
    if (ir->err) return SNAM_REF_NONE;
    uint32_t k;
    for (k = 0; k < ir->nconst; k++)
        if (snam_num_equal(&ir->consts[k], v)) break;
    if (k == ir->nconst) {
        if (ir->nconst == ir->constcap) {
            uint32_t cap = ir->constcap ? ir->constcap * 2 : 16;
            snam_num *p = realloc(ir->consts, cap * sizeof *p);
            if (!p) { fail(ir, SNAM_ENOMEM); return SNAM_REF_NONE; }
            ir->consts = p;
            ir->constcap = cap;
        }
        snam_num_init(&ir->consts[k]);
        snam_status s = snam_num_copy(&ir->consts[k], v);
        if (s) { fail(ir, s); return SNAM_REF_NONE; }
        ir->nconst++;
    }
    return intern(ir, (snam_node){SNAM_OP_CONST, SNAM_REF_NONE, SNAM_REF_NONE, SNAM_REF_NONE, k});
}

snam_ref snam_ir_const_q(snam_ir *ir, long num, unsigned long den) {
    snam_num v;
    snam_num_init(&v);
    snam_status s = snam_num_set_q(&v, num, den);
    snam_ref r = SNAM_REF_NONE;
    if (s) fail(ir, s); else r = snam_ir_const(ir, &v);
    snam_num_clear(&v);
    return r;
}

snam_ref snam_ir_input(snam_ir *ir, uint32_t index) {
    if (ir->err) return SNAM_REF_NONE;
    if (index == UINT32_MAX) { fail(ir, SNAM_ERANGE); return SNAM_REF_NONE; }
    if (index >= ir->ninputs) ir->ninputs = index + 1;
    return intern(ir, (snam_node){SNAM_OP_INPUT, SNAM_REF_NONE, SNAM_REF_NONE, SNAM_REF_NONE, index});
}

typedef snam_status (*binop_fn)(snam_num *, const snam_num *, const snam_num *);

static snam_ref fold2(snam_ir *ir, binop_fn f, const snam_num *a, const snam_num *b) {
    snam_num r;
    snam_num_init(&r);
    snam_status s = f(&r, a, b);
    snam_ref out = SNAM_REF_NONE;
    if (s) fail(ir, s); else out = snam_ir_const(ir, &r);
    snam_num_clear(&r);
    return out;
}

static int is_q(const snam_num *v, long q) {
    if (!v) return 0;
    if (q == 0) return snam_num_is_zero(v);
    mpq_t t;
    mpq_init(t);
    int ok = snam_num_get_mpq(t, v) && mpz_cmp_si(mpq_numref(t), q) == 0 && mpz_cmp_ui(mpq_denref(t), 1) == 0;
    mpq_clear(t);
    return ok;
}

/* As identidades abaixo valem nos reais. NaN e infinito estão fora do
   contrato do IR (ver docs, risco R6). */

snam_ref snam_ir_add(snam_ir *ir, snam_ref a, snam_ref b) {
    if (ir->err || !valid_ref(ir, a) || !valid_ref(ir, b)) return SNAM_REF_NONE;
    const snam_num *ca = cval(ir, a), *cb = cval(ir, b);
    if (ca && cb) return fold2(ir, snam_num_add, ca, cb);
    if (is_q(ca, 0)) return b;
    if (is_q(cb, 0)) return a;
    return intern(ir, (snam_node){SNAM_OP_ADD, a, b, SNAM_REF_NONE, 0});
}

snam_ref snam_ir_sub(snam_ir *ir, snam_ref a, snam_ref b) {
    if (ir->err || !valid_ref(ir, a) || !valid_ref(ir, b)) return SNAM_REF_NONE;
    const snam_num *ca = cval(ir, a), *cb = cval(ir, b);
    if (ca && cb) return fold2(ir, snam_num_sub, ca, cb);
    if (is_q(cb, 0)) return a;
    if (is_q(ca, 0)) return snam_ir_neg(ir, b);
    if (a == b) return snam_ir_const_q(ir, 0, 1);
    return intern(ir, (snam_node){SNAM_OP_SUB, a, b, SNAM_REF_NONE, 0});
}

snam_ref snam_ir_mul(snam_ir *ir, snam_ref a, snam_ref b) {
    if (ir->err || !valid_ref(ir, a) || !valid_ref(ir, b)) return SNAM_REF_NONE;
    const snam_num *ca = cval(ir, a), *cb = cval(ir, b);
    if (ca && cb) return fold2(ir, snam_num_mul, ca, cb);
    if (is_q(ca, 1)) return b;
    if (is_q(cb, 1)) return a;
    if (is_q(ca, 0) || is_q(cb, 0)) return snam_ir_const_q(ir, 0, 1);
    if (is_q(ca, -1)) return snam_ir_neg(ir, b);
    if (is_q(cb, -1)) return snam_ir_neg(ir, a);
    return intern(ir, (snam_node){SNAM_OP_MUL, a, b, SNAM_REF_NONE, 0});
}

snam_ref snam_ir_neg(snam_ir *ir, snam_ref a) {
    if (ir->err || !valid_ref(ir, a)) return SNAM_REF_NONE;
    const snam_num *ca = cval(ir, a);
    if (ca) {
        snam_num r;
        snam_num_init(&r);
        snam_status s = snam_num_neg(&r, ca);
        snam_ref out = SNAM_REF_NONE;
        if (s) fail(ir, s); else out = snam_ir_const(ir, &r);
        snam_num_clear(&r);
        return out;
    }
    if (ir->nodes[a].op == SNAM_OP_NEG) return ir->nodes[a].a;
    return intern(ir, (snam_node){SNAM_OP_NEG, a, SNAM_REF_NONE, SNAM_REF_NONE, 0});
}

void snam_ir_output(snam_ir *ir, snam_ref r) {
    if (ir->err || !valid_ref(ir, r)) return;
    if (ir->noutputs == ir->outcap) {
        uint32_t cap = ir->outcap ? ir->outcap * 2 : 8;
        snam_ref *p = realloc(ir->outputs, cap * sizeof *p);
        if (!p) { fail(ir, SNAM_ENOMEM); return; }
        ir->outputs = p;
        ir->outcap = cap;
    }
    ir->outputs[ir->noutputs++] = r;
}

static uint32_t *use_counts(const snam_ir *ir) {
    uint32_t *u = calloc(ir->n ? ir->n : 1, sizeof *u);
    if (!u) return NULL;
    for (uint32_t i = 0; i < ir->n; i++) {
        const snam_node *n = &ir->nodes[i];
        if (n->op == SNAM_OP_CONST || n->op == SNAM_OP_INPUT) continue;
        if (n->a != SNAM_REF_NONE) u[n->a]++;
        if (n->b != SNAM_REF_NONE) u[n->b]++;
        if (n->c != SNAM_REF_NONE) u[n->c]++;
    }
    for (uint32_t i = 0; i < ir->noutputs; i++) u[ir->outputs[i]]++;
    return u;
}

void snam_ir_contract_fma(snam_ir *ir) {
    if (ir->err) return;
    uint32_t *u = use_counts(ir);
    if (!u) { fail(ir, SNAM_ENOMEM); return; }
    for (uint32_t i = 0; i < ir->n; i++) {
        snam_node *n = &ir->nodes[i];
        if (n->op != SNAM_OP_ADD) continue;
        snam_ref m = SNAM_REF_NONE, other = SNAM_REF_NONE;
        if (ir->nodes[n->a].op == SNAM_OP_MUL && u[n->a] == 1) { m = n->a; other = n->b; }
        else if (ir->nodes[n->b].op == SNAM_OP_MUL && u[n->b] == 1) { m = n->b; other = n->a; }
        if (m == SNAM_REF_NONE) continue;
        *n = (snam_node){SNAM_OP_FMA, ir->nodes[m].a, ir->nodes[m].b, other, 0};
        u[m] = 0;
    }
    free(u);
    /* as chaves mudaram: reconstrói a tabela */
    free(ir->hash);
    ir->hash = NULL;
    ir->hashcap = 0;
    if (!hash_grow(ir)) fail(ir, SNAM_ENOMEM);
}

void snam_ir_emit_wrappers(FILE *f, const snam_ir *ir, const char *name, const char *in_type,
                           int simd4) {
    fprintf(f, "\n"
               "void %s(const %s *restrict in, double *restrict out)\n{\n"
               "    %s_one(in, out);\n}\n\n"
               "void %s_n(const %s *restrict in, double *restrict out, size_t count)\n{\n",
            name, in_type, name, name, in_type);
    if (simd4) {
        fprintf(f, "    size_t i = 0;\n"
                   "#ifdef SNAM_RT_HAS_SIMD4\n"
                   "    if (count >= 4 && snam_rt_has_simd4()) i = %s_four(in, out, count);\n"
                   "#endif\n"
                   "    for (; i < count; i++) ", name);
    } else {
        fputs("    for (size_t i = 0; i < count; i++) ", f);
    }
    fprintf(f, "%s_one(in", name);
    if (ir->ninputs) fprintf(f, " + i * %u", ir->ninputs);
    fputs(", out", f);
    if (ir->noutputs) fprintf(f, " + i * %u", ir->noutputs);
    fputs(");\n}\n", f);
}

unsigned char *snam_ir_live_nodes(const snam_ir *ir) {
    unsigned char *live = calloc(ir->n ? ir->n : 1, sizeof *live);
    if (!live) return NULL;
    for (uint32_t k = 0; k < ir->noutputs; k++) live[ir->outputs[k]] = 1;
    /* Os operandos sempre aparecem antes do nó que os usa. */
    for (uint32_t i = ir->n; i-- > 0;) {
        if (!live[i]) continue;
        const snam_node *node = &ir->nodes[i];
        if (node->a != SNAM_REF_NONE) live[node->a] = 1;
        if (node->b != SNAM_REF_NONE) live[node->b] = 1;
        if (node->c != SNAM_REF_NONE) live[node->c] = 1;
    }
    return live;
}

snam_status snam_ir_eval(const snam_ir *ir, const snam_num *in, snam_num *out) {
    if (ir->err) return ir->err;
    unsigned char *live = snam_ir_live_nodes(ir);
    if (!live) return SNAM_ENOMEM;
    snam_num *v = malloc((ir->n ? ir->n : 1) * sizeof *v);
    if (!v) { free(live); return SNAM_ENOMEM; }
    for (uint32_t i = 0; i < ir->n; i++) if (live[i]) snam_num_init(&v[i]);
    snam_status s = SNAM_OK;
    for (uint32_t i = 0; !s && i < ir->n; i++) {
        if (!live[i]) continue;
        const snam_node *n = &ir->nodes[i];
        switch (n->op) {
        case SNAM_OP_CONST: s = snam_num_copy(&v[i], &ir->consts[n->aux]); break;
        case SNAM_OP_INPUT: s = snam_num_copy(&v[i], &in[n->aux]); break;
        case SNAM_OP_ADD: s = snam_num_add(&v[i], &v[n->a], &v[n->b]); break;
        case SNAM_OP_SUB: s = snam_num_sub(&v[i], &v[n->a], &v[n->b]); break;
        case SNAM_OP_MUL: s = snam_num_mul(&v[i], &v[n->a], &v[n->b]); break;
        case SNAM_OP_NEG: s = snam_num_neg(&v[i], &v[n->a]); break;
        case SNAM_OP_FMA:
            s = snam_num_mul(&v[i], &v[n->a], &v[n->b]);
            if (!s) s = snam_num_add(&v[i], &v[i], &v[n->c]);
            break;
        }
    }
    for (uint32_t k = 0; !s && k < ir->noutputs; k++) s = snam_num_copy(&out[k], &v[ir->outputs[k]]);
    for (uint32_t i = 0; i < ir->n; i++) if (live[i]) snam_num_clear(&v[i]);
    free(v);
    free(live);
    return s;
}

static const char *op_name(snam_op op) {
    switch (op) {
    case SNAM_OP_CONST: return "const";
    case SNAM_OP_INPUT: return "input";
    case SNAM_OP_ADD: return "add";
    case SNAM_OP_SUB: return "sub";
    case SNAM_OP_MUL: return "mul";
    case SNAM_OP_NEG: return "neg";
    case SNAM_OP_FMA: return "fma";
    }
    return "?";
}

void snam_ir_dump(const snam_ir *ir, FILE *f) {
    for (uint32_t i = 0; i < ir->n; i++) {
        const snam_node *n = &ir->nodes[i];
        fprintf(f, "%%%u = %s", i, op_name(n->op));
        if (n->op == SNAM_OP_CONST) {
            char *s = snam_num_to_str(&ir->consts[n->aux], SNAM_FMT_UTF8);
            fprintf(f, " %s", s ? s : "?");
            free(s);
        } else if (n->op == SNAM_OP_INPUT) {
            fprintf(f, " #%u", n->aux);
        } else {
            if (n->a != SNAM_REF_NONE) fprintf(f, " %%%u", n->a);
            if (n->b != SNAM_REF_NONE) fprintf(f, ", %%%u", n->b);
            if (n->c != SNAM_REF_NONE) fprintf(f, ", %%%u", n->c);
        }
        fputc('\n', f);
    }
    for (uint32_t k = 0; k < ir->noutputs; k++) fprintf(f, "out[%u] = %%%u\n", k, ir->outputs[k]);
}
