/*
 * SNAM IR → C no modo racional: numerador inteiro sobre denominador fixo.
 *
 * Para cada nó vivo, calcula em tempo de compilação (GMP, exato):
 *   D   denominador constante do nó;
 *   lo, hi  faixa exata do numerador, a partir das faixas das entradas.
 * O nó vira um inteiro t com valor real t/D. A faixa decide o tipo: int64_t
 * se tudo couber em 63 bits, senão __int128; se algo passar de 127 bits, o
 * modo é recusado (SNAM_ERANGE) em vez de gerar código que estoura.
 */
#include "ir_internal.h"

#include <stdlib.h>
#include <gmp.h>

typedef struct {
    mpz_t d, lo, hi;
    int wide;
    unsigned degree; /* 0 constante, 1 afim, 2 grau maior */
} rinfo;

static int fits_bits(const mpz_t v, unsigned bits) { return mpz_sizeinbase(v, 2) <= bits; }
static int range_fits(const mpz_t lo, const mpz_t hi, unsigned bits) { return fits_bits(lo, bits) && fits_bits(hi, bits); }

static void set_i64(mpz_t out, int64_t value) {
    uint64_t magnitude = value < 0 ? 0 - (uint64_t)value : (uint64_t)value;
    mpz_import(out, 1, 1, sizeof magnitude, 0, 0, &magnitude);
    if (value < 0) mpz_neg(out, out);
}

/* [lo, hi] = [alo, ahi] · f, f > 0 */
static void scale(mpz_t lo, mpz_t hi, const mpz_t alo, const mpz_t ahi, const mpz_t f) {
    mpz_mul(lo, alo, f);
    mpz_mul(hi, ahi, f);
}

static void print_i(FILE *f, const mpz_t v, int wide) {
    if (fits_bits(v, 63)) {
        if (wide) gmp_fprintf(f, "(snam_i128)INT64_C(%Zd)", v);
        else gmp_fprintf(f, "INT64_C(%Zd)", v);
        return;
    }
    mpz_t u, h, l;
    mpz_inits(u, h, l, NULL);
    mpz_set(u, v);
    if (mpz_sgn(u) < 0) { mpz_t two; mpz_init(two); mpz_ui_pow_ui(two, 2, 128); mpz_add(u, u, two); mpz_clear(two); }
    mpz_fdiv_q_2exp(h, u, 64);
    mpz_fdiv_r_2exp(l, u, 64);
    gmp_fprintf(f, "SNAM_I128(0x%Zxull, 0x%Zxull)", h, l);
    mpz_clears(u, h, l, NULL);
}

static void print_u(FILE *f, const mpz_t v) {
    if (fits_bits(v, 64)) { gmp_fprintf(f, "(snam_u128)UINT64_C(%Zd)", v); return; }
    mpz_t h, l;
    mpz_inits(h, l, NULL);
    mpz_fdiv_q_2exp(h, v, 64);
    mpz_fdiv_r_2exp(l, v, 64);
    gmp_fprintf(f, "SNAM_U128(0x%Zxull, 0x%Zxull)", h, l);
    mpz_clears(h, l, NULL);
}

static int simd_denominator(const mpz_t d) {
    /* Até 2^53 inclusive, todo denominador é exato em double. */
    return fits_bits(d, 53) || (fits_bits(d, 54) && mpz_popcount(d) == 1);
}

static int evaluate_numerator(mpz_t out, const snam_ir *ir, const mpz_t d, long input_value) {
    snam_num input, result;
    snam_num_init(&input);
    snam_num_init(&result);
    mpq_t q;
    mpq_init(q);
    int ok = snam_num_set_si(&input, input_value) == SNAM_OK &&
             snam_ir_eval(ir, &input, &result) == SNAM_OK &&
             snam_num_get_mpq(q, &result) &&
             mpz_divisible_p(d, mpq_denref(q));
    if (ok) {
        mpz_divexact(out, d, mpq_denref(q));
        mpz_mul(out, out, mpq_numref(q));
    }
    mpq_clear(q);
    snam_num_clear(&result);
    snam_num_clear(&input);
    return ok;
}

static int affine_coefficients(mpz_t slope, mpz_t offset, const snam_ir *ir, const rinfo *r) {
    if (r->degree != 1 || !simd_denominator(r->d)) return 0;
    /* A confirmação vetorial precisa que o resultado tenha expoente < 52. */
    mpz_mul_2exp(slope, r->d, 52);
    if (mpz_cmpabs(r->lo, slope) >= 0 || mpz_cmpabs(r->hi, slope) >= 0) return 0;
    /* Com grau 1, avaliar em 0 e 1 recupera o deslocamento e a inclinação. */
    if (!evaluate_numerator(offset, ir, r->d, 0) ||
        !evaluate_numerator(slope, ir, r->d, 1)) return 0;
    mpz_sub(slope, slope, offset);
    return mpz_sgn(slope) > 0 && fits_bits(slope, 31) && fits_bits(offset, 63);
}

static void emit_simd4(FILE *f, const char *name, const mpz_t slope, const mpz_t offset,
                      const mpz_t den) {
    fprintf(f, "\n"
               "#ifdef SNAM_RT_HAS_SIMD4\n"
               "SNAM_RT_TARGET_SIMD4\n"
               "static size_t %s_four(const int64_t *restrict in, double *restrict out, size_t count)\n"
               "{\n"
               "    size_t i = 0;\n"
               "    for (; count - i >= 4; i += 4) {\n", name);
    gmp_fprintf(f, "        snam_rt_affine_f64x4(in + i, INT32_C(%Zd), INT64_C(%Zd), ",
                slope, offset);
    print_u(f, den);
    fputs(", out + i);\n"
          "    }\n"
          "    return i;\n"
          "}\n"
          "#endif\n", f);
}

/* operando  t_k · fator  no tipo do nó; constantes viram literal */
static void print_term(FILE *f, const snam_ir *ir, const rinfo *R, uint32_t k, const mpz_t fac, int wide) {
    const char *ty = wide ? "(snam_i128)" : "";
    if (ir->nodes[k].op == SNAM_OP_CONST) {
        mpz_t v;
        mpz_init(v);
        mpz_mul(v, R[k].lo, fac);
        print_i(f, v, wide);
        mpz_clear(v);
        return;
    }
    if (mpz_cmp_ui(fac, 1) == 0) { fprintf(f, "%st%u", ty, k); return; }
    fprintf(f, "%st%u * ", ty, k);
    print_i(f, fac, wide);
}

snam_status snam_ir_emit_c_ratio(const snam_ir *ir, FILE *f, const char *name) {
    if (ir->err) return ir->err;
    unsigned char *live = snam_ir_live_nodes(ir);
    rinfo *R = calloc(ir->n ? ir->n : 1, sizeof *R);
    if (!live || !R) { free(live); free(R); return SNAM_ENOMEM; }
    /* constante irracional viva: o ponto ganha eixos além do 1 (modo algébrico) */
    for (uint32_t i = 0; i < ir->n; i++)
        if (live[i] && ir->nodes[i].op == SNAM_OP_CONST && !snam_num_is_rational(&ir->consts[ir->nodes[i].aux])) {
            free(live);
            free(R);
            return snam_ir_emit_c_alg(ir, f, name);
        }
    for (uint32_t i = 0; i < ir->n; i++) if (live[i]) mpz_inits(R[i].d, R[i].lo, R[i].hi, NULL);

    mpz_t L, fa, fb, alo, ahi, blo, bhi, p[4];
    mpz_inits(L, fa, fb, alo, ahi, blo, bhi, p[0], p[1], p[2], p[3], NULL);
    mpq_t q;
    mpq_init(q);

    /* 1. análise: denominadores e faixas exatas */
    snam_status s = SNAM_OK;
    int reads_input = 0;
    for (uint32_t i = 0; !s && i < ir->n; i++) {
        if (!live[i]) continue;
        const snam_node *nd = &ir->nodes[i];
        rinfo *r = &R[i];
        switch (nd->op) {
        case SNAM_OP_CONST:
            if (!snam_num_get_mpq(q, &ir->consts[nd->aux])) { s = SNAM_ENOTREPR; break; }
            mpz_set(r->d, mpq_denref(q));
            mpz_set(r->lo, mpq_numref(q));
            mpz_set(r->hi, mpq_numref(q));
            r->wide = !fits_bits(r->lo, 63);
            break;
        case SNAM_OP_INPUT:
            if (nd->aux >= ir->in_cap || !ir->in_has[nd->aux]) { s = SNAM_EINVAL; break; }
            reads_input = 1;
            r->degree = 1;
            mpz_set_ui(r->d, 1);
            set_i64(r->lo, ir->in_lo[nd->aux]);
            set_i64(r->hi, ir->in_hi[nd->aux]);
            break;
        case SNAM_OP_NEG:
            mpz_set(r->d, R[nd->a].d);
            mpz_neg(r->lo, R[nd->a].hi);
            mpz_neg(r->hi, R[nd->a].lo);
            r->wide = R[nd->a].wide || !range_fits(r->lo, r->hi, 63);
            r->degree = R[nd->a].degree;
            break;
        case SNAM_OP_ADD:
        case SNAM_OP_SUB: {
            const rinfo *A = &R[nd->a], *B = &R[nd->b];
            r->degree = A->degree > B->degree ? A->degree : B->degree;
            mpz_lcm(L, A->d, B->d);
            mpz_divexact(fa, L, A->d);
            mpz_divexact(fb, L, B->d);
            scale(alo, ahi, A->lo, A->hi, fa);
            scale(blo, bhi, B->lo, B->hi, fb);
            mpz_set(r->d, L);
            if (nd->op == SNAM_OP_ADD) { mpz_add(r->lo, alo, blo); mpz_add(r->hi, ahi, bhi); }
            else { mpz_sub(r->lo, alo, bhi); mpz_sub(r->hi, ahi, blo); }
            if (!range_fits(alo, ahi, 127) || !range_fits(blo, bhi, 127) || !range_fits(r->lo, r->hi, 127)) { s = SNAM_ERANGE; break; }
            r->wide = A->wide || B->wide || !fits_bits(fa, 63) || !fits_bits(fb, 63) ||
                      !range_fits(alo, ahi, 63) || !range_fits(blo, bhi, 63) || !range_fits(r->lo, r->hi, 63);
            break;
        }
        case SNAM_OP_MUL: {
            const rinfo *A = &R[nd->a], *B = &R[nd->b];
            const unsigned degree = A->degree + B->degree;
            r->degree = degree < 2 ? degree : 2;
            mpz_mul(r->d, A->d, B->d);
            mpz_mul(p[0], A->lo, B->lo); mpz_mul(p[1], A->lo, B->hi);
            mpz_mul(p[2], A->hi, B->lo); mpz_mul(p[3], A->hi, B->hi);
            mpz_set(r->lo, p[0]); mpz_set(r->hi, p[0]);
            for (int k = 1; k < 4; k++) {
                if (mpz_cmp(p[k], r->lo) < 0) mpz_set(r->lo, p[k]);
                if (mpz_cmp(p[k], r->hi) > 0) mpz_set(r->hi, p[k]);
            }
            if (!range_fits(r->lo, r->hi, 127)) { s = SNAM_ERANGE; break; }
            r->wide = A->wide || B->wide || !range_fits(r->lo, r->hi, 63);
            break;
        }
        case SNAM_OP_FMA:
            s = SNAM_EINVAL;
            break;
        }
        if (!s && (!fits_bits(r->d, 127) || !range_fits(r->lo, r->hi, 127))) s = SNAM_ERANGE;
    }

    /* 2. emissão */
    if (!s) {
        mpz_t slope, offset;
        mpz_inits(slope, offset, NULL);
        const int simd4 = ir->ninputs == 1 && ir->noutputs == 1 &&
                          affine_coefficients(slope, offset, ir, &R[ir->outputs[0]]);
        fprintf(f, "/* Gerado pelo SNAM (modo racional). Não edite.\n"
                   " * Cada t é um inteiro exato; o valor real do nó é t/D. Só a saída\n"
                   " * arredonda, uma vez, na projeção para f64. */\n"
                   "#include <stddef.h>\n#include <stdint.h>\n#include \"snam/%s.h\"\n\n",
                simd4 ? "rt_simd" : "rt");
        fprintf(f, "static inline void %s_one(const int64_t *restrict in, double *restrict out)\n{\n", name);
        if (!reads_input) fputs("    (void)in;\n", f);
        if (!ir->noutputs) fputs("    (void)out;\n", f);
        for (uint32_t i = 0; i < ir->n; i++) {
            if (!live[i]) continue;
            const snam_node *nd = &ir->nodes[i];
            const rinfo *r = &R[i];
            if (nd->op == SNAM_OP_CONST) {
                int is_out = 0;
                for (uint32_t k = 0; k < ir->noutputs; k++) is_out |= ir->outputs[k] == i;
                if (!is_out) continue;   /* usada só como literal */
            }
            const char *ty = r->wide ? "snam_i128" : "int64_t";
            gmp_fprintf(f, "    const %s t%u = ", ty, i);
            switch (nd->op) {
            case SNAM_OP_CONST: print_i(f, r->lo, r->wide); break;
            case SNAM_OP_INPUT: fprintf(f, "in[%u]", nd->aux); break;
            case SNAM_OP_NEG:
                mpz_set_si(fa, -1);
                print_term(f, ir, R, nd->a, fa, r->wide);
                break;
            case SNAM_OP_ADD:
            case SNAM_OP_SUB:
                mpz_divexact(fa, r->d, R[nd->a].d);
                mpz_divexact(fb, r->d, R[nd->b].d);
                print_term(f, ir, R, nd->a, fa, r->wide);
                fprintf(f, nd->op == SNAM_OP_ADD ? " + " : " - ");
                print_term(f, ir, R, nd->b, fb, r->wide);
                break;
            case SNAM_OP_MUL: {
                /* constante entra como literal; numerador 1 (ex.: 2^-27) só muda D */
                mpz_set_ui(fa, 1);
                if (ir->nodes[nd->b].op == SNAM_OP_CONST) print_term(f, ir, R, nd->a, R[nd->b].lo, r->wide);
                else if (ir->nodes[nd->a].op == SNAM_OP_CONST) print_term(f, ir, R, nd->b, R[nd->a].lo, r->wide);
                else {
                    print_term(f, ir, R, nd->a, fa, r->wide);
                    fprintf(f, " * ");
                    print_term(f, ir, R, nd->b, fa, r->wide);
                }
                break;
            }
            default: break;
            }
            gmp_fprintf(f, ";  /* D = %Zd, faixa [%Zd, %Zd] */\n", r->d, r->lo, r->hi);
        }
        for (uint32_t k = 0; k < ir->noutputs; k++) {
            uint32_t o = ir->outputs[k];
            fprintf(f, "    out[%u] = snam_rt_q_to_f64((snam_i128)t%u, ", k, o);
            print_u(f, R[o].d);
            fprintf(f, ");\n");
        }
        fputs("}\n", f);
        if (simd4) emit_simd4(f, name, slope, offset, R[ir->outputs[0]].d);
        snam_ir_emit_wrappers(f, ir, name, "int64_t", simd4);
        mpz_clears(slope, offset, NULL);
    }

    for (uint32_t i = 0; i < ir->n; i++) if (live[i]) mpz_clears(R[i].d, R[i].lo, R[i].hi, NULL);
    mpz_clears(L, fa, fb, alo, ahi, blo, bhi, p[0], p[1], p[2], p[3], NULL);
    mpq_clear(q);
    free(live);
    free(R);
    return s;
}
