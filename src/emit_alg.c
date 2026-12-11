/*
 * SNAM IR → C no modo algébrico: o número como ponto.
 *
 * Quando o programa tem constantes com raízes quadradas (√2, √3, …, até 3
 * primos), cada nó vira um vetor de coordenadas inteiras na base
 * {1, √p, √q, √pq, …} sobre um denominador fixo D:
 *
 *     valor = Σ t[m] · √cp[m] / D
 *
 * Somar é somar coordenada a coordenada; multiplicar é a convolução por XOR
 * das máscaras (√p·√p = p volta para o eixo 1). Como no modo racional, a
 * faixa exata de cada coordenada é calculada aqui (GMP) e decide o tipo:
 * int64_t, __int128 ou recusa (SNAM_ERANGE). Só a saída arredonda, uma vez,
 * em snam_rt_alg_f64 (snam/rt_alg.h).
 *
 * Programas só com racionais nem passam por aqui: o modo racional continua
 * gerando exatamente o mesmo código de antes.
 */
#include "ir_internal.h"
#include "core.h"

#include <stdlib.h>
#include <string.h>

enum { AK = 3, AN = 1 << AK };

typedef struct {
    unsigned k, n;
    unsigned p[AK];
    uint64_t cp[AN];
} abasis;

typedef struct {
    mpz_t d, lo[AN], hi[AN];
    unsigned present;     /* bit m: a coordenada m pode ser não nula */
    int wide;
} ainfo;

static int fits(const mpz_t v, unsigned bits) { return mpz_sizeinbase(v, 2) <= bits; }

/* coordenadas "só raiz quadrada de primo" de uma constante; 0 = não serve */
static int collect_primes(abasis *B, const snam_num *v) {
    for (uint32_t i = 0; i < v->n; i++) {
        if (v->k[i].t != T_ZERO) return 0;
        for (int f = 0; f < FAC_MAX; f++) {
            const uint32_t x = fac_get(v->k[i].a, f);
            if (!x) break;
            if (fac_type(x) || fac_exp(x) != 30) return 0;
            unsigned q = 0;
            while (q < B->k && B->p[q] != fac_val(x)) q++;
            if (q == B->k) {
                if (B->k == AK) return 0;
                B->p[B->k++] = fac_val(x);
            }
        }
    }
    return 1;
}

static void finish_basis(abasis *B) {
    for (unsigned i = 1; i < B->k; i++)
        for (unsigned j = i; j > 0 && B->p[j - 1] > B->p[j]; j--) { unsigned t = B->p[j]; B->p[j] = B->p[j - 1]; B->p[j - 1] = t; }
    B->n = 1u << B->k;
    for (unsigned m = 0; m < AN; m++) {
        uint64_t c = 1;
        for (unsigned j = 0; j < B->k; j++) if (m >> j & 1) c *= B->p[j];
        B->cp[m] = m < B->n ? c : 0;
    }
}

static unsigned mask_of(const abasis *B, u128 a) {
    unsigned m = 0;
    for (int f = 0; f < FAC_MAX; f++) {
        const uint32_t x = fac_get(a, f);
        if (!x) break;
        for (unsigned j = 0; j < B->k; j++) if (B->p[j] == fac_val(x)) { m |= 1u << j; break; }
    }
    return m;
}

static void set_i64(mpz_t out, int64_t value) {
    uint64_t magnitude = value < 0 ? 0 - (uint64_t)value : (uint64_t)value;
    mpz_import(out, 1, 1, sizeof magnitude, 0, 0, &magnitude);
    if (value < 0) mpz_neg(out, out);
}

static void print_i(FILE *f, const mpz_t v, int wide) {
    if (fits(v, 63)) {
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
    if (fits(v, 64)) { gmp_fprintf(f, "(snam_u128)UINT64_C(%Zd)", v); return; }
    mpz_t h, l;
    mpz_inits(h, l, NULL);
    mpz_fdiv_q_2exp(h, v, 64);
    mpz_fdiv_r_2exp(l, v, 64);
    gmp_fprintf(f, "SNAM_U128(0x%Zxull, 0x%Zxull)", h, l);
    mpz_clears(h, l, NULL);
}

/* termo  coordenada m do nó k vezes F; constantes viram literal */
static void print_term(FILE *f, const snam_ir *ir, const ainfo *R, uint32_t k, unsigned m, const mpz_t F, int wide) {
    const char *ty = wide ? "(snam_i128)" : "";
    if (ir->nodes[k].op == SNAM_OP_CONST) {
        mpz_t v;
        mpz_init(v);
        mpz_mul(v, R[k].lo[m], F);
        print_i(f, v, wide);
        mpz_clear(v);
        return;
    }
    if (mpz_cmp_ui(F, 1) == 0) { fprintf(f, "%st%u_%u", ty, k, m); return; }
    if (mpz_cmp_si(F, -1) == 0) { fprintf(f, "-%st%u_%u", ty, k, m); return; }
    fprintf(f, "%st%u_%u * ", ty, k, m);
    print_i(f, F, wide);
}

/* bh sem os 26 bits baixos da mantissa: 27 bits; bh − isso tem ≤ 26 bits */
static double split_hi(double v) {
    uint64_t b;
    memcpy(&b, &v, sizeof b);
    b &= ~((1ull << 26) - 1);
    memcpy(&v, &b, sizeof v);
    return v;
}

/* √cp/D em double-double, calculado pela própria biblioteca: bh = RN(v),
 * bl = RN(v − bh), com v − bh exato no corpo. */
static snam_status axis_dd(double *bh, double *bl, uint64_t cp, const mpz_t D) {
    snam_num v, t;
    snam_num_init(&v);
    snam_num_init(&t);
    mpq_t q;
    mpq_init(q);
    snam_status s = snam_num_set_root_q(&v, (long)cp, 1, 2);
    if (!s) {
        mpq_set_z(q, D);
        mpq_inv(q, q);
        s = snam_num_set_mpq(&t, q);
    }
    if (!s) s = snam_num_mul(&v, &v, &t);
    if (!s) s = snam_num_to_double(bh, &v);
    if (!s) {
        mpq_set_d(q, *bh);
        s = snam_num_set_mpq(&t, q);
    }
    if (!s) s = snam_num_sub(&v, &v, &t);
    if (!s) s = snam_num_to_double(bl, &v);
    mpq_clear(q);
    snam_num_clear(&v);
    snam_num_clear(&t);
    return s;
}

snam_status snam_ir_emit_c_alg(const snam_ir *ir, FILE *f, const char *name) {
    if (ir->err) return ir->err;
    unsigned char *live = snam_ir_live_nodes(ir);
    ainfo *R = calloc(ir->n ? ir->n : 1, sizeof *R);
    if (!live || !R) { free(live); free(R); return SNAM_ENOMEM; }

    /* 0. base comum: os primos de todas as constantes vivas */
    abasis B = {0};
    snam_status s = SNAM_OK;
    for (uint32_t i = 0; i < ir->n && !s; i++)
        if (live[i] && ir->nodes[i].op == SNAM_OP_CONST && !collect_primes(&B, &ir->consts[ir->nodes[i].aux]))
            s = SNAM_ENOTREPR;
    if (s) { free(live); free(R); return s; }
    finish_basis(&B);

    for (uint32_t i = 0; i < ir->n; i++) {
        if (!live[i]) continue;
        mpz_init(R[i].d);
        for (unsigned m = 0; m < AN; m++) mpz_inits(R[i].lo[m], R[i].hi[m], NULL);
    }
    mpz_t L, fa, fb, alo, ahi, blo, bhi, t, mn, mx, absb[AN], p[4];
    mpz_inits(L, fa, fb, alo, ahi, blo, bhi, t, mn, mx, p[0], p[1], p[2], p[3], NULL);
    for (unsigned m = 0; m < AN; m++) mpz_init(absb[m]);

    /* 1. análise: denominador e faixa exata de cada coordenada */
    int reads_input = 0;
    for (uint32_t i = 0; !s && i < ir->n; i++) {
        if (!live[i]) continue;
        const snam_node *nd = &ir->nodes[i];
        ainfo *r = &R[i];
        switch (nd->op) {
        case SNAM_OP_CONST: {
            const snam_num *v = &ir->consts[nd->aux];
            snam__get_den(r->d, v);
            for (uint32_t j = 0; j < v->n; j++) {
                const unsigned m = mask_of(&B, v->k[j].a);
                snam__get_coef(r->lo[m], v, j);
                mpz_set(r->hi[m], r->lo[m]);
                r->present |= 1u << m;
                if (!fits(r->lo[m], 63)) r->wide = 1;
            }
            if (v->n == 0) mpz_set_ui(r->d, 1);
            break;
        }
        case SNAM_OP_INPUT:
            if (nd->aux >= ir->in_cap || !ir->in_has[nd->aux]) { s = SNAM_EINVAL; break; }
            reads_input = 1;
            mpz_set_ui(r->d, 1);
            set_i64(r->lo[0], ir->in_lo[nd->aux]);
            set_i64(r->hi[0], ir->in_hi[nd->aux]);
            r->present = 1;
            break;
        case SNAM_OP_NEG: {
            const ainfo *A = &R[nd->a];
            mpz_set(r->d, A->d);
            r->present = A->present;
            for (unsigned m = 0; m < B.n; m++) { mpz_neg(r->lo[m], A->hi[m]); mpz_neg(r->hi[m], A->lo[m]); }
            r->wide = A->wide;
            break;
        }
        case SNAM_OP_ADD:
        case SNAM_OP_SUB: {
            const ainfo *A = &R[nd->a], *Bn = &R[nd->b];
            mpz_lcm(L, A->d, Bn->d);
            mpz_divexact(fa, L, A->d);
            mpz_divexact(fb, L, Bn->d);
            mpz_set(r->d, L);
            r->wide = A->wide || Bn->wide || !fits(fa, 63) || !fits(fb, 63);
            for (unsigned m = 0; m < B.n; m++) {
                const int ina = A->present >> m & 1, inb = Bn->present >> m & 1;
                if (!ina && !inb) continue;
                mpz_mul(alo, A->lo[m], fa); mpz_mul(ahi, A->hi[m], fa);
                mpz_mul(blo, Bn->lo[m], fb); mpz_mul(bhi, Bn->hi[m], fb);
                if (nd->op == SNAM_OP_ADD) { mpz_add(r->lo[m], alo, blo); mpz_add(r->hi[m], ahi, bhi); }
                else { mpz_sub(r->lo[m], alo, bhi); mpz_sub(r->hi[m], ahi, blo); }
                if (!fits(alo, 127) || !fits(ahi, 127) || !fits(blo, 127) || !fits(bhi, 127) ||
                    !fits(r->lo[m], 127) || !fits(r->hi[m], 127)) { s = SNAM_ERANGE; break; }
                if (!fits(alo, 63) || !fits(ahi, 63) || !fits(blo, 63) || !fits(bhi, 63) ||
                    !fits(r->lo[m], 63) || !fits(r->hi[m], 63)) r->wide = 1;
                if (mpz_sgn(r->lo[m]) || mpz_sgn(r->hi[m])) r->present |= 1u << m;
            }
            break;
        }
        case SNAM_OP_MUL: {
            const ainfo *A = &R[nd->a], *Bn = &R[nd->b];
            mpz_mul(r->d, A->d, Bn->d);
            r->wide = A->wide || Bn->wide;
            for (unsigned m = 0; m < B.n; m++) mpz_set_ui(absb[m], 0);
            unsigned touched = 0;
            for (unsigned a = 0; a < B.n && !s; a++) {
                if (!(A->present >> a & 1)) continue;
                for (unsigned b = 0; b < B.n; b++) {
                    if (!(Bn->present >> b & 1)) continue;
                    const unsigned m = a ^ b;
                    mpz_mul(p[0], A->lo[a], Bn->lo[b]); mpz_mul(p[1], A->lo[a], Bn->hi[b]);
                    mpz_mul(p[2], A->hi[a], Bn->lo[b]); mpz_mul(p[3], A->hi[a], Bn->hi[b]);
                    mpz_set(mn, p[0]); mpz_set(mx, p[0]);
                    for (int q = 1; q < 4; q++) {
                        if (mpz_cmp(p[q], mn) < 0) mpz_set(mn, p[q]);
                        if (mpz_cmp(p[q], mx) > 0) mpz_set(mx, p[q]);
                    }
                    /* o produto das coordenadas também precisa caber, antes de × cp */
                    if (!fits(mn, 127) || !fits(mx, 127)) { s = SNAM_ERANGE; break; }
                    if (!fits(mn, 63) || !fits(mx, 63)) r->wide = 1;
                    mpz_mul_ui(mn, mn, (unsigned long)B.cp[a & b]);
                    mpz_mul_ui(mx, mx, (unsigned long)B.cp[a & b]);
                    mpz_add(r->lo[m], r->lo[m], mn);
                    mpz_add(r->hi[m], r->hi[m], mx);
                    mpz_abs(t, mn);
                    if (mpz_cmpabs(mx, t) > 0) mpz_abs(t, mx);
                    mpz_add(absb[m], absb[m], t);   /* cota das somas parciais */
                    touched |= 1u << m;
                }
            }
            for (unsigned m = 0; m < B.n && !s; m++) {
                if (!(touched >> m & 1)) continue;
                if (!fits(absb[m], 127)) { s = SNAM_ERANGE; break; }
                if (!fits(absb[m], 63)) r->wide = 1;
                if (mpz_sgn(r->lo[m]) || mpz_sgn(r->hi[m])) r->present |= 1u << m;
            }
            break;
        }
        case SNAM_OP_FMA:
            s = SNAM_EINVAL;
            break;
        }
        if (!s && !fits(r->d, 126)) s = SNAM_ERANGE;
    }

    /* 2. emissão */
    uint32_t *table = calloc(ir->noutputs ? ir->noutputs : 1, sizeof *table);
    if (!table && !s) s = SNAM_ENOMEM;
    if (!s) {
        fprintf(f, "/* Gerado pelo SNAM (modo algébrico). Não edite.\n"
                   " * Cada nó é um ponto de coordenadas inteiras t_m na base");
        for (unsigned m = 0; m < B.n; m++) {
            fputs(m ? ", " : " {", f);
            if (!m) { fputs("1", f); continue; }
            fputs("√", f);
            fprintf(f, "%llu", (unsigned long long)B.cp[m]);
        }
        fprintf(f, "}\n * sobre um denominador fixo D: valor = Σ t_m·√cp_m / D. Só a saída\n"
                   " * arredonda, uma vez, na projeção para f64. */\n"
                   "#include <stddef.h>\n#include <stdint.h>\n#include \"snam/rt_alg.h\"\n\n");
        /* tabelas da projeção: uma por denominador distinto das saídas irracionais */
        for (uint32_t k = 0; k < ir->noutputs && !s; k++) {
            const ainfo *o = &R[ir->outputs[k]];
            table[k] = k;
            if (!(o->present & ~1u)) continue;
            for (uint32_t j = 0; j < k; j++)
                if ((R[ir->outputs[j]].present & ~1u) && !mpz_cmp(R[ir->outputs[j]].d, o->d)) { table[k] = table[j]; break; }
            if (table[k] != k) continue;
            double h[AN], l[AN];
            for (unsigned m = 0; m < B.n && !s; m++) s = axis_dd(&h[m], &l[m], B.cp[m], o->d);
            if (s) break;
            fprintf(f, "static const snam_rt_alg %s_b%u = {\n    .k = %u, .n = %u, .p = {", name, k, B.k, B.n);
            for (unsigned j = 0; j < B.k; j++) fprintf(f, "%s%u", j ? ", " : "", B.p[j]);
            fputs("}, .cp = {", f);
            for (unsigned m = 0; m < B.n; m++) fprintf(f, "%s%llu", m ? ", " : "", (unsigned long long)B.cp[m]);
            fputs("},\n    .bh = {", f);
            for (unsigned m = 0; m < B.n; m++) fprintf(f, "%s%a", m ? ", " : "", h[m]);
            fputs("},\n    .bl = {", f);
            for (unsigned m = 0; m < B.n; m++) fprintf(f, "%s%a", m ? ", " : "", l[m]);
            fputs("},\n    .bs = {", f);
            for (unsigned m = 0; m < B.n; m++) fprintf(f, "%s%a", m ? ", " : "", split_hi(h[m]));
            fputs("},\n    .bm = {", f);
            for (unsigned m = 0; m < B.n; m++) fprintf(f, "%s%a", m ? ", " : "", h[m] - split_hi(h[m]));
            fputs("},\n    .D = ", f);
            print_u(f, o->d);
            fputs(",\n};\n\n", f);
        }
    }
    if (!s) {
        fprintf(f, "static inline void %s_one(const int64_t *restrict in, double *restrict out)\n{\n", name);
        if (!reads_input) fputs("    (void)in;\n", f);
        if (!ir->noutputs) fputs("    (void)out;\n", f);
        for (uint32_t i = 0; i < ir->n; i++) {
            if (!live[i]) continue;
            const snam_node *nd = &ir->nodes[i];
            const ainfo *r = &R[i];
            if (nd->op == SNAM_OP_CONST) {
                int is_out = 0;
                for (uint32_t k = 0; k < ir->noutputs; k++) is_out |= ir->outputs[k] == i;
                if (!is_out) continue;   /* usada só como literal */
            }
            const char *ty = r->wide ? "snam_i128" : "int64_t";
            for (unsigned m = 0; m < B.n; m++) {
                if (!(r->present >> m & 1)) continue;
                fprintf(f, "    const %s t%u_%u = ", ty, i, m);
                int first = 1;
                switch (nd->op) {
                case SNAM_OP_CONST: print_i(f, r->lo[m], r->wide); first = 0; break;
                case SNAM_OP_INPUT: fprintf(f, "in[%u]", nd->aux); first = 0; break;
                case SNAM_OP_NEG:
                    mpz_set_si(fa, -1);
                    print_term(f, ir, R, nd->a, m, fa, r->wide);
                    first = 0;
                    break;
                case SNAM_OP_ADD:
                case SNAM_OP_SUB:
                    mpz_divexact(fa, r->d, R[nd->a].d);
                    mpz_divexact(fb, r->d, R[nd->b].d);
                    if (nd->op == SNAM_OP_SUB) mpz_neg(fb, fb);
                    if (R[nd->a].present >> m & 1) { print_term(f, ir, R, nd->a, m, fa, r->wide); first = 0; }
                    if (R[nd->b].present >> m & 1) {
                        if (!first) fputs(" + ", f);
                        print_term(f, ir, R, nd->b, m, fb, r->wide);
                        first = 0;
                    }
                    break;
                case SNAM_OP_MUL: {
                    const uint32_t na = nd->a, nb = nd->b;
                    const int ca = ir->nodes[na].op == SNAM_OP_CONST, cb = ir->nodes[nb].op == SNAM_OP_CONST;
                    for (unsigned a = 0; a < B.n; a++) {
                        const unsigned b = a ^ m;
                        if (!(R[na].present >> a & 1) || !(R[nb].present >> b & 1)) continue;
                        if (!first) fputs(" + ", f);
                        first = 0;
                        if (cb) {
                            mpz_mul_ui(fa, R[nb].lo[b], (unsigned long)B.cp[a & b]);
                            print_term(f, ir, R, na, a, fa, r->wide);
                        } else if (ca) {
                            mpz_mul_ui(fa, R[na].lo[a], (unsigned long)B.cp[a & b]);
                            print_term(f, ir, R, nb, b, fa, r->wide);
                        } else {
                            mpz_set_ui(fa, 1);
                            print_term(f, ir, R, na, a, fa, r->wide);
                            fputs(" * ", f);
                            print_term(f, ir, R, nb, b, fa, r->wide);
                            if (B.cp[a & b] != 1) {
                                mpz_set_ui(fa, (unsigned long)B.cp[a & b]);
                                fputs(" * ", f);
                                print_i(f, fa, r->wide);
                            }
                        }
                    }
                    break;
                }
                default: break;
                }
                if (first) fputs("0", f);
                gmp_fprintf(f, ";  /* eixo √%llu, D = %Zd, faixa [%Zd, %Zd] */\n",
                            (unsigned long long)B.cp[m], r->d, r->lo[m], r->hi[m]);
            }
        }
        for (uint32_t k = 0; k < ir->noutputs; k++) {
            const uint32_t o = ir->outputs[k];
            const ainfo *r = &R[o];
            if (!r->present) { fprintf(f, "    out[%u] = 0.0;\n", k); continue; }
            if (!(r->present & ~1u)) {   /* saída racional: mesma projeção do modo racional */
                fprintf(f, "    out[%u] = snam_rt_q_to_f64((snam_i128)t%u_0, ", k, o);
                print_u(f, r->d);
                fputs(");\n", f);
                continue;
            }
            /* soma em double-double em linha reta, só dos eixos presentes; o
               vetor de coordenadas só existe no desvio para o caminho exato */
            fputs("    {\n        double sh, sl, ab, r;\n", f);
            int np = 0, first = 1, split = 0;
            for (unsigned m = 0; m < B.n; m++) {
                if (!(r->present >> m & 1)) continue;
                const char *tb = name;
                const unsigned ti = table[k];
                mpz_set_ui(t, 1);
                mpz_mul_2exp(t, t, 26);
                if (mpz_cmpabs(r->lo[m], t) < 0 && mpz_cmpabs(r->hi[m], t) < 0) {
                    fprintf(f, "        snam_rt_alg_%s26(&sh, &sl, &ab, (double)t%u_%u, %s_b%u.bs[%u], %s_b%u.bm[%u], %s_b%u.bl[%u]);\n",
                            first ? "first" : "acc", o, m, tb, ti, m, tb, ti, m, tb, ti, m);
                    np += 1;
                    split = 1;
                } else {
                    mpz_mul_2exp(t, t, 27);
                    if (mpz_cmpabs(r->lo[m], t) <= 0 && mpz_cmpabs(r->hi[m], t) <= 0) {
                        fprintf(f, "        snam_rt_alg_%s(&sh, &sl, &ab, (double)t%u_%u, %s_b%u.bh[%u], %s_b%u.bl[%u]);\n",
                                first ? "first" : "acc", o, m, tb, ti, m, tb, ti, m);
                        np += 1;
                    } else {
                        if (first) fputs("        sh = 0, sl = 0, ab = 0;\n", f);
                        fprintf(f, "        snam_rt_alg_acc128(&sh, &sl, &ab, (snam_i128)t%u_%u, %s_b%u.bh[%u], %s_b%u.bl[%u]);\n",
                                o, m, tb, ti, m, tb, ti, m);
                        np += 3;
                    }
                }
                first = 0;
            }
            /* coeficiente da cota de erro (ver snam/rt_alg.h), arredondado para cima */
            double errc = (double)(10 * np * np + 8) * 0x1p-106;
            if (split) errc += (double)(np * np + 2 * np + 1) * 0x1p-77;
            errc *= 1.0 + 0x1p-40;
            fprintf(f, "        if (__builtin_expect(snam_rt_alg_done(&r, sh, sl, ab, %a), 1)) {\n", errc);
            fprintf(f, "            out[%u] = r;\n        } else {\n            const snam_i128 c[%u] = {", k, B.n);
            for (unsigned m = 0; m < B.n; m++) {
                if (m) fputs(", ", f);
                if (r->present >> m & 1) fprintf(f, "(snam_i128)t%u_%u", o, m);
                else fputs("0", f);
            }
            fprintf(f, "};\n            out[%u] = snam_rt_alg_exact(c, &%s_b%u, r);\n        }\n    }\n", k, name, table[k]);
        }
        fputs("}\n", f);
        snam_ir_emit_wrappers(f, ir, name, "int64_t", 0);
    }

    for (uint32_t i = 0; i < ir->n; i++) {
        if (!live[i]) continue;
        mpz_clear(R[i].d);
        for (unsigned m = 0; m < AN; m++) mpz_clears(R[i].lo[m], R[i].hi[m], NULL);
    }
    mpz_clears(L, fa, fb, alo, ahi, blo, bhi, t, mn, mx, p[0], p[1], p[2], p[3], NULL);
    for (unsigned m = 0; m < AN; m++) mpz_clear(absb[m]);
    free(table);
    free(live);
    free(R);
    return s;
}
