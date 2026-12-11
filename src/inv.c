/*
 * SNAM — inverso exato.
 *
 * x = α·T, com α algébrico e T um único monômio transcendente; 1/x = α⁻¹·T⁻¹.
 * Para α:
 *   - um só eixo: inverte o monômio (p^(k/60) → p^((60−k)/60)/p);
 *   - só raízes quadradas: multiplica pelos conjugados, um primo por vez,
 *     até sobrar um racional (generaliza o método da versão anterior);
 *   - caso geral (raízes cúbicas, geradores por equação): resolve A·y = 1
 *     no espaço das coordenadas, com eliminação de Gauss exata.
 */
#include "core.h"

#include <stdlib.h>

/* Coleta os geradores do corpo de α: primos (com passo de expoente) e
 * geradores registrados. */
typedef struct {
    unsigned id[64];      /* tipo<<16 | valor */
    unsigned step[64];    /* primos: passo em sextagésimos; geradores: 1 */
    unsigned order[64];   /* quantos expoentes distintos (grau local) */
    int n;
} gens_t;

static unsigned gcd_u(unsigned a, unsigned b) { while (b) { unsigned t = a % b; a = b; b = t; } return a; }

static int collect(gens_t *g, const snam_num *x) {
    g->n = 0;
    for (uint32_t i = 0; i < x->n; i++) {
        for (int f = 0; f < FAC_MAX; f++) {
            uint32_t v = fac_get(x->k[i].a, f);
            if (!v) break;
            unsigned id = fac_id(v), e = fac_exp(v);
            int q = 0;
            while (q < g->n && g->id[q] != id) q++;
            if (q == g->n) {
                if (g->n == 64) return 0;
                g->id[q] = id;
                g->step[q] = fac_type(v) ? 1 : ROOT_UNIT;
                g->n++;
            }
            if (!fac_type(v)) g->step[q] = gcd_u(g->step[q], e);
        }
    }
    for (int q = 0; q < g->n; q++)
        g->order[q] = (g->id[q] >> 16) ? snam__gens[g->id[q] & 0xFFFF]->deg : ROOT_UNIT / g->step[q];
    return 1;
}

/* ---- só raízes quadradas: conjugados ---- */

static int only_square_roots(const snam_num *x) {
    for (uint32_t i = 0; i < x->n; i++)
        for (int f = 0; f < FAC_MAX; f++) {
            uint32_t v = fac_get(x->k[i].a, f);
            if (!v) break;
            if (fac_type(v) || fac_exp(v) != 30) return 0;
        }
    return 1;
}

static int has_prime(const snam_key *k, unsigned p) {
    for (int f = 0; f < FAC_MAX; f++) {
        uint32_t v = fac_get(k->a, f);
        if (!v) return 0;
        if (!fac_type(v) && fac_val(v) == p) return 1;
    }
    return 0;
}

static snam_status flip(snam_num *dst, const snam_num *a, unsigned p) {
    snam_status s = snam_num_copy(dst, a);
    if (s) return s;
    for (uint32_t i = 0; i < dst->n; i++) {
        if (!has_prime(&dst->k[i], p)) continue;
        if (dst->big) mpz_neg(dst->z[i + 1], dst->z[i + 1]);
        else dst->c[i] = -dst->c[i];
    }
    return SNAM_OK;
}

static snam_status inv_quadratic(snam_num *dst, const snam_num *a, const gens_t *g) {
    snam_num cur, acc, f;
    snam_num_init(&cur); snam_num_init(&acc); snam_num_init(&f);
    snam_status s = snam_num_copy(&cur, a);
    if (!s) s = snam_num_set_si(&acc, 1);
    for (int q = 0; !s && q < g->n; q++) {
        const unsigned p = g->id[q] & 0xFFFF;
        s = flip(&f, &cur, p);
        if (!s) s = snam_num_mul(&acc, &acc, &f);
        if (!s) s = snam_num_mul(&cur, &cur, &f);
    }
    /* cur agora é racional, não nulo: 1/a = acc / cur */
    if (!s && (cur.n != 1 || !key_is_one(&cur.k[0]))) s = SNAM_ENOTREPR;  /* não deveria ocorrer */
    if (!s) {
        mpz_t num, den;
        mpz_inits(num, den, NULL);
        snam__get_coef(num, &cur, 0);
        snam__get_den(den, &cur);
        /* 1/cur = den/num */
        snam_num r;
        snam_num_init(&r);
        s = snam__set_term_z(&r, den, num, key_one());
        if (!s) s = snam_num_mul(dst, &acc, &r);
        snam_num_clear(&r);
        mpz_clears(num, den, NULL);
    }
    snam_num_clear(&cur); snam_num_clear(&acc); snam_num_clear(&f);
    return s;
}

/* ---- caso geral: Gauss ---- */

static snam_key basis_key(const gens_t *g, unsigned long idx) {
    snam_key k = key_one();
    int nf = 0;
    /* g->id está na ordem de descoberta; a chave precisa dos fatores em
     * ordem crescente de id */
    unsigned exps[64];
    for (int q = 0; q < g->n; q++) {
        exps[q] = (unsigned)(idx % g->order[q]) * g->step[q];
        idx /= g->order[q];
    }
    int done[64] = {0};
    for (int r = 0; r < g->n; r++) {
        int best = -1;
        for (int q = 0; q < g->n; q++)
            if (!done[q] && (best < 0 || g->id[q] < g->id[best])) best = q;
        done[best] = 1;
        if (!exps[best]) continue;
        k.a = fac_put(k.a, nf++, (g->id[best] << 6) | exps[best]);
    }
    return k;
}

static long find_key(const snam_key *keys, unsigned long d, const snam_key *k) {
    for (unsigned long i = 0; i < d; i++) if (key_eq(&keys[i], k)) return (long)i;
    return -1;
}

static snam_status inv_gauss(snam_num *dst, const snam_num *a, const gens_t *g) {
    unsigned long d = 1;
    int nf_total = 0;
    for (int q = 0; q < g->n; q++) {
        d *= g->order[q];
        if (d > 256) return SNAM_ELIMIT;
        nf_total++;
    }
    if (nf_total > FAC_MAX) return SNAM_ERANGE;
    snam_key *keys = malloc(d * sizeof *keys);
    mpq_t *M = malloc(d * d * sizeof *M);
    mpq_t *y = malloc(d * sizeof *y);
    if (!keys || !M || !y) { free(keys); free(M); free(y); return SNAM_ENOMEM; }
    for (unsigned long i = 0; i < d * d; i++) mpq_init(M[i]);
    for (unsigned long i = 0; i < d; i++) { mpq_init(y[i]); keys[i] = basis_key(g, i); }

    /* A = a·D (coordenadas inteiras) */
    snam_num A, b, col;
    snam_num_init(&A); snam_num_init(&b); snam_num_init(&col);
    mpz_t den, t;
    mpz_inits(den, t, NULL);
    snam__get_den(den, a);
    snam_status s = snam_num_copy(&A, a);
    if (!s) s = snam__to_big(&A);
    if (!s) { mpz_set_ui(A.z[0], 1); }
    /* coluna j = A·b_j */
    for (unsigned long j = 0; !s && j < d; j++) {
        s = snam__set_term_si(&b, 1, 1, keys[j]);
        if (!s) s = snam_num_mul(&col, &A, &b);
        for (uint32_t i = 0; !s && i < col.n; i++) {
            long r = find_key(keys, d, &col.k[i]);
            if (r < 0) { s = SNAM_ENOTREPR; break; }
            snam__get_coef(mpq_numref(M[(unsigned long)r * d + j]), &col, i);
            snam__get_den(mpq_denref(M[(unsigned long)r * d + j]), &col);
            mpq_canonicalize(M[(unsigned long)r * d + j]);
        }
    }
    /* resolve M·y = e(1) */
    long one = find_key(keys, d, &(snam_key){0, T_ZERO});
    if (!s && one < 0) s = SNAM_ENOTREPR;
    if (!s) {
        mpq_set_ui(y[one], 1, 1);
        mpq_t f, tmp;
        mpq_init(f); mpq_init(tmp);
        for (unsigned long c = 0; !s && c < d; c++) {
            unsigned long p = c;
            while (p < d && mpq_sgn(M[p * d + c]) == 0) p++;
            if (p == d) { s = SNAM_EDIVZERO; break; }   /* singular: a = 0 */
            if (p != c) {
                for (unsigned long k = 0; k < d; k++) mpq_swap(M[p * d + k], M[c * d + k]);
                mpq_swap(y[p], y[c]);
            }
            for (unsigned long r = 0; r < d; r++) {
                if (r == c || mpq_sgn(M[r * d + c]) == 0) continue;
                mpq_div(f, M[r * d + c], M[c * d + c]);
                for (unsigned long k = c; k < d; k++) {
                    mpq_mul(tmp, f, M[c * d + k]);
                    mpq_sub(M[r * d + k], M[r * d + k], tmp);
                }
                mpq_mul(tmp, f, y[c]);
                mpq_sub(y[r], y[r], tmp);
            }
        }
        for (unsigned long c = 0; !s && c < d; c++) mpq_div(y[c], y[c], M[c * d + c]);
        mpq_clear(f); mpq_clear(tmp);
    }
    /* 1/a = D · Σ y_j b_j */
    if (!s) {
        snam_num acc, term;
        snam_num_init(&acc); snam_num_init(&term);
        for (unsigned long j = 0; !s && j < d; j++) {
            if (!mpq_sgn(y[j])) continue;
            mpz_mul(t, mpq_numref(y[j]), den);
            s = snam__set_term_z(&term, t, mpq_denref(y[j]), keys[j]);
            if (!s) s = snam_num_add(&acc, &acc, &term);
        }
        if (!s) snam_num_swap(dst, &acc);
        snam_num_clear(&acc); snam_num_clear(&term);
    }
    mpz_clears(den, t, NULL);
    snam_num_clear(&A); snam_num_clear(&b); snam_num_clear(&col);
    for (unsigned long i = 0; i < d * d; i++) mpq_clear(M[i]);
    for (unsigned long i = 0; i < d; i++) mpq_clear(y[i]);
    free(keys); free(M); free(y);
    return s;
}

/* ---- um só eixo ---- */

static snam_status inv_monomial(snam_num *dst, const snam_num *a) {
    mpz_t num, den, m;
    mpz_inits(num, den, m, NULL);
    snam__get_coef(num, a, 0);
    snam__get_den(den, a);
    mpz_set_ui(m, 1);
    snam_key k = key_one();
    int nf = 0;
    for (int f = 0; f < FAC_MAX; f++) {
        uint32_t v = fac_get(a->k[0].a, f);
        if (!v) break;
        /* p^(e/60) · p^((60−e)/60) = p */
        mpz_mul_ui(m, m, fac_val(v));
        k.a = fac_put(k.a, nf++, (v & ~63u) | (ROOT_UNIT - fac_exp(v)));
    }
    mpz_mul(num, num, m);   /* 1/(c/D · eixo) = D / (c · Π p) · eixo' */
    snam_status s = snam__set_term_z(dst, den, num, k);
    mpz_clears(num, den, m, NULL);
    return s;
}

snam_status snam_num_inv(snam_num *dst, const snam_num *a) {
    if (a->n == 0) return SNAM_EDIVZERO;
    const uint64_t T = a->k[0].t;
    for (uint32_t i = 1; i < a->n; i++) if (a->k[i].t != T) return SNAM_ENOTREPR;
    /* T⁻¹ */
    uint64_t Ti = T_ZERO;
    for (int j = 0; j < TR_COUNT; j++) {
        int e = tr_get(T, j);
        if (e == INT16_MIN) return SNAM_ERANGE;
        Ti = tr_set(Ti, j, -e);
    }
    if (!a->big && !snam__force_big) {
        int q = snam__quad_inv(dst, a, Ti);
        if (q <= 0) return (snam_status)-q;
    }
    if (a->n >= 2) {
        int q = snam__quad_inv_big(dst, a, Ti);
        if (q <= 0) return (snam_status)-q;
    }
    snam_num alpha, r;
    snam_num_init(&alpha); snam_num_init(&r);
    snam_status s = snam_num_copy(&alpha, a);
    for (uint32_t i = 0; !s && i < alpha.n; i++) alpha.k[i].t = T_ZERO;
    int generic = 0;
    for (uint32_t i = 0; i < alpha.n && !generic; i++)
        for (int f = 0; f < FAC_MAX; f++) {
            uint32_t v = fac_get(alpha.k[i].a, f);
            if (!v) break;
            if (fac_type(v)) { generic = 1; break; }
        }
    if (!s) {
        gens_t g;
        if (alpha.n == 1 && !generic) s = inv_monomial(&r, &alpha);
        else if (!collect(&g, &alpha)) s = SNAM_ERANGE;
        else if (only_square_roots(&alpha)) s = inv_quadratic(&r, &alpha, &g);
        else s = inv_gauss(&r, &alpha, &g);
    }
    if (!s) for (uint32_t i = 0; i < r.n; i++) r.k[i].t = Ti;
    if (!s) s = snam__check_limits(&r);
    if (!s) snam_num_swap(dst, &r);
    snam_num_clear(&alpha); snam_num_clear(&r);
    return s;
}
