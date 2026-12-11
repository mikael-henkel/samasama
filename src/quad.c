/*
 * SNAM — núcleo denso para raízes quadradas (o caso mais comum).
 *
 * Com só √p de até 3 primos, o ponto vira um vetor de 2^k coordenadas
 * indexado pelo subconjunto de primos (bit j = √p_j presente):
 *
 *     x = Σ_m v[m] · √(Π_{j∈m} p_j)
 *
 * e o produto é uma convolução por XOR:
 *
 *     v[m1 ^ m2] += a[m1] · b[m2] · Π_{j ∈ m1 & m2} p_j
 *
 * Tudo em __int128 na pilha, sem chaves nem ordenação no meio. Qualquer
 * estouro devolve 1 e o chamador usa o caminho geral.
 */
#include "core.h"

enum { QK = 3, QN = 1 << QK };

typedef struct {
    int k;
    unsigned p[QK];       /* primos em ordem crescente */
    u128 key[QN];         /* parte algébrica da chave de cada máscara */
    i128 cp[QN];          /* Π p_j dos bits de cada máscara */
} qbasis;

/* Junta os primos de x em b->p. 0 se x não é "só raízes quadradas". */
static int gather(qbasis *b, const snam_num *x, uint64_t *t) {
    *t = x->k[0].t;
    for (uint32_t i = 0; i < x->n; i++) {
        if (x->k[i].t != *t) return 0;
        for (int f = 0; f < FAC_MAX; f++) {
            uint32_t v = fac_get(x->k[i].a, f);
            if (!v) break;
            if (fac_type(v) || fac_exp(v) != 30) return 0;
            unsigned p = fac_val(v);
            int q = 0;
            while (q < b->k && b->p[q] != p) q++;
            if (q == b->k) {
                if (b->k == QK) return 0;
                b->p[b->k++] = p;
            }
        }
    }
    return 1;
}

static void finish_basis(qbasis *b) {
    for (int i = 1; i < b->k; i++)
        for (int j = i; j > 0 && b->p[j - 1] > b->p[j]; j--) { unsigned t = b->p[j]; b->p[j] = b->p[j - 1]; b->p[j - 1] = t; }
    for (int m = 0; m < (1 << b->k); m++) {
        u128 a = 0;
        i128 c = 1;
        int n = 0;
        for (int j = 0; j < b->k; j++) {
            if (!(m >> j & 1)) continue;
            a = fac_put(a, n++, fac_make(0, b->p[j], 30));
            c *= b->p[j];
        }
        b->key[m] = a;
        b->cp[m] = c;
    }
}

static int mask_of(const qbasis *b, u128 a) {
    int m = 0;
    for (int f = 0; f < FAC_MAX; f++) {
        uint32_t v = fac_get(a, f);
        if (!v) break;
        for (int j = 0; j < b->k; j++) if (b->p[j] == fac_val(v)) { m |= 1 << j; break; }
    }
    return m;
}

static void to_dense(i128 *v, const qbasis *b, const snam_num *x) {
    for (int m = 0; m < (1 << b->k); m++) v[m] = 0;
    for (uint32_t i = 0; i < x->n; i++) v[mask_of(b, x->k[i].a)] = x->c[i];
}

/* r = a·b; 0 = ok, 1 = estouro */
static int dense_mul(i128 *r, const i128 *a, const i128 *b, const qbasis *B) {
    const int n = 1 << B->k;
    for (int m = 0; m < n; m++) r[m] = 0;
    for (int i = 0; i < n; i++) {
        if (!a[i]) continue;
        for (int j = 0; j < n; j++) {
            if (!b[j]) continue;
            i128 p;
            if (__builtin_mul_overflow(a[i], b[j], &p)) return 1;
            const i128 c = B->cp[i & j];
            if (c != 1 && __builtin_mul_overflow(p, c, &p)) return 1;
            if (__builtin_add_overflow(r[i ^ j], p, &r[i ^ j])) return 1;
        }
    }
    return 0;
}

/* grava o vetor denso (com chave transcendente t) como número */
static snam_status emit(snam_num *dst, const i128 *v, const qbasis *B, uint64_t t, u128 D, int neg) {
    snam_key k[QN];
    i128 c[QN];
    uint32_t n = 0;
    for (int m = 0; m < (1 << B->k); m++) {
        if (!v[m]) continue;
        k[n].a = B->key[m];
        k[n].t = t;
        c[n] = neg ? -v[m] : v[m];
        /* inserção ordenada pela chave */
        for (uint32_t j = n; j > 0 && key_cmp(&k[j - 1], &k[j]) > 0; j--) {
            snam_key tk = k[j]; k[j] = k[j - 1]; k[j - 1] = tk;
            i128 tc = c[j]; c[j] = c[j - 1]; c[j - 1] = tc;
        }
        n++;
    }
    return snam__write_i128(dst, k, c, n, D);
}

int snam__quad_mul(snam_num *dst, const snam_num *a, const snam_num *b) {
    qbasis B;
    B.k = 0;
    uint64_t ta, tb, t;
    if (!gather(&B, a, &ta) || !gather(&B, b, &tb)) return 1;
    if (!trans_mul(&t, ta, tb)) return -SNAM_ERANGE;
    finish_basis(&B);
    i128 va[QN], vb[QN], r[QN];
    to_dense(va, &B, a);
    to_dense(vb, &B, b);
    if (dense_mul(r, va, vb, &B)) return 1;
    snam_status s = emit(dst, r, &B, t, (u128)(uint64_t)a->den * (uint64_t)b->den, 0);
    return s ? -(int)s : 0;
}

/*
 * 1/α para α só com raízes quadradas: multiplica pelos conjugados, um primo
 * por vez, até sobrar um inteiro N. α = A/D ⇒ 1/α = D·acc/N.
 * t é a chave transcendente já invertida.
 */
int snam__quad_inv(snam_num *dst, const snam_num *a, uint64_t t) {
    qbasis B;
    B.k = 0;
    uint64_t ta;
    if (a->big || !gather(&B, a, &ta)) return 1;
    finish_basis(&B);
    const int n = 1 << B.k;
    i128 cur[QN], acc[QN], f[QN] = {0}, tmp[QN] = {0};
    to_dense(cur, &B, a);
    for (int m = 0; m < n; m++) acc[m] = 0;
    acc[0] = 1;
    for (int j = 0; j < B.k; j++) {
        for (int m = 0; m < n; m++) f[m] = (m >> j & 1) ? -cur[m] : cur[m];
        if (dense_mul(tmp, acc, f, &B)) return 1;
        for (int m = 0; m < n; m++) acc[m] = tmp[m];
        if (dense_mul(tmp, cur, f, &B)) return 1;
        for (int m = 0; m < n; m++) cur[m] = tmp[m];
    }
    const i128 N = cur[0];
    if (!N) return -SNAM_EDIVZERO;
    const i128 D = a->den;
    for (int m = 0; m < n; m++)
        if (acc[m] && __builtin_mul_overflow(acc[m], D, &acc[m])) return 1;
    snam_status s = emit(dst, acc, &B, t, u128_abs(N), N < 0);
    return s ? -(int)s : 0;
}

/* ======================================================================
 * Modo grande: as mesmas contas com mpz, num vetor fixo de 2^k posições
 * (o layout do nf do FLINT, mas com a base de radicais do SNAM, escolhida
 * sozinha). O rascunho é por thread e troca de lugar com o resultado.
 * ====================================================================== */

static _Thread_local struct {
    mpz_t a[QN], b[QN], r[QN], f[QN], u[QN];
    mpz_t t[3], D, zero;
    int ready;
} zq;

static void zq_setup(void) {
    if (zq.ready) return;
    for (int m = 0; m < QN; m++) {
        mpz_init(zq.a[m]); mpz_init(zq.b[m]); mpz_init(zq.r[m]);
        mpz_init(zq.f[m]); mpz_init(zq.u[m]);
    }
    for (int i = 0; i < 3; i++) mpz_init(zq.t[i]);
    mpz_init(zq.D);
    mpz_init(zq.zero);
    zq.ready = 1;
}

void snam__quad_free(void) {
    if (!zq.ready) return;
    for (int m = 0; m < QN; m++) {
        mpz_clear(zq.a[m]); mpz_clear(zq.b[m]); mpz_clear(zq.r[m]);
        mpz_clear(zq.f[m]); mpz_clear(zq.u[m]);
    }
    for (int i = 0; i < 3; i++) mpz_clear(zq.t[i]);
    mpz_clear(zq.D);
    mpz_clear(zq.zero);
    zq.ready = 0;
}

static void to_dense_z(mpz_t *v, const qbasis *b, const snam_num *x) {
    for (int m = 0; m < (1 << b->k); m++) mpz_set_ui(v[m], 0);
    for (uint32_t i = 0; i < x->n; i++) {
        mpz_ptr o = v[mask_of(b, x->k[i].a)];
        if (x->big) mpz_set(o, x->z[i + 1]);
        else mpz_set_si(o, (long)x->c[i]);
    }
}

static void den_z(mpz_t d, const snam_num *x) {
    if (x->big) mpz_set(d, x->z[0]);
    else mpz_set_si(d, (long)x->den);
}

/* Coordenadas por referência, sem cópia: no modo grande aponta direto para os
 * mpz do operando; no pequeno, para um mpz do rascunho com o valor (cada
 * coordenada pequena ou grande, uma a uma). Posições vazias apontam para 0. */
static void to_dense_ref(mpz_srcptr *v, mpz_t *hold, const qbasis *b, const snam_num *x) {
    for (int m = 0; m < (1 << b->k); m++) v[m] = zq.zero;
    for (uint32_t i = 0; i < x->n; i++) {
        const int m = mask_of(b, x->k[i].a);
        if (x->big) {
            v[m] = x->z[i + 1];
        } else {
            mpz_set_si(hold[m], (long)x->c[i]);
            v[m] = hold[m];
        }
    }
}

static void refs(mpz_srcptr *p, mpz_t *v, int n) {
    for (int m = 0; m < n; m++) p[m] = v[m];
}

/* r = a·b (r não apelida a nem b). sq: a = b, usa a fórmula do quadrado. */
static void dense_mul_z(mpz_t *r, mpz_srcptr const *a, mpz_srcptr const *b, const qbasis *B, int sq) {
    const int n = 1 << B->k;
    mpz_ptr t0 = zq.t[0], t1 = zq.t[1], t2 = zq.t[2];
    if (B->k == 1) {
        const unsigned long p = (unsigned long)B->cp[1];
        if (sq) {
            /* (a0 + a1·√p)² = a0² + p·a1² + 2·a0·a1·√p */
            mpz_mul(t0, a[0], a[0]);
            mpz_mul(t1, a[1], a[1]);
            mpz_mul(r[1], a[0], a[1]);
            mpz_mul_2exp(r[1], r[1], 1);
        } else if (mpz_size(a[0]) >= 8 && mpz_size(a[1]) >= 8 && mpz_size(b[0]) >= 8 && mpz_size(b[1]) >= 8) {
            /* Karatsuba: três produtos em vez de quatro */
            mpz_mul(t0, a[0], b[0]);
            mpz_mul(t1, a[1], b[1]);
            mpz_add(t2, a[0], a[1]);
            mpz_add(r[1], b[0], b[1]);
            mpz_mul(r[1], r[1], t2);
            mpz_sub(r[1], r[1], t0);
            mpz_sub(r[1], r[1], t1);
        } else {
            mpz_mul(t0, a[0], b[0]);
            mpz_mul(t1, a[1], b[1]);
            mpz_mul(r[1], a[0], b[1]);
            mpz_addmul(r[1], a[1], b[0]);
        }
        mpz_mul_ui(r[0], t1, p);
        mpz_add(r[0], r[0], t0);
        return;
    }
    for (int m = 0; m < n; m++) mpz_set_ui(r[m], 0);
    for (int i = 0; i < n; i++) {
        if (!mpz_sgn(a[i])) continue;
        for (int j = sq ? i : 0; j < n; j++) {
            if (!mpz_sgn(b[j])) continue;
            unsigned long c = (unsigned long)B->cp[i & j];
            if (sq && j != i) c *= 2;
            mpz_mul(t0, a[i], b[j]);
            if (c == 1) mpz_add(r[i ^ j], r[i ^ j], t0);
            else mpz_addmul_ui(r[i ^ j], t0, c);
        }
    }
}

/* grava v (coordenadas) / D em dst, na ordem das chaves; v e D viram lixo */
static snam_status emit_z(snam_num *dst, mpz_t *v, const qbasis *B, uint64_t t, mpz_t D) {
    int ord[QN], n = 0;
    for (int m = 0; m < (1 << B->k); m++) {
        if (!mpz_sgn(v[m])) continue;
        ord[n] = m;
        for (int j = n; j > 0 && B->key[ord[j - 1]] > B->key[ord[j]]; j--) {
            const int tm = ord[j]; ord[j] = ord[j - 1]; ord[j - 1] = tm;
        }
        n++;
    }
    snam_status s = snam__reserve(dst, (uint32_t)n);
    if (!s) s = snam__zreserve(dst, (uint32_t)n);
    if (s) return s;
    for (int q = 0; q < n; q++) {
        dst->k[q].a = B->key[ord[q]];
        dst->k[q].t = t;
        mpz_swap(dst->z[q + 1], v[ord[q]]);
    }
    mpz_swap(dst->z[0], D);
    dst->n = (uint32_t)n;
    dst->big = 1;
    return snam__finish_big(dst);
}

/* Q(√p) por referência: x = x0 + x1·√p, até dois termos. 0 = outra forma. */
static int q1_ref(const snam_num *x, uint64_t *t, uint32_t *f1, u128 *kp, mpz_srcptr v[2], mpz_t *hold) {
    if (x->n > 2) return 0;
    v[0] = v[1] = zq.zero;
    *t = x->k[0].t;
    for (uint32_t i = 0; i < x->n; i++) {
        const snam_key *k = &x->k[i];
        if (k->t != *t) return 0;
        int slot = 0;
        if (k->a) {
            const uint32_t f = fac_get(k->a, 0);
            if (fac_get(k->a, 1) || fac_type(f) || fac_exp(f) != 30) return 0;
            if (*f1 && *f1 != f) return 0;
            *f1 = f;
            *kp = k->a;
            slot = 1;
        }
        if (x->big) {
            v[slot] = x->z[i + 1];
        } else {
            mpz_set_si(hold[slot], (long)x->c[i]);
            v[slot] = hold[slot];
        }
    }
    return 1;
}

/* (a0 + a1√p)(b0 + b1√p) com mpz, sem montar base nem ordenar (o qnf do
 * FLINT). 1 = não é Q(√p). */
static int q1_mul_big(snam_num *dst, const snam_num *a, const snam_num *b) {
    uint64_t ta, tb, t;
    uint32_t f = 0;
    u128 kp = 0;
    mpz_srcptr x[2], y[2];
    zq_setup();
    if (!q1_ref(a, &ta, &f, &kp, x, zq.a) || !q1_ref(b, &tb, &f, &kp, y, zq.b)) return 1;
    if (!trans_mul(&t, ta, tb)) return -SNAM_ERANGE;
    qbasis B;
    B.k = 1;
    B.key[0] = 0;
    B.key[1] = kp;
    B.cp[0] = 1;
    B.cp[1] = f ? (i128)fac_val(f) : 0;
    const int sq = a == b;
    dense_mul_z(zq.r, x, sq ? x : y, &B, sq);
    den_z(zq.t[0], a);
    den_z(zq.t[1], b);
    mpz_mul(zq.D, zq.t[0], zq.t[1]);
    snam_status s = emit_z(dst, zq.r, &B, t, zq.D);
    return s ? -(int)s : 0;
}

int snam__quad_mul_big(snam_num *dst, const snam_num *a, const snam_num *b) {
    const int q1 = q1_mul_big(dst, a, b);
    if (q1 != 1) return q1;
    qbasis B;
    B.k = 0;
    uint64_t ta, tb, t;
    if (!gather(&B, a, &ta) || !gather(&B, b, &tb)) return 1;
    if (!trans_mul(&t, ta, tb)) return -SNAM_ERANGE;
    finish_basis(&B);
    zq_setup();
    const int sq = a == b;
    mpz_srcptr pa[QN], pb[QN];
    to_dense_ref(pa, zq.a, &B, a);
    if (!sq) to_dense_ref(pb, zq.b, &B, b);
    /* dst pode apelidar a ou b: o produto vai para zq.r e só depois troca */
    dense_mul_z(zq.r, pa, sq ? pa : pb, &B, sq);
    den_z(zq.t[0], a);
    den_z(zq.t[1], b);
    mpz_mul(zq.D, zq.t[0], zq.t[1]);
    snam_status s = emit_z(dst, zq.r, &B, t, zq.D);
    return s ? -(int)s : 0;
}

/* cur·σ_j(cur), com cur = A + B·√p_j: é A² − p_j·B², dois quadrados no
 * subcorpo sem p_j (um quarto dos produtos de um produto geral). */
static void norm_step(const qbasis *B, int j) {
    const int n = 1 << B->k, bit = 1 << j;
    mpz_srcptr v[QN], w[QN];
    for (int m = 0; m < n; m++) {
        v[m] = m & bit ? zq.zero : zq.a[m];
        w[m] = m & bit ? zq.zero : zq.a[m | bit];
    }
    dense_mul_z(zq.u, v, v, B, 1);
    dense_mul_z(zq.r, w, w, B, 1);
    const unsigned long p = (unsigned long)B->p[j];
    for (int m = 0; m < n; m++) {
        mpz_submul_ui(zq.u[m], zq.r[m], p);
        mpz_swap(zq.a[m], zq.u[m]);
    }
}

/* Conjugados um primo por vez: no fim cur = (N, 0, …) e acc·A = N. */
static int conj_product_z(qbasis *B, const snam_num *a) {
    const int n = 1 << B->k;
    to_dense_z(zq.a, B, a);                 /* cur */
    for (int j = 0; j < B->k; j++) {
        for (int m = 0; m < n; m++) {
            if (m >> j & 1) mpz_neg(zq.f[m], zq.a[m]);
            else mpz_set(zq.f[m], zq.a[m]);
        }
        if (j == 0) {
            for (int m = 0; m < n; m++) mpz_set(zq.b[m], zq.f[m]);      /* acc = f */
        } else {
            mpz_srcptr pb[QN], pf[QN];
            refs(pb, zq.b, n);
            refs(pf, zq.f, n);
            dense_mul_z(zq.u, pb, pf, B, 0);
            for (int m = 0; m < n; m++) mpz_swap(zq.b[m], zq.u[m]);
        }
        norm_step(B, j);
    }
    return mpz_sgn(zq.a[0]) != 0;
}

int snam__quad_inv_big(snam_num *dst, const snam_num *a, uint64_t t) {
    qbasis B;
    B.k = 0;
    uint64_t ta;
    if (!gather(&B, a, &ta)) return 1;
    finish_basis(&B);
    zq_setup();
    if (B.k == 0) return 1;
    if (!conj_product_z(&B, a)) return -SNAM_EDIVZERO;
    /* α = A/D ⇒ 1/α = D·acc/N */
    const int n = 1 << B.k;
    den_z(zq.t[0], a);
    mpz_ptr N = zq.a[0];
    const int neg = mpz_sgn(N) < 0;
    for (int m = 0; m < n; m++) {
        mpz_mul(zq.b[m], zq.b[m], zq.t[0]);
        if (neg) mpz_neg(zq.b[m], zq.b[m]);
    }
    mpz_abs(zq.D, N);
    snam_status s = emit_z(dst, zq.b, &B, t, zq.D);
    return s ? -(int)s : 0;
}

int snam__quad_cofactor(snam_num *y, mpz_t N, const snam_num *a) {
    qbasis B;
    B.k = 0;
    uint64_t ta;
    if (a->n < 2 || !gather(&B, a, &ta) || ta != T_ZERO) return 1;
    finish_basis(&B);
    if (B.k == 0) return 1;
    zq_setup();
    if (!conj_product_z(&B, a)) return -SNAM_EDIVZERO;
    mpz_set(N, zq.a[0]);
    mpz_set_ui(zq.D, 1);
    snam_status s = emit_z(y, zq.b, &B, T_ZERO, zq.D);
    return s ? -(int)s : 0;
}
