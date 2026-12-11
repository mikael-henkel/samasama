/*
 * SNAM — símbolos definidos por equação e o valor de cada eixo.
 *
 * Todo valor sai como intervalo de inteiros [lo, hi] em unidades de 2^-prec,
 * com piso e teto rigorosos:
 *   p^(k/n)  raiz inteira exata de p^k·2^(n·prec)
 *   gerador  raiz do polinômio refinada por Newton, conferida por sinal
 *   π        série de Chudnovsky (binary splitting)
 *   e        Σ 1/k! (binary splitting)
 *   ln 2     2·atanh(1/3) (binary splitting)
 * Os valores-base ficam num cache por thread, na maior precisão já pedida.
 */
#include "core.h"

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

snam_gen *snam__gens[GEN_MAX];
unsigned snam__ngens = 0;

/* ======================= polinômios sobre Q ======================= */

typedef struct { int deg; mpq_t c[GEN_MAX_DEG + 1]; } qpoly;   /* deg = -1: zero */

static void qp_init(qpoly *p) { p->deg = -1; for (int i = 0; i <= GEN_MAX_DEG; i++) mpq_init(p->c[i]); }
static void qp_clear(qpoly *p) { for (int i = 0; i <= GEN_MAX_DEG; i++) mpq_clear(p->c[i]); }
static void qp_norm(qpoly *p) { while (p->deg >= 0 && !mpq_sgn(p->c[p->deg])) p->deg--; }
static void qp_set(qpoly *d, const qpoly *s) {
    d->deg = s->deg;
    for (int i = 0; i <= GEN_MAX_DEG; i++) mpq_set(d->c[i], s->c[i]);
}

/* r = a mod b (b ≠ 0) */
static void qp_rem(qpoly *r, const qpoly *a, const qpoly *b) {
    mpq_t f, t;
    mpq_init(f); mpq_init(t);
    qp_set(r, a);
    while (r->deg >= b->deg) {
        mpq_div(f, r->c[r->deg], b->c[b->deg]);
        const int sh = r->deg - b->deg;
        for (int i = 0; i <= b->deg; i++) {
            mpq_mul(t, f, b->c[i]);
            mpq_sub(r->c[i + sh], r->c[i + sh], t);
        }
        mpq_set_ui(r->c[r->deg], 0, 1);
        qp_norm(r);
    }
    mpq_clear(f); mpq_clear(t);
}

static int qp_sign_at(const qpoly *p, const mpq_t x) {
    mpq_t acc;
    mpq_init(acc);
    for (int i = p->deg; i >= 0; i--) { mpq_mul(acc, acc, x); mpq_add(acc, acc, p->c[i]); }
    int s = mpq_sgn(acc);
    mpq_clear(acc);
    return s;
}

/* ======================= polinômios mod p ======================= */

typedef struct { int deg; uint64_t c[2 * GEN_MAX_DEG + 2]; } mpoly;

static uint64_t md_pow(uint64_t b, uint64_t e, uint64_t p) {
    uint64_t r = 1;
    b %= p;
    while (e) { if (e & 1) r = r * b % p; b = b * b % p; e >>= 1; }
    return r;
}
static uint64_t md_inv(uint64_t a, uint64_t p) { return md_pow(a, p - 2, p); }
static void mp_norm(mpoly *a) { while (a->deg >= 0 && !a->c[a->deg]) a->deg--; }

static void mp_rem(mpoly *r, const mpoly *b, uint64_t p) {
    const uint64_t il = md_inv(b->c[b->deg], p);
    while (r->deg >= b->deg) {
        const uint64_t f = r->c[r->deg] * il % p;
        const int sh = r->deg - b->deg;
        for (int i = 0; i <= b->deg; i++) r->c[i + sh] = (r->c[i + sh] + p - f * b->c[i] % p) % p;
        mp_norm(r);
    }
}

static void mp_mulmod(mpoly *out, const mpoly *a, const mpoly *b, const mpoly *f, uint64_t p) {
    mpoly r;
    memset(&r, 0, sizeof r);
    r.deg = (a->deg < 0 || b->deg < 0) ? -1 : a->deg + b->deg;
    for (int i = 0; i <= a->deg; i++)
        for (int j = 0; j <= b->deg; j++) r.c[i + j] = (r.c[i + j] + a->c[i] * b->c[j]) % p;
    mp_norm(&r);
    mp_rem(&r, f, p);
    *out = r;
}

static void mp_gcd(mpoly *g, const mpoly *a, const mpoly *b, uint64_t p) {
    mpoly x = *a, y = *b;
    while (y.deg >= 0) { mp_rem(&x, &y, p); mpoly t = x; x = y; y = t; }
    *g = x;
}

/* q = a / b exato */
static void mp_div(mpoly *q, const mpoly *a, const mpoly *b, uint64_t p) {
    mpoly r = *a;
    memset(q, 0, sizeof *q);
    q->deg = a->deg - b->deg;
    const uint64_t il = md_inv(b->c[b->deg], p);
    while (r.deg >= b->deg && r.deg >= 0) {
        const uint64_t f = r.c[r.deg] * il % p;
        const int sh = r.deg - b->deg;
        q->c[sh] = f;
        for (int i = 0; i <= b->deg; i++) r.c[i + sh] = (r.c[i + sh] + p - f * b->c[i] % p) % p;
        mp_norm(&r);
    }
}

/* Somas possíveis de graus de fatores mod p (bit k = existe sub-multiconjunto
 * com soma k). Devolve 0 se p não serve (f mod p com fator repetido). */
static int ddf_sums(uint32_t *sums, const long *c, unsigned deg, uint64_t p) {
    mpoly f, df, g;
    memset(&f, 0, sizeof f);
    f.deg = (int)deg;
    for (unsigned i = 0; i < deg; i++) f.c[i] = (uint64_t)(((c[i] % (long)p) + (long)p) % (long)p);
    f.c[deg] = 1;
    memset(&df, 0, sizeof df);
    df.deg = (int)deg - 1;
    for (unsigned i = 1; i <= deg; i++) df.c[i - 1] = f.c[i] * i % p;
    mp_norm(&df);
    mp_gcd(&g, &f, &df, p);
    if (g.deg != 0) return 0;
    uint32_t s = 1;
    mpoly rest = f, h, x;
    memset(&x, 0, sizeof x);
    x.deg = 1; x.c[1] = 1;
    h = x;
    for (int i = 1; 2 * i <= rest.deg; i++) {
        /* h = h^p mod rest */
        mpoly acc, base = h;
        memset(&acc, 0, sizeof acc);
        acc.deg = 0; acc.c[0] = 1;
        for (uint64_t e = p; e; e >>= 1) {
            if (e & 1) mp_mulmod(&acc, &acc, &base, &rest, p);
            mp_mulmod(&base, &base, &base, &rest, p);
        }
        h = acc;
        mpoly hx = h;
        if (hx.deg < 1) { hx.deg = 1; }
        hx.c[1] = (hx.c[1] + p - 1) % p;
        mp_norm(&hx);
        mp_gcd(&g, &rest, &hx, p);
        if (g.deg > 0) {
            for (int k = 0; k < g.deg / i; k++) s |= s << i;
            mpoly q;
            mp_div(&q, &rest, &g, p);
            rest = q;
            mp_rem(&h, &rest, p);
        }
    }
    if (rest.deg > 0) s |= s << rest.deg;
    *sums = s;
    return 1;
}

static int is_prime_small(unsigned long n) {
    if (n < 2) return 0;
    for (unsigned long d = 2; d * d <= n; d++) if (n % d == 0) return 0;
    return 1;
}

/* Irredutível sobre Q se nenhuma soma 1..deg-1 é possível em todos os p. */
static int prove_irreducible(const long *c, unsigned deg) {
    const uint32_t inner = ((1u << deg) - 1) & ~1u;   /* bits 1..deg-1 */
    uint32_t common = inner;
    int used = 0;
    for (unsigned long p = 3; p < 5000 && used < 200; p += 2) {
        if (!is_prime_small(p)) continue;
        uint32_t s;
        if (!ddf_sums(&s, c, deg, p)) continue;
        used++;
        common &= s;
        if (!(common & inner)) return 1;
    }
    return 0;
}

/* ======================= registro ======================= */

static long bitlen_si(long v) { unsigned long a = v < 0 ? (unsigned long)-v : (unsigned long)v; long b = 0; while (a) { b++; a >>= 1; } return b; }

/* f(m·2^-P)·2^(deg·P), exato */
static int gen_sign_at(const snam_gen *g, const mpz_t m, long P) {
    mpz_t acc, t;
    mpz_init_set_ui(acc, 1);
    mpz_init(t);
    for (int j = (int)g->deg - 1; j >= 0; j--) {
        mpz_mul(acc, acc, m);
        mpz_mul_2exp(t, g->c[j], (mp_bitcnt_t)(P * ((long)g->deg - j)));
        mpz_add(acc, acc, t);
    }
    int s = mpz_sgn(acc);
    mpz_clears(acc, t, NULL);
    return s;
}

/* bracket dyádico guardado no gerador */
typedef struct { mpz_t lo, hi; long prec; int slo; } gen_bracket;
static gen_bracket g_br[GEN_MAX];

snam_status snam_sym_algebraic(snam_sym *out, const long *c, unsigned deg,
                               const mpq_t lo, const mpq_t hi, const char *name) {
    if (!out || !c || deg < 3 || deg > GEN_MAX_DEG || mpq_sgn(lo) < 0 || mpq_cmp(lo, hi) >= 0) return SNAM_EINVAL;
    if (snam__ngens == GEN_MAX) return SNAM_ELIMIT;
    for (unsigned i = 0; i < deg; i++) if (c[i] == LONG_MIN) return SNAM_EINVAL;
    /* x^n − a é radical: registrar à parte duplicaria ∛a etc. e quebraria a
     * forma canônica. Use snam_num_set_root. */
    {
        int middle = 0;
        for (unsigned i = 1; i < deg; i++) middle |= c[i] != 0;
        if (!middle) return SNAM_EINVAL;
    }

    qpoly seq[GEN_MAX_DEG + 2];
    int ns = 0;
    for (int i = 0; i < GEN_MAX_DEG + 2; i++) qp_init(&seq[i]);
    seq[0].deg = (int)deg;
    for (unsigned i = 0; i < deg; i++) mpq_set_si(seq[0].c[i], c[i], 1);
    mpq_set_ui(seq[0].c[deg], 1, 1);
    seq[1].deg = (int)deg - 1;
    for (unsigned i = 1; i <= deg; i++) { mpq_set(seq[1].c[i - 1], seq[0].c[i]); mpz_mul_ui(mpq_numref(seq[1].c[i - 1]), mpq_numref(seq[1].c[i - 1]), i); }
    ns = 2;
    while (seq[ns - 1].deg > 0) {
        qp_rem(&seq[ns], &seq[ns - 2], &seq[ns - 1]);
        for (int i = 0; i <= seq[ns].deg; i++) mpq_neg(seq[ns].c[i], seq[ns].c[i]);
        if (seq[ns].deg < 0) break;
        ns++;
    }
    snam_status s = SNAM_OK;
    /* último resto não constante (ou zero) = fator repetido */
    if (seq[ns - 1].deg > 0) s = SNAM_EINVAL;
    if (!s && (qp_sign_at(&seq[0], lo) == 0 || qp_sign_at(&seq[0], hi) == 0)) s = SNAM_EINVAL;
    if (!s) {
        int vlo = 0, vhi = 0, plo = 0, phi = 0;
        for (int i = 0; i < ns; i++) {
            int a = qp_sign_at(&seq[i], lo), b = qp_sign_at(&seq[i], hi);
            if (a) { if (plo && a != plo) vlo++; plo = a; }
            if (b) { if (phi && b != phi) vhi++; phi = b; }
        }
        if (vlo - vhi != 1) s = SNAM_EINVAL;
    }
    if (!s && !prove_irreducible(c, deg)) s = SNAM_EINVAL;

    snam_gen *g = NULL;
    if (!s) {
        g = calloc(1, sizeof *g);
        if (!g) s = SNAM_ENOMEM;
    }
    if (!s) {
        g->deg = deg;
        for (unsigned i = 0; i <= deg; i++) mpz_init(g->c[i]);
        for (unsigned i = 0; i < deg; i++) mpz_set_si(g->c[i], c[i]);
        mpz_set_ui(g->c[deg], 1);
        /* red[e-deg] = g^e na base 1..g^(deg-1) */
        for (unsigned r = 0; r + 1 < deg; r++)
            for (unsigned j = 0; j < GEN_MAX_DEG; j++) mpz_init(g->red[r][j]);
        for (unsigned j = 0; j < deg; j++) mpz_neg(g->red[0][j], g->c[j]);
        for (unsigned r = 1; r + 1 < deg; r++) {
            /* g^(deg+r) = g · g^(deg+r-1) */
            mpz_t top;
            mpz_init_set(top, g->red[r - 1][deg - 1]);
            for (unsigned j = deg - 1; j > 0; j--) mpz_set(g->red[r][j], g->red[r - 1][j - 1]);
            mpz_set_ui(g->red[r][0], 0);
            for (unsigned j = 0; j < deg; j++) mpz_addmul(g->red[r][j], top, g->red[0][j]);
            mpz_clear(top);
        }
        long mx = 0;
        for (unsigned i = 0; i < deg; i++) { long b = bitlen_si(c[i]); if (b > mx) mx = b; }
        g->bound_bits = (unsigned)mx + 2;   /* Cauchy: |raiz| ≤ 1 + max|c_i| */
        mpq_init(g->lo); mpq_init(g->hi);
        mpq_set(g->lo, lo); mpq_set(g->hi, hi);
        snprintf(g->name, sizeof g->name, "%s", name && *name ? name : "α");

        /* bracket dyádico de 64 bits por bisseção racional */
        mpq_t l, h, m;
        mpq_inits(l, h, m, NULL);
        mpq_set(l, lo); mpq_set(h, hi);
        const int sl = qp_sign_at(&seq[0], l);
        mpq_t w;
        mpq_init(w);
        for (;;) {
            mpq_sub(w, h, l);
            mpz_mul_2exp(mpq_numref(w), mpq_numref(w), 70);
            if (mpz_cmp(mpq_numref(w), mpq_denref(w)) < 0) break;
            mpq_add(m, l, h);
            mpz_mul_2exp(mpq_denref(m), mpq_denref(m), 1);
            mpq_canonicalize(m);
            int sm = qp_sign_at(&seq[0], m);
            if (sm == sl) mpq_set(l, m); else mpq_set(h, m);
        }
        gen_bracket *br = &g_br[snam__ngens];
        mpz_init(br->lo); mpz_init(br->hi);
        br->prec = 64;
        mpz_mul_2exp(mpq_numref(w), mpq_numref(l), 64);
        mpz_fdiv_q(br->lo, mpq_numref(w), mpq_denref(l));
        mpz_mul_2exp(mpq_numref(w), mpq_numref(h), 64);
        mpz_cdiv_q(br->hi, mpq_numref(w), mpq_denref(h));
        br->slo = sl;
        snam__gens[snam__ngens] = g;
        /* confere: sinais opostos nas pontas (a raiz é a única do intervalo) */
        if (gen_sign_at(g, br->lo, 64) != sl || gen_sign_at(g, br->hi, 64) != -sl) {
            s = SNAM_EINVAL;   /* raízes coladas demais para 64 bits */
            mpz_clear(br->lo); mpz_clear(br->hi);
        }
        mpq_clears(l, h, m, w, NULL);
        if (!s) *out = snam__ngens++;
        else {
            snam__gens[snam__ngens] = NULL;
            for (unsigned i = 0; i <= deg; i++) mpz_clear(g->c[i]);
            for (unsigned r = 0; r + 1 < deg; r++)
                for (unsigned j = 0; j < GEN_MAX_DEG; j++) mpz_clear(g->red[r][j]);
            mpq_clear(g->lo); mpq_clear(g->hi);
            free(g);
        }
    }
    for (int i = 0; i < GEN_MAX_DEG + 2; i++) qp_clear(&seq[i]);
    return s;
}

/* ======================= constantes por binary splitting ======================= */

/* π (Chudnovsky): P, Q, T de [a, b) */
static void chud_bs(mpz_t P, mpz_t Q, mpz_t T, unsigned long a, unsigned long b) {
    if (b - a == 1) {
        if (a == 0) { mpz_set_ui(P, 1); mpz_set_ui(Q, 1); }
        else {
            mpz_set_ui(P, 6 * a - 5);
            mpz_mul_ui(P, P, 2 * a - 1);
            mpz_mul_ui(P, P, 6 * a - 1);
            mpz_set_ui(Q, a);
            mpz_mul_ui(Q, Q, a);
            mpz_mul_ui(Q, Q, a);
            mpz_mul_ui(Q, Q, 10939058860032000ul);   /* 640320³/24 */
        }
        mpz_set_ui(T, 545140134);
        mpz_mul_ui(T, T, a);
        mpz_add_ui(T, T, 13591409);
        mpz_mul(T, T, P);
        if (a & 1) mpz_neg(T, T);
        return;
    }
    unsigned long m = (a + b) / 2;
    mpz_t P2, Q2, T2;
    mpz_inits(P2, Q2, T2, NULL);
    chud_bs(P, Q, T, a, m);
    chud_bs(P2, Q2, T2, m, b);
    mpz_mul(T, T, Q2);
    mpz_addmul(T, P, T2);
    mpz_mul(P, P, P2);
    mpz_mul(Q, Q, Q2);
    mpz_clears(P2, Q2, T2, NULL);
}

static void const_pi(mpz_t lo, mpz_t hi, long P) {
    const long W = P + 64;
    unsigned long N = (unsigned long)(W + 64) / 47 + 2;
    mpz_t Pq, Q, T, r, fl, num;
    mpz_inits(Pq, Q, T, r, fl, num, NULL);
    chud_bs(Pq, Q, T, 0, N);
    /* S·2^W ∈ [fl − 1, fl + 2] (piso e resto da série, |R|·2^W ≤ 1) */
    mpz_mul_2exp(fl, T, (mp_bitcnt_t)W);
    mpz_fdiv_q(fl, fl, Q);
    /* √10005·2^W ∈ [r, r+1] */
    mpz_set_ui(r, 10005);
    mpz_mul_2exp(r, r, (mp_bitcnt_t)(2 * W));
    mpz_sqrt(r, r);
    /* π = 426880·√10005 / S */
    mpz_mul_ui(num, r, 426880);
    mpz_mul_2exp(num, num, (mp_bitcnt_t)P);
    mpz_add_ui(T, fl, 2);
    mpz_fdiv_q(lo, num, T);
    mpz_add_ui(num, r, 1);
    mpz_mul_ui(num, num, 426880);
    mpz_mul_2exp(num, num, (mp_bitcnt_t)P);
    mpz_sub_ui(T, fl, 1);
    mpz_cdiv_q(hi, num, T);
    mpz_clears(Pq, Q, T, r, fl, num, NULL);
}

/* e: Σ_{k=a+1}^{b} a!/k! = T/Q */
static void e_bs(mpz_t Q, mpz_t T, unsigned long a, unsigned long b) {
    if (b - a == 1) { mpz_set_ui(Q, b); mpz_set_ui(T, 1); return; }
    unsigned long m = (a + b) / 2;
    mpz_t Q2, T2;
    mpz_inits(Q2, T2, NULL);
    e_bs(Q, T, a, m);
    e_bs(Q2, T2, m, b);
    mpz_mul(T, T, Q2);
    mpz_add(T, T, T2);
    mpz_mul(Q, Q, Q2);
    mpz_clears(Q2, T2, NULL);
}

static void const_e(mpz_t lo, mpz_t hi, long P) {
    /* N com (N+1)! > 2^(P+8): resto < 2/(N+1)! */
    double lg = 0;
    unsigned long N = 1;
    while (lg < (double)P + 10) { N++; lg += log2((double)N); }
    mpz_t Q, T;
    mpz_inits(Q, T, NULL);
    e_bs(Q, T, 0, N);
    mpz_add(T, T, Q);                       /* 1 + Σ_{k≥1} */
    mpz_mul_2exp(T, T, (mp_bitcnt_t)P);
    mpz_fdiv_q(lo, T, Q);
    mpz_add_ui(hi, lo, 2);
    mpz_clears(Q, T, NULL);
}

/* ln 2 = (2/3)·Σ_{k≥0} 1/((2k+1)·9^k);  [a,b): T/(B·Q) */
static void ln2_bs(mpz_t B, mpz_t Q, mpz_t T, unsigned long a, unsigned long b) {
    if (b - a == 1) { mpz_set_ui(B, 2 * a + 1); mpz_set_ui(Q, 9); mpz_set_ui(T, 9); return; }
    unsigned long m = (a + b) / 2;
    mpz_t B2, Q2, T2;
    mpz_inits(B2, Q2, T2, NULL);
    ln2_bs(B, Q, T, a, m);
    ln2_bs(B2, Q2, T2, m, b);
    /* T = T1·B2·Q2 + B1·T2 */
    mpz_mul(T, T, B2);
    mpz_mul(T, T, Q2);
    mpz_addmul(T, B, T2);
    mpz_mul(B, B, B2);
    mpz_mul(Q, Q, Q2);
    mpz_clears(B2, Q2, T2, NULL);
}

static void const_ln2(mpz_t lo, mpz_t hi, long P) {
    unsigned long N = (unsigned long)((double)(P + 16) / 3.1699) + 2;
    mpz_t B, Q, T;
    mpz_inits(B, Q, T, NULL);
    ln2_bs(B, Q, T, 0, N);
    /* S = T/(B·Q)·... a primeira folha usa T/(B·Q) = 9/(1·9) = 1 */
    mpz_mul(B, B, Q);
    mpz_mul_ui(B, B, 3);
    mpz_mul_2exp(T, T, (mp_bitcnt_t)(P + 1));
    mpz_fdiv_q(lo, T, B);
    mpz_add_ui(hi, lo, 2);
    mpz_clears(B, Q, T, NULL);
}

/* ======================= cache por thread ======================= */

enum { K_ROOT = 1, K_GEN = 2, K_TRANS = 3, CACHE_N = 64 };

typedef struct { int kind; unsigned a, b; long prec; mpz_t lo, hi; } centry;

static _Thread_local centry cache[CACHE_N];
static _Thread_local int cache_ready, cache_next;

static void cache_setup(void) {
    if (cache_ready) return;
    for (int i = 0; i < CACHE_N; i++) { mpz_init(cache[i].lo); mpz_init(cache[i].hi); cache[i].kind = 0; }
    cache_ready = 1;
}

typedef struct { snam_key k; double h, l; int ok; } ddentry;
enum { DD_N = 1024 };
static _Thread_local ddentry *dd_tab;

void snam_free_cache(void) {
    if (cache_ready) {
        for (int i = 0; i < CACHE_N; i++) { mpz_clear(cache[i].lo); mpz_clear(cache[i].hi); }
        cache_ready = 0;
    }
    free(dd_tab);
    dd_tab = NULL;
    snam__scratch_free();
    snam__quad_free();
}

/* p^(r/n) */
static void root_compute(mpz_t lo, mpz_t hi, unsigned p, unsigned r, unsigned n, long P) {
    mpz_ui_pow_ui(lo, p, r);
    mpz_mul_2exp(lo, lo, (mp_bitcnt_t)(n * P));
    int exact = mpz_root(lo, lo, n);
    mpz_set(hi, lo);
    if (!exact) mpz_add_ui(hi, hi, 1);
}

/* Newton em ponto fixo + conferência por sinal. [lo, hi] = [m, m+1]. */
/* H − L > 1 (mpz_cmp só devolve o sinal, não a diferença) */
static int wider_than_one(const mpz_t H, const mpz_t L, mpz_t tmp) {
    mpz_sub(tmp, H, L);
    return mpz_cmp_ui(tmp, 1) > 0;
}

static void gen_compute(mpz_t lo, mpz_t hi, unsigned gi, long P) {
    const snam_gen *g = snam__gens[gi];
    const gen_bracket *br = &g_br[gi];
    const int sl = br->slo;
    long p = br->prec;
    mpz_t L, H, x, F, dF, t, m;
    mpz_inits(L, H, x, F, dF, t, m, NULL);
    mpz_set(L, br->lo);
    mpz_set(H, br->hi);
    while (p < P || wider_than_one(H, L, m)) {
        long np = p < P ? (2 * p < P ? 2 * p : P) : p;
        mpz_mul_2exp(L, L, (mp_bitcnt_t)(np - p));
        mpz_mul_2exp(H, H, (mp_bitcnt_t)(np - p));
        p = np;
        /* Newton a partir do meio */
        mpz_add(x, L, H);
        mpz_fdiv_q_2exp(x, x, 1);
        for (int it = 0; it < 3; it++) {
            mpz_set_ui(F, 1);
            mpz_set_ui(dF, g->deg);
            for (int j = (int)g->deg - 1; j >= 0; j--) {
                mpz_mul(F, F, x);
                mpz_mul_2exp(t, g->c[j], (mp_bitcnt_t)(p * ((long)g->deg - j)));
                mpz_add(F, F, t);
                if (j >= 1) {
                    mpz_mul(dF, dF, x);
                    mpz_mul_2exp(t, g->c[j], (mp_bitcnt_t)(p * ((long)g->deg - j)));
                    mpz_mul_ui(t, t, (unsigned long)j);
                    mpz_add(dF, dF, t);
                }
            }
            if (!mpz_sgn(dF)) break;
            mpz_tdiv_q(t, F, dF);
            mpz_sub(x, x, t);
            if (mpz_cmpabs_ui(t, 1) <= 0) break;
        }
        if (mpz_cmp(x, L) < 0 || mpz_cmp(x, H) >= 0) mpz_set(x, L);
        /* estreita [L, H] em volta de x, mantendo sinais opostos nas pontas */
        if (gen_sign_at(g, x, p) == sl) mpz_set(L, x); else mpz_set(H, x);
        mpz_set_ui(t, 1);
        for (;;) {   /* galope a partir de x até cercar a raiz com largura 1 */
            if (!wider_than_one(H, L, m)) break;
            if (mpz_cmp(L, x) == 0) {
                mpz_add(m, L, t);
                if (mpz_cmp(m, H) >= 0) break;
                if (gen_sign_at(g, m, p) == sl) { mpz_set(L, m); mpz_set(x, m); mpz_mul_2exp(t, t, 1); }
                else { mpz_set(H, m); break; }
            } else {
                mpz_sub(m, H, t);
                if (mpz_cmp(m, L) <= 0) break;
                if (gen_sign_at(g, m, p) != sl) { mpz_set(H, m); mpz_set(x, m); mpz_mul_2exp(t, t, 1); }
                else { mpz_set(L, m); break; }
            }
        }
        while (wider_than_one(H, L, m)) {   /* bisseção do que sobrou */
            mpz_add(m, L, H);
            mpz_fdiv_q_2exp(m, m, 1);
            if (gen_sign_at(g, m, p) == sl) mpz_set(L, m); else mpz_set(H, m);
        }
        if (p >= P) break;
    }
    if (p > P) { mpz_fdiv_q_2exp(L, L, (mp_bitcnt_t)(p - P)); mpz_cdiv_q_2exp(H, H, (mp_bitcnt_t)(p - P)); }
    mpz_set(lo, L);
    mpz_set(hi, H);
    mpz_clears(L, H, x, F, dF, t, m, NULL);
}

static void base_bounds(mpz_t lo, mpz_t hi, int kind, unsigned a, unsigned b, long P) {
    cache_setup();
    for (int i = 0; i < CACHE_N; i++) {
        centry *e = &cache[i];
        if (e->kind != kind || e->a != a || e->b != b || e->prec < P) continue;
        mpz_fdiv_q_2exp(lo, e->lo, (mp_bitcnt_t)(e->prec - P));
        mpz_cdiv_q_2exp(hi, e->hi, (mp_bitcnt_t)(e->prec - P));
        return;
    }
    /* calcula numa precisão redonda, para reaproveitar */
    long Pc = 256;
    while (Pc < P) Pc *= 2;
    centry *e = NULL;
    for (int i = 0; i < CACHE_N && !e; i++)
        if (cache[i].kind == kind && cache[i].a == a && cache[i].b == b) e = &cache[i];
    if (!e) { e = &cache[cache_next]; cache_next = (cache_next + 1) % CACHE_N; }
    switch (kind) {
    case K_ROOT: root_compute(e->lo, e->hi, a, b >> 8, b & 0xFF, Pc); break;
    case K_GEN: gen_compute(e->lo, e->hi, a, Pc); break;
    default:
        if (a == TR_PI) const_pi(e->lo, e->hi, Pc);
        else if (a == TR_E) const_e(e->lo, e->hi, Pc);
        else const_ln2(e->lo, e->hi, Pc);
        break;
    }
    e->kind = kind; e->a = a; e->b = b; e->prec = Pc;
    mpz_fdiv_q_2exp(lo, e->lo, (mp_bitcnt_t)(Pc - P));
    mpz_cdiv_q_2exp(hi, e->hi, (mp_bitcnt_t)(Pc - P));
}

void snam__gen_bounds(mpz_t lo, mpz_t hi, unsigned g, long prec) { base_bounds(lo, hi, K_GEN, g, 0, prec); }

/* ======================= valor de um eixo ======================= */

static double log2_gen(unsigned g) {
    return log2(mpz_get_d(g_br[g].lo) * 0x1p-64 + 0x1p-80);
}
static const double LOG2_TR[TR_COUNT] = {1.6514961294723187, 1.4426950408889634, -0.5287663729448977, 0};

/* log2 aproximado do valor do eixo */
static double axis_log2(const snam_key *k) {
    double s = 0;
    for (int f = 0; f < FAC_MAX; f++) {
        uint32_t v = fac_get(k->a, f);
        if (!v) break;
        if (fac_type(v) == 0) s += fac_exp(v) / 60.0 * log2((double)fac_val(v));
        else s += fac_exp(v) * log2_gen(fac_val(v));
    }
    for (int j = 0; j < TR_COUNT; j++) s += tr_get(k->t, j) * LOG2_TR[j];
    return s;
}

/* [lo, hi] ← [lo, hi] · [fl, fh] em ponto fixo de G bits (todos positivos) */
static void imul(mpz_t lo, mpz_t hi, const mpz_t fl, const mpz_t fh, long G) {
    mpz_mul(lo, lo, fl);
    mpz_fdiv_q_2exp(lo, lo, (mp_bitcnt_t)G);
    mpz_mul(hi, hi, fh);
    mpz_cdiv_q_2exp(hi, hi, (mp_bitcnt_t)G);
}

/* base^k (k ≥ 1) por quadrados, em ponto fixo de G bits */
static void ipow(mpz_t lo, mpz_t hi, const mpz_t bl, const mpz_t bh, unsigned long k, long G) {
    mpz_t sl, sh;
    mpz_init_set(sl, bl);
    mpz_init_set(sh, bh);
    mpz_set_ui(lo, 1); mpz_mul_2exp(lo, lo, (mp_bitcnt_t)G);
    mpz_set(hi, lo);
    while (k) {
        if (k & 1) imul(lo, hi, sl, sh, G);
        k >>= 1;
        if (k) { mpz_t a, b; mpz_init_set(a, sl); mpz_init_set(b, sh); imul(sl, sh, a, b, G); mpz_clears(a, b, NULL); }
    }
    mpz_clears(sl, sh, NULL);
}

void snam__axis_bounds(mpz_t lo, mpz_t hi, const snam_key *k, long P) {
    if (key_is_one(k)) {
        mpz_set_ui(lo, 1);
        mpz_mul_2exp(lo, lo, (mp_bitcnt_t)P);
        mpz_set(hi, lo);
        return;
    }
    /* bits de guarda: cada fator grande amplia o erro absoluto, cada
     * recíproco de fator pequeno também */
    double mag = 0;
    int nf = 0;
    long kmax = 1;
    for (int f = 0; f < FAC_MAX; f++) {
        uint32_t v = fac_get(k->a, f);
        if (!v) break;
        nf++;
        double l = fac_type(v) == 0 ? fac_exp(v) / 60.0 * log2((double)fac_val(v)) : fac_exp(v) * log2_gen(fac_val(v));
        mag += fabs(l);
        if ((long)fac_exp(v) > kmax) kmax = fac_exp(v);
    }
    for (int j = 0; j < TR_COUNT; j++) {
        int e = tr_get(k->t, j);
        if (!e) continue;
        nf++;
        mag += 2 * fabs(e * LOG2_TR[j]);
        if (labs((long)e) > kmax) kmax = labs((long)e);
    }
    long kb = 0;
    while (kmax) { kb++; kmax >>= 1; }
    const long G = P + 32 + 4 * nf + 2 * kb + (long)ceil(2 * mag);
    mpz_t fl, fh, bl, bh, t;
    mpz_inits(fl, fh, bl, bh, t, NULL);
    mpz_set_ui(lo, 1); mpz_mul_2exp(lo, lo, (mp_bitcnt_t)G);
    mpz_set(hi, lo);
    for (int f = 0; f < FAC_MAX; f++) {
        uint32_t v = fac_get(k->a, f);
        if (!v) break;
        unsigned e = fac_exp(v), val = fac_val(v);
        if (fac_type(v) == 0) {
            unsigned g = (unsigned)gcd_u64(e, ROOT_UNIT);
            base_bounds(fl, fh, K_ROOT, val, ((e / g) << 8) | (ROOT_UNIT / g), G);
        } else {
            base_bounds(bl, bh, K_GEN, val, 0, G);
            ipow(fl, fh, bl, bh, e, G);
        }
        imul(lo, hi, fl, fh, G);
    }
    for (int j = 0; j < TR_COUNT; j++) {
        int e = tr_get(k->t, j);
        if (!e) continue;
        base_bounds(bl, bh, K_TRANS, (unsigned)j, 0, G);
        ipow(fl, fh, bl, bh, (unsigned long)labs((long)e), G);
        if (e < 0) {
            /* 1/[fl, fh] = [2^2G/fh, 2^2G/fl] */
            mpz_set_ui(t, 1);
            mpz_mul_2exp(t, t, (mp_bitcnt_t)(2 * G));
            if (!mpz_sgn(fl)) mpz_set_ui(fl, 1);   /* cota frouxa, mas válida */
            mpz_fdiv_q(bl, t, fh);
            mpz_cdiv_q(bh, t, fl);
            mpz_swap(fl, bl);
            mpz_swap(fh, bh);
        }
        imul(lo, hi, fl, fh, G);
    }
    mpz_fdiv_q_2exp(lo, lo, (mp_bitcnt_t)(G - P));
    mpz_cdiv_q_2exp(hi, hi, (mp_bitcnt_t)(G - P));
    mpz_clears(fl, fh, bl, bh, t, NULL);
}

long snam__axis_conj_bits(const snam_key *k) {
    double b = 0;
    for (int f = 0; f < FAC_MAX; f++) {
        uint32_t v = fac_get(k->a, f);
        if (!v) break;
        if (fac_type(v) == 0) b += fac_exp(v) / 60.0 * log2((double)fac_val(v));
        else b += (double)fac_exp(v) * snam__gens[fac_val(v)]->bound_bits;
    }
    return (long)ceil(b) + 1;
}

/* ======================= double-double por eixo ======================= */

static uint64_t key_hash(const snam_key *k) {
    uint64_t h = (uint64_t)k->a ^ ((uint64_t)(k->a >> 64) * 0x9E3779B97F4A7C15ull) ^ (k->t * 0xC2B2AE3D27D4EB4Full);
    h ^= h >> 29;
    h *= 0xBF58476D1CE4E5B9ull;
    return h ^ (h >> 32);
}

int snam__axis_dd(double *hi, double *lo, const snam_key *k) {
    if (key_is_one(k)) { *hi = 1.0; *lo = 0.0; return 1; }
    if (!dd_tab) {
        dd_tab = calloc(DD_N, sizeof *dd_tab);
        if (!dd_tab) return 0;
    }
    ddentry *e = &dd_tab[key_hash(k) & (DD_N - 1)];
    if (e->ok && key_eq(&e->k, k)) { *hi = e->h; *lo = e->l; return e->ok > 0; }
    const double l2 = axis_log2(k);
    int ok = 1;
    double h = 0, l = 0;
    if (!(l2 > -800 && l2 < 800)) ok = -1;
    else {
        const long P = 150 - (long)floor(l2);
        mpz_t a, b, t;
        mpz_inits(a, b, t, NULL);
        snam__axis_bounds(a, b, k, P);
        /* valor ∈ [a, b]·2^-P; a tem ~150 bits */
        double hm = mpz_get_d(a);            /* trunca para 53 bits: exato */
        mpz_set_d(t, hm);
        mpz_sub(t, a, t);
        double lm = mpz_get_d(t);
        h = ldexp(hm, (int)-P);
        l = ldexp(lm, (int)-P);
        mpz_sub(t, b, a);
        if (mpz_sizeinbase(a, 2) < 140 || mpz_cmp_ui(t, 4) > 0) ok = -1;
        mpz_clears(a, b, t, NULL);
    }
    e->k = *k;
    e->h = h;
    e->l = l;
    e->ok = ok;
    *hi = h;
    *lo = l;
    return ok > 0;
}
