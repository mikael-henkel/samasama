/*
 * SNAM — o número como ponto: coordenadas inteiras sobre eixos simbólicos,
 * com um denominador comum. Cada operação tem um caminho em 64 bits (contas
 * em __int128) e cai para GMP quando algo estoura.
 */
#include "core.h"

#include <ctype.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>

int snam__force_big = 0;
void snam_debug_force_big(int on) { snam__force_big = on != 0; }

snam_limits snam__limits = {65536, 1u << 20};
void snam_set_limits(snam_limits lim) { snam__limits = lim; }
snam_limits snam_get_limits(void) { return snam__limits; }

const char *snam_status_str(snam_status s) {
    switch (s) {
    case SNAM_OK: return "ok";
    case SNAM_EDIVZERO: return "divisão por zero";
    case SNAM_ENOTREPR: return "resultado fora da forma canônica";
    case SNAM_ERANGE: return "valor fora da faixa";
    case SNAM_EPREC: return "arredondamento não decidido";
    case SNAM_EPARSE: return "texto inválido";
    case SNAM_ENOMEM: return "sem memória";
    case SNAM_EINVAL: return "argumento inválido";
    case SNAM_ELIMIT: return "limite de termos ou de bits excedido";
    }
    return "status desconhecido";
}

int snam_mono_cmp(const snam_mono *a, const snam_mono *b) {
    if (a->pi != b->pi) return a->pi < b->pi ? -1 : 1;
    if (a->e != b->e) return a->e < b->e ? -1 : 1;
    if (a->r2 != b->r2) return a->r2 < b->r2 ? -1 : 1;
    if (a->r3 != b->r3) return a->r3 < b->r3 ? -1 : 1;
    return 0;
}

/* ================= armazenamento ================= */

void snam_num_init(snam_num *x) {
    memset(x, 0, sizeof *x);
    x->den = 1;
}

void snam_num_set_zero(snam_num *x) {
    x->n = 0;
    x->big = 0;
    x->den = 1;
}

void snam_num_clear(snam_num *x) {
    free(x->k);
    for (uint32_t i = 0; i < x->zcap; i++) mpz_clear(x->z[i]);
    free(x->z);
    snam_num_init(x);
}

void snam_num_swap(snam_num *a, snam_num *b) { snam_num t = *a; *a = *b; *b = t; }

/* k[] e c[] moram num só bloco: cap chaves e depois cap coordenadas. */
snam_status snam__reserve(snam_num *x, uint32_t n) {
    if (n <= x->cap) return SNAM_OK;
    uint32_t cap = x->cap ? x->cap : 4;
    while (cap < n) {
        if (cap > UINT32_MAX / 2) return SNAM_ELIMIT;
        cap *= 2;
    }
    char *blk = malloc((size_t)cap * (sizeof(snam_key) + sizeof(int64_t)));
    if (!blk) return SNAM_ENOMEM;
    snam_key *k = (snam_key *)blk;
    int64_t *c = (int64_t *)(blk + (size_t)cap * sizeof(snam_key));
    if (x->n) {
        memcpy(k, x->k, x->n * sizeof *k);
        if (!x->big) memcpy(c, x->c, x->n * sizeof *c);
    }
    free(x->k);
    x->k = k;
    x->c = c;
    x->cap = cap;
    return SNAM_OK;
}

snam_status snam__zreserve(snam_num *x, uint32_t n) {
    if (n + 1 <= x->zcap) return SNAM_OK;
    uint32_t cap = x->zcap ? x->zcap : 4;
    while (cap < n + 1) cap *= 2;
    mpz_t *z = realloc(x->z, cap * sizeof *z);
    if (!z) return SNAM_ENOMEM;
    for (uint32_t i = x->zcap; i < cap; i++) mpz_init(z[i]);
    x->z = z;
    x->zcap = cap;
    return SNAM_OK;
}

snam_status snam__to_big(snam_num *x) {
    if (x->big) return SNAM_OK;
    snam_status s = snam__zreserve(x, x->n);
    if (s) return s;
    z_set_i64(x->z[0], x->den);
    for (uint32_t i = 0; i < x->n; i++) z_set_i64(x->z[i + 1], x->c[i]);
    x->big = 1;
    return SNAM_OK;
}

void snam__try_small(snam_num *x) {
    if (!x->big || snam__force_big) return;
    for (uint32_t i = 0; i <= x->n; i++)
        if (!z_fits63(x->z[i])) return;
    x->den = z_get_i64(x->z[0]);
    for (uint32_t i = 0; i < x->n; i++) x->c[i] = z_get_i64(x->z[i + 1]);
    x->big = 0;
}

void snam__get_coef(mpz_t out, const snam_num *x, uint32_t i) {
    if (x->big) mpz_set(out, x->z[i + 1]);
    else z_set_i64(out, x->c[i]);
}

void snam__get_den(mpz_t out, const snam_num *x) {
    if (x->big) mpz_set(out, x->z[0]);
    else z_set_i64(out, x->den);
}

snam_status snam__check_limits(const snam_num *x) {
    if (snam__limits.max_terms && x->n > snam__limits.max_terms) return SNAM_ELIMIT;
    if (x->big && snam__limits.max_coef_bits) {
        for (uint32_t i = 0; i <= x->n; i++)
            if (mpz_size(x->z[i]) * GMP_NUMB_BITS > snam__limits.max_coef_bits &&
                mpz_sizeinbase(x->z[i], 2) > snam__limits.max_coef_bits) return SNAM_ELIMIT;
    }
    return SNAM_OK;
}

snam_status snam_num_copy(snam_num *dst, const snam_num *src) {
    if (dst == src) return SNAM_OK;
    if (src->n == 0) { snam_num_set_zero(dst); return SNAM_OK; }
    snam_status s = snam__reserve(dst, src->n);
    if (s) return s;
    memcpy(dst->k, src->k, src->n * sizeof *dst->k);
    if (!src->big) {
        memcpy(dst->c, src->c, src->n * sizeof *dst->c);
        dst->den = src->den;
        dst->big = 0;
    } else {
        s = snam__zreserve(dst, src->n);
        if (s) return s;
        for (uint32_t i = 0; i <= src->n; i++) mpz_set(dst->z[i], src->z[i]);
        dst->big = 1;
    }
    dst->n = src->n;
    return SNAM_OK;
}

/* ================= construção ================= */

snam_status snam__set_term_si(snam_num *x, int64_t c, uint64_t d, snam_key k) {
    if (c == 0) { snam_num_set_zero(x); return SNAM_OK; }
    uint64_t ac = u64_abs(c);
    uint64_t g = gcd_u64(ac, d);
    ac /= g;
    d /= g;
    if (ac > (uint64_t)INT64_MAX || d > (uint64_t)INT64_MAX || snam__force_big) {
        mpz_t zc, zd;
        mpz_init(zc); mpz_init(zd);
        z_set_u64(zc, ac);
        if (c < 0) mpz_neg(zc, zc);
        z_set_u64(zd, d);
        snam_status s = snam__set_term_z(x, zc, zd, k);
        mpz_clear(zc); mpz_clear(zd);
        return s;
    }
    snam_status s = snam__reserve(x, 1);
    if (s) return s;
    x->k[0] = k;
    x->c[0] = c < 0 ? -(int64_t)ac : (int64_t)ac;
    x->den = (int64_t)d;
    x->big = 0;
    x->n = 1;
    return SNAM_OK;
}

snam_status snam__set_term_z(snam_num *x, const mpz_t c, const mpz_t d, snam_key k) {
    if (mpz_sgn(d) == 0) return SNAM_EDIVZERO;
    if (mpz_sgn(c) == 0) { snam_num_set_zero(x); return SNAM_OK; }
    snam_status s = snam__reserve(x, 1);
    if (!s) s = snam__zreserve(x, 1);
    if (s) return s;
    mpz_t g;
    mpz_init(g);
    mpz_gcd(g, c, d);
    if (mpz_sgn(d) < 0) mpz_neg(g, g);
    mpz_divexact(x->z[1], c, g);
    mpz_divexact(x->z[0], d, g);
    mpz_clear(g);
    x->k[0] = k;
    x->big = 1;
    x->n = 1;
    snam__try_small(x);
    return snam__check_limits(x);
}

snam_status snam_num_set_q(snam_num *x, long num, unsigned long den) {
    if (den == 0) return SNAM_EDIVZERO;
    if (num == LONG_MIN) {
        mpz_t c, d;
        mpz_init_set_si(c, num);
        mpz_init_set_ui(d, den);
        snam_status s = snam__set_term_z(x, c, d, key_one());
        mpz_clear(c); mpz_clear(d);
        return s;
    }
    return snam__set_term_si(x, num, den, key_one());
}

snam_status snam_num_set_si(snam_num *x, long v) { return snam_num_set_q(x, v, 1); }

snam_status snam_num_set_mpq(snam_num *x, const mpq_t q) {
    return snam__set_term_z(x, mpq_numref(q), mpq_denref(q), key_one());
}

static snam_key key_prime(unsigned p, unsigned e) {
    snam_key k = key_one();
    k.a = fac_put(0, 0, fac_make(0, p, e));
    return k;
}

snam_status snam_num_set_sqrt2(snam_num *x) { return snam__set_term_si(x, 1, 1, key_prime(2, 30)); }
snam_status snam_num_set_sqrt3(snam_num *x) { return snam__set_term_si(x, 1, 1, key_prime(3, 30)); }

static snam_status set_trans(snam_num *x, int j) {
    snam_key k = key_one();
    k.t = tr_set(T_ZERO, j, 1);
    return snam__set_term_si(x, 1, 1, k);
}
snam_status snam_num_set_pi(snam_num *x) { return set_trans(x, TR_PI); }
snam_status snam_num_set_e(snam_num *x) { return set_trans(x, TR_E); }
snam_status snam_num_set_ln2(snam_num *x) { return set_trans(x, TR_LN2); }

snam_status snam_num_set_term(snam_num *x, const mpq_t c, snam_mono m) {
    if (m.r2 > 1 || m.r3 > 1) return SNAM_EINVAL;
    snam_key k = key_one();
    int nf = 0;
    if (m.r2) k.a = fac_put(k.a, nf++, fac_make(0, 2, 30));
    if (m.r3) k.a = fac_put(k.a, nf++, fac_make(0, 3, 30));
    k.t = tr_set(tr_set(T_ZERO, TR_PI, m.pi), TR_E, m.e);
    return snam__set_term_z(x, mpq_numref(c), mpq_denref(c), k);
}

snam_status snam_num_set_sym(snam_num *x, snam_sym s) {
    if (s >= snam__ngens) return SNAM_EINVAL;
    snam_key k = key_one();
    k.a = fac_put(0, 0, fac_make(1, s, 1));
    return snam__set_term_si(x, 1, 1, k);
}

/*
 * a^(1/n) com a = N/M: = (N·M^(n-1))^(1/n) / M. O inteiro K = N·M^(n-1) é
 * fatorado por divisão até 65536; cada primo p^v vira p^(v div n) na
 * coordenada e p^((v mod n)/n) no eixo. O que sobra precisa ser potência
 * n-ésima perfeita.
 */
snam_status snam_num_set_root(snam_num *x, const mpq_t a, unsigned n) {
    if (n == 0 || ROOT_UNIT % n) return SNAM_EINVAL;
    int neg = mpq_sgn(a) < 0;
    if (neg && n % 2 == 0) return SNAM_EINVAL;
    if (mpq_sgn(a) == 0) { snam_num_set_zero(x); return SNAM_OK; }
    mpz_t K, C, t, M;
    mpz_inits(K, C, t, M, NULL);
    mpz_set(M, mpq_denref(a));
    mpz_pow_ui(K, M, n - 1);
    mpz_mul(K, K, mpq_numref(a));
    mpz_abs(K, K);
    mpz_set_ui(C, 1);
    snam_key k = key_one();
    int nf = 0;
    snam_status s = SNAM_OK;
    for (unsigned long p = 2; p < PRIME_LIMIT && mpz_cmp_ui(K, 1) > 0; p += (p == 2 ? 1 : 2)) {
        if (!mpz_divisible_ui_p(K, p)) continue;
        unsigned long v = 0;
        while (mpz_divisible_ui_p(K, p)) { mpz_divexact_ui(K, K, p); v++; }
        mpz_ui_pow_ui(t, p, v / n);
        mpz_mul(C, C, t);
        unsigned r = (unsigned)(v % n);
        if (r) {
            if (nf == FAC_MAX) { s = SNAM_ERANGE; break; }
            k.a = fac_put(k.a, nf++, fac_make(0, (unsigned)p, r * (ROOT_UNIT / n)));
        }
    }
    if (!s && mpz_cmp_ui(K, 1) > 0) {
        if (mpz_root(t, K, n)) mpz_mul(C, C, t);
        else s = SNAM_ERANGE;   /* primo ≥ 65536 sob a raiz */
    }
    if (!s) {
        if (neg) mpz_neg(C, C);
        s = snam__set_term_z(x, C, M, k);
    }
    mpz_clears(K, C, t, M, NULL);
    return s;
}

snam_status snam_num_set_root_q(snam_num *x, long num, unsigned long den, unsigned n) {
    if (den == 0) return SNAM_EDIVZERO;
    mpq_t q;
    mpq_init(q);
    mpz_set_si(mpq_numref(q), num);
    mpz_set_ui(mpq_denref(q), den);
    mpq_canonicalize(q);
    snam_status s = snam_num_set_root(x, q, n);
    mpq_clear(q);
    return s;
}

/* Aceita  [-+]D+[.D*]  ou  [-+]D+/D+ . */
snam_status snam_num_set_str(snam_num *x, const char *s) {
    if (!s) return SNAM_EINVAL;
    while (isspace((unsigned char)*s)) s++;
    size_t len = strlen(s);
    while (len && isspace((unsigned char)s[len - 1])) len--;
    if (!len) return SNAM_EPARSE;

    char *buf = malloc(len + 2);
    if (!buf) return SNAM_ENOMEM;
    size_t k = 0, i = 0, frac = 0;
    int dot = 0, slash = 0, digits = 0, digits_after_slash = 0;
    if (s[i] == '+' || s[i] == '-') { if (s[i] == '-') buf[k++] = '-'; i++; }
    for (; i < len; i++) {
        char ch = s[i];
        if (isdigit((unsigned char)ch)) {
            buf[k++] = ch;
            digits++;
            if (dot) frac++;
            if (slash) digits_after_slash++;
        } else if (ch == '.' && !dot && !slash) {
            dot = 1;
        } else if (ch == '/' && !dot && !slash && digits) {
            slash = 1;
            buf[k++] = '/';
        } else {
            free(buf);
            return SNAM_EPARSE;
        }
    }
    buf[k] = 0;
    if (!digits || (slash && !digits_after_slash)) { free(buf); return SNAM_EPARSE; }

    mpq_t q;
    mpq_init(q);
    snam_status st = SNAM_OK;
    if (mpq_set_str(q, buf, 10) != 0) st = SNAM_EPARSE;
    else if (slash && mpz_sgn(mpq_denref(q)) == 0) st = SNAM_EDIVZERO;
    else {
        if (dot && frac) {
            mpz_t p;
            mpz_init(p);
            mpz_ui_pow_ui(p, 10, frac);
            mpz_mul(mpq_denref(q), mpq_denref(q), p);
            mpz_clear(p);
        }
        mpq_canonicalize(q);
        st = snam_num_set_mpq(x, q);
    }
    mpq_clear(q);
    free(buf);
    return st;
}

/* ================= produto de eixos ================= */

typedef struct { unsigned id, exp; } fac_t;

static int fac_decode(fac_t *f, u128 a) {
    int n = 0;
    for (int i = 0; i < FAC_MAX; i++) {
        uint32_t v = fac_get(a, i);
        if (!v) break;
        f[n].id = fac_id(v);
        f[n].exp = fac_exp(v);
        n++;
    }
    return n;
}


static u128 fac_encode(const fac_t *f, int n) {
    u128 a = 0;
    for (int i = 0; i < n; i++) a = fac_put(a, i, (f[i].id << 6) | f[i].exp);
    return a;
}

typedef struct { fac_t f[2 * FAC_MAX]; int n; } exp_item;

int snam__key_mul_expand(snam_key *keys, mpz_t *mults, int cap, const snam_key *x, const snam_key *y) {
    uint64_t t;
    if (!trans_mul(&t, x->t, y->t)) return -SNAM_ERANGE;
    if (cap < 1) return -SNAM_ELIMIT;
    fac_t fx[FAC_MAX], fy[FAC_MAX], f[2 * FAC_MAX];
    int nx = fac_decode(fx, x->a), ny = fac_decode(fy, y->a), n = 0, i = 0, j = 0;
    while (i < nx || j < ny) {
        if (j == ny || (i < nx && fx[i].id < fy[j].id)) f[n++] = fx[i++];
        else if (i == nx || fy[j].id < fx[i].id) f[n++] = fy[j++];
        else { f[n] = fx[i++]; f[n++].exp += fy[j++].exp; }
    }
    /* base: primos reduzidos e geradores que cabem no grau */
    mpz_set_ui(mults[0], 1);
    exp_item first;
    first.n = 0;
    unsigned pend_g[2 * FAC_MAX], pend_e[2 * FAC_MAX];
    int np = 0;
    for (int q = 0; q < n; q++) {
        unsigned type = f[q].id >> 16, val = f[q].id & 0xFFFF, e = f[q].exp;
        if (type == 0) {
            if (e >= ROOT_UNIT) { e -= ROOT_UNIT; mpz_mul_ui(mults[0], mults[0], val); }
            if (e) { first.f[first.n].id = f[q].id; first.f[first.n++].exp = e; }
        } else if (e >= snam__gens[val]->deg) {
            pend_g[np] = val;
            pend_e[np++] = e;
        } else {
            first.f[first.n++] = f[q];
        }
    }
    exp_item *it = malloc((size_t)cap * sizeof *it);
    if (!it) return -SNAM_ENOMEM;
    it[0] = first;
    int cnt = 1;
    /* cada gerador acima do grau é reescrito pela própria equação */
    for (int p = 0; p < np && cnt > 0; p++) {
        const snam_gen *g = snam__gens[pend_g[p]];
        const unsigned row = pend_e[p] - g->deg;
        int nz = 0;
        for (unsigned d = 0; d < g->deg; d++) nz += mpz_sgn(g->red[row][d]) != 0;
        if ((long)cnt * nz > cap) { free(it); return -SNAM_ELIMIT; }
        exp_item *nit = malloc((size_t)cap * sizeof *nit);
        mpz_t *nm = malloc((size_t)(cnt * nz + 1) * sizeof *nm);
        if (!nit || !nm) { free(it); free(nit); free(nm); return -SNAM_ENOMEM; }
        int w = 0;
        const unsigned id = (1u << 16) | pend_g[p];
        for (int c = 0; c < cnt; c++) {
            for (unsigned d = 0; d < g->deg; d++) {
                if (!mpz_sgn(g->red[row][d])) continue;
                nit[w] = it[c];
                if (d) {
                    int pos = 0;
                    while (pos < nit[w].n && nit[w].f[pos].id < id) pos++;
                    memmove(&nit[w].f[pos + 1], &nit[w].f[pos], (size_t)(nit[w].n - pos) * sizeof(fac_t));
                    nit[w].f[pos].id = id;
                    nit[w].f[pos].exp = d;
                    nit[w].n++;
                }
                mpz_init(nm[w]);
                mpz_mul(nm[w], mults[c], g->red[row][d]);
                w++;
            }
        }
        for (int c = 0; c < w; c++) { mpz_set(mults[c], nm[c]); mpz_clear(nm[c]); }
        free(nm);
        free(it);
        it = nit;
        cnt = w;
    }
    for (int c = 0; c < cnt; c++) {
        if (it[c].n > FAC_MAX) { free(it); return -SNAM_ERANGE; }
        keys[c].t = t;
        keys[c].a = fac_encode(it[c].f, it[c].n);
    }
    free(it);
    return cnt;
}

/* ================= resultado: escrita e normalização ================= */

/* Escreve termos (chave, valor i128) com denominador D (u128) em dst,
 * normalizando pelo mdc. Valores zero já foram removidos. */
snam_status snam__write_i128(snam_num *dst, const snam_key *k, i128 *v, uint32_t n, u128 D) {
    if (n == 0) { snam_num_set_zero(dst); return SNAM_OK; }
    if (D > 1) {
        u128 g = D;
        for (uint32_t i = 0; i < n && g > 1; i++) g = gcd_u128(g, u128_abs(v[i]));
        if (g > 1) {
            D /= g;
            for (uint32_t i = 0; i < n; i++) v[i] /= (i128)g;
        }
    }
    snam_status s = snam__reserve(dst, n);
    if (s) return s;
    if (k != dst->k) memmove(dst->k, k, n * sizeof *k);
    int fits = !snam__force_big && D <= (u128)INT64_MAX;
    for (uint32_t i = 0; fits && i < n; i++) fits = u128_abs(v[i]) <= (u128)INT64_MAX;
    if (fits) {
        for (uint32_t i = 0; i < n; i++) dst->c[i] = (int64_t)v[i];
        dst->den = (int64_t)D;
        dst->big = 0;
        dst->n = n;
        return snam__check_limits(dst);
    }
    s = snam__zreserve(dst, n);
    if (s) return s;
    z_set_u128(dst->z[0], D);
    for (uint32_t i = 0; i < n; i++) z_set_i128(dst->z[i + 1], v[i]);
    dst->big = 1;
    dst->n = n;
    return snam__check_limits(dst);
}

/* dst->z[1..n] e z[0] já preenchidos: normaliza pelo mdc e rebaixa.
 * Com D = 1 não há mdc a calcular (como o FLINT: só o trabalho necessário). */
snam_status snam__finish_big(snam_num *dst) {
    if (dst->n == 0) { snam_num_set_zero(dst); return SNAM_OK; }
    if (!z_is_one(dst->z[0])) {
        mpz_t g;
        mpz_init_set(g, dst->z[0]);
        for (uint32_t i = 1; i <= dst->n && mpz_cmp_ui(g, 1) != 0; i++) mpz_gcd(g, g, dst->z[i]);
        if (mpz_cmp_ui(g, 1) != 0)
            for (uint32_t i = 0; i <= dst->n; i++) mpz_divexact(dst->z[i], dst->z[i], g);
        mpz_clear(g);
    }
    snam__try_small(dst);
    return snam__check_limits(dst);
}
#define finish_big snam__finish_big

/* ================= rascunho por thread =================
 * Ideia do FLINT: nenhuma conta aloca à toa. Os resultados nascem aqui e
 * trocam de lugar com os mpz do destino (mpz_swap): a memória circula entre
 * o rascunho e os números em vez de ser alocada e liberada a cada conta. */

static _Thread_local struct {
    mpz_t *z;
    snam_key *k;
    uint32_t cap;
    mpz_t t[6];
    int ready;
} scr;

static int scr_reserve(uint32_t n) {
    if (!scr.ready) {
        for (int i = 0; i < 6; i++) mpz_init(scr.t[i]);
        scr.ready = 1;
    }
    if (n <= scr.cap) return 1;
    uint32_t nc = scr.cap ? scr.cap : 16;
    while (nc < n) {
        if (nc > UINT32_MAX / 2) return 0;
        nc *= 2;
    }
    snam_key *nk = realloc(scr.k, nc * sizeof *nk);
    if (!nk) return 0;
    scr.k = nk;
    mpz_t *nz = realloc(scr.z, nc * sizeof *nz);
    if (!nz) return 0;
    scr.z = nz;
    for (uint32_t i = scr.cap; i < nc; i++) mpz_init(scr.z[i]);
    scr.cap = nc;
    return 1;
}

void snam__scratch_free(void) {
    if (scr.ready)
        for (int i = 0; i < 6; i++) mpz_clear(scr.t[i]);
    for (uint32_t i = 0; i < scr.cap; i++) mpz_clear(scr.z[i]);
    free(scr.z);
    free(scr.k);
    memset(&scr, 0, sizeof scr);
}

/* o = c + v, v com sinal */
static inline void mpz_add_si_(mpz_ptr o, mpz_srcptr c, int64_t v) {
    if (v >= 0) mpz_add_ui(o, c, (unsigned long)v);
    else mpz_sub_ui(o, c, (unsigned long)-v);
}

/* coordenada / denominador sem cópia quando já é mpz */
static mpz_srcptr coef_ref(const snam_num *x, uint32_t i, mpz_ptr tmp) {
    if (x->big) return x->z[i + 1];
    mpz_set_si(tmp, (long)x->c[i]);
    return tmp;
}
static mpz_srcptr den_ref(const snam_num *x, mpz_ptr tmp) {
    if (x->big) return x->z[0];
    mpz_set_si(tmp, (long)x->den);
    return tmp;
}

/* ================= soma ================= */

enum { STACK_TERMS = 32 };

/* Mesmas chaves e mesmo D, algum operando grande: soma no próprio lugar
 * (mpz_add aceita r = a), sem rascunho nem troca. 1 = não se aplica. */
static int add_same_big(snam_num *r, const snam_num *a, const snam_num *b, int sign) {
    const uint32_t n = a->n;
    if (b->n != n) return 1;
    for (uint32_t i = 0; i < n; i++)
        if (!key_eq(&a->k[i], &b->k[i])) return 1;
    if (!scr_reserve(1)) return -SNAM_ENOMEM;
    if (mpz_cmp(den_ref(a, scr.t[4]), den_ref(b, scr.t[5])) != 0) return 1;
    /* reservar antes de pegar ponteiros: zreserve pode mover r->z */
    snam_status s = snam__reserve(r, n);
    if (!s) s = snam__zreserve(r, n);
    if (s) return -(int)s;
    if (!((r == a && a->big) || (r == b && b->big))) mpz_set(r->z[0], den_ref(a, scr.t[4]));
    uint32_t w = 0;
    for (uint32_t i = 0; i < n; i++) {
        mpz_ptr o = r->z[i + 1];
        if (!b->big) {
            const int64_t v = b->c[i];
            mpz_srcptr ca = coef_ref(a, i, scr.t[2]);
            if ((v >= 0) == (sign > 0)) mpz_add_ui(o, ca, (unsigned long)(v < 0 ? -v : v));
            else mpz_sub_ui(o, ca, (unsigned long)(v < 0 ? -v : v));
        } else if (!a->big) {
            const int64_t v = a->c[i];
            mpz_srcptr cb = b->z[i + 1];
            if (sign > 0) mpz_add_si_(o, cb, v);
            else { mpz_neg(o, cb); mpz_add_si_(o, o, v); }
        } else if (sign > 0) {
            mpz_add(o, a->z[i + 1], b->z[i + 1]);
        } else {
            mpz_sub(o, a->z[i + 1], b->z[i + 1]);
        }
        if (!mpz_sgn(o)) continue;
        if (w != i) mpz_swap(r->z[w + 1], o);
        r->k[w++] = a->k[i];
    }
    r->n = w;
    r->big = 1;
    return -(int)finish_big(r);
}

/* Lê a e b inteiros antes de escrever r: r pode apelidar a ou b. */
static snam_status add_big(snam_num *r, const snam_num *a, const snam_num *b, int sign) {
    const int same_keys = add_same_big(r, a, b, sign);
    if (same_keys <= 0) return (snam_status)-same_keys;
    if (!scr_reserve(a->n + b->n + 1)) return SNAM_ENOMEM;
    mpz_ptr fa = scr.t[0], fb = scr.t[1], ta = scr.t[2], tb = scr.t[3];
    mpz_srcptr Da = den_ref(a, scr.t[4]), Db = den_ref(b, scr.t[5]);
    mpz_t *out = scr.z;                    /* out[0] = D, out[1..n] coordenadas */
    const int same = mpz_cmp(Da, Db) == 0;
    if (same) {
        mpz_set(out[0], Da);
    } else {
        mpz_lcm(out[0], Da, Db);
        mpz_divexact(fa, out[0], Da);
        mpz_divexact(fb, out[0], Db);
    }
    uint32_t i = 0, j = 0, n = 0;
    while (i < a->n || j < b->n) {
        const int c = i == a->n ? 1 : j == b->n ? -1 : key_cmp(&a->k[i], &b->k[j]);
        mpz_ptr o = out[n + 1];
        if (c <= 0) {
            mpz_srcptr ca = coef_ref(a, i, ta);
            scr.k[n] = a->k[i++];
            if (c == 0) {
                mpz_srcptr cb = coef_ref(b, j++, tb);
                if (same) {
                    if (sign > 0) mpz_add(o, ca, cb);
                    else mpz_sub(o, ca, cb);
                } else {
                    mpz_mul(o, ca, fa);
                    if (sign > 0) mpz_addmul(o, cb, fb);
                    else mpz_submul(o, cb, fb);
                }
            } else if (same) {
                mpz_set(o, ca);
            } else {
                mpz_mul(o, ca, fa);
            }
        } else {
            mpz_srcptr cb = coef_ref(b, j, tb);
            scr.k[n] = b->k[j++];
            if (same) mpz_set(o, cb);
            else mpz_mul(o, cb, fb);
            if (sign < 0) mpz_neg(o, o);
        }
        if (mpz_sgn(o)) n++;
    }
    snam_status s = snam__reserve(r, n);
    if (!s) s = snam__zreserve(r, n);
    if (s) return s;
    memcpy(r->k, scr.k, n * sizeof *r->k);
    for (uint32_t q = 0; q <= n; q++) mpz_swap(r->z[q], out[q]);
    r->n = n;
    r->big = 1;
    return finish_big(r);
}

static snam_status add_small(snam_num *r, const snam_num *a, const snam_num *b, int sign) {
    const uint64_t Da = (uint64_t)a->den, Db = (uint64_t)b->den;
    const uint64_t g = Da == Db ? Da : gcd_u64(Da, Db);
    const i128 fa = (i128)(Db / g), fb = (i128)(Da / g) * sign;
    const u128 L = (u128)Da * (Db / g);
    const uint32_t cap = a->n + b->n;
    snam_key kb[STACK_TERMS];
    i128 vb[STACK_TERMS];
    snam_key *k = kb;
    i128 *v = vb;
    if (cap > STACK_TERMS) {
        k = malloc(cap * sizeof *k);
        v = malloc(cap * sizeof *v);
        if (!k || !v) { free(k); free(v); return SNAM_ENOMEM; }
    }
    uint32_t i = 0, j = 0, n = 0;
    while (i < a->n || j < b->n) {
        int c = i == a->n ? 1 : j == b->n ? -1 : key_cmp(&a->k[i], &b->k[j]);
        i128 val;
        if (c < 0) { k[n] = a->k[i]; val = (i128)a->c[i++] * fa; }
        else if (c > 0) { k[n] = b->k[j]; val = (i128)b->c[j++] * fb; }
        else { k[n] = a->k[i]; val = (i128)a->c[i++] * fa + (i128)b->c[j++] * fb; }
        if (val) v[n++] = val;
    }
    snam_status s = snam__write_i128(r, k, v, n, L);
    if (k != kb) { free(k); free(v); }
    return s;
}

/* Mesmas chaves e mesmo denominador (contas dentro de um mesmo corpo, o caso
 * comum): soma posição a posição em int64, sem mesclar chaves nem passar por
 * 128 bits, como o nf do FLINT. 1 = não se aplica; ≤ 0 = -status. */
static int add_same_small(snam_num *r, const snam_num *a, const snam_num *b, int sign) {
    const uint32_t n = a->n;
    if (b->n != n || a->den != b->den || n > STACK_TERMS) return 1;
    for (uint32_t i = 0; i < n; i++)
        if (!key_eq(&a->k[i], &b->k[i])) return 1;
    int64_t v[STACK_TERMS];
    for (uint32_t i = 0; i < n; i++) {
        const int o = sign > 0 ? __builtin_add_overflow(a->c[i], b->c[i], &v[i])
                               : __builtin_sub_overflow(a->c[i], b->c[i], &v[i]);
        if (o || v[i] == INT64_MIN) return 1;
    }
    uint64_t D = (uint64_t)a->den;
    if (D > 1) {
        uint64_t g = D;
        for (uint32_t i = 0; i < n && g > 1; i++)
            if (v[i]) g = gcd_u64(g, (uint64_t)(v[i] < 0 ? -v[i] : v[i]));
        if (g > 1) {
            D /= g;
            for (uint32_t i = 0; i < n; i++) v[i] /= (int64_t)g;
        }
    }
    /* r pode apelidar a ou b: v já tem tudo, e as chaves vêm de a em ordem */
    snam_status s = snam__reserve(r, n);
    if (s) return -(int)s;
    uint32_t w = 0;
    for (uint32_t i = 0; i < n; i++) {
        if (!v[i]) continue;
        r->k[w] = a->k[i];
        r->c[w++] = v[i];
    }
    if (!w) { snam_num_set_zero(r); return 0; }
    r->n = w;
    r->den = (int64_t)D;
    r->big = 0;
    return -(int)snam__check_limits(r);
}

static snam_status add_scaled(snam_num *dst, const snam_num *a, const snam_num *b, int sign) {
    /* os dois caminhos leem os operandos inteiros antes de escrever dst */
    if (!a->big && !b->big && !snam__force_big) {
        const int q = add_same_small(dst, a, b, sign);
        if (q <= 0) return (snam_status)-q;
        return add_small(dst, a, b, sign);
    }
    return add_big(dst, a, b, sign);
}

snam_status snam_num_add(snam_num *dst, const snam_num *a, const snam_num *b) { return add_scaled(dst, a, b, +1); }
snam_status snam_num_sub(snam_num *dst, const snam_num *a, const snam_num *b) { return add_scaled(dst, a, b, -1); }

snam_status snam_num_neg(snam_num *dst, const snam_num *a) {
    snam_status s = snam_num_copy(dst, a);
    if (s) return s;
    if (dst->big) for (uint32_t i = 1; i <= dst->n; i++) mpz_neg(dst->z[i], dst->z[i]);
    else for (uint32_t i = 0; i < dst->n; i++) dst->c[i] = -dst->c[i];
    return SNAM_OK;
}

/* ================= produto ================= */

typedef struct { snam_key k; i128 v; } acc_t;

static void insertion_sort(acc_t *t, uint32_t lo, uint32_t hi) {
    for (uint32_t i = lo + 1; i < hi; i++) {
        acc_t x = t[i];
        uint32_t j = i;
        while (j > lo && key_cmp(&t[j - 1].k, &x.k) > 0) { t[j] = t[j - 1]; j--; }
        t[j] = x;
    }
}

static void acc_sort(acc_t *t, uint32_t n) {
    if (n <= 24) { insertion_sort(t, 0, n); return; }
    acc_t *buf = malloc(n * sizeof *buf);
    if (!buf) { insertion_sort(t, 0, n); return; }
    const uint32_t run = 16;
    for (uint32_t s = 0; s < n; s += run) insertion_sort(t, s, s + run < n ? s + run : n);
    acc_t *src = t, *dst = buf;
    for (uint32_t w = run; w < n; w *= 2) {
        for (uint32_t s = 0; s < n; s += 2 * w) {
            uint32_t m = s + w < n ? s + w : n, e = s + 2 * w < n ? s + 2 * w : n;
            uint32_t i = s, j = m, o = s;
            while (i < m && j < e) dst[o++] = key_cmp(&src[j].k, &src[i].k) < 0 ? src[j++] : src[i++];
            while (i < m) dst[o++] = src[i++];
            while (j < e) dst[o++] = src[j++];
        }
        acc_t *tt = src; src = dst; dst = tt;
    }
    if (src != t) memcpy(t, src, n * sizeof *t);
    free(buf);
}

/* 0 = ok, 1 = estouro ou gerador (use GMP), <0 = -status */
static int mul_small(snam_num *r, const snam_num *a, const snam_num *b) {
    const uint32_t cap = a->n * b->n;
    acc_t stack[STACK_TERMS];
    acc_t *t = cap <= STACK_TERMS ? stack : malloc(cap * sizeof *t);
    if (!t) return -SNAM_ENOMEM;
    int ret = 0;
    uint32_t n = 0;
    for (uint32_t i = 0; i < a->n && !ret; i++) {
        for (uint32_t j = 0; j < b->n; j++) {
            uint64_t m;
            int ovf;
            int kr = snam__key_mul(&t[n].k, &m, &ovf, &a->k[i], &b->k[j]);
            if (kr) { ret = kr; break; }
            if (ovf) { ret = 1; break; }
            i128 v = (i128)a->c[i] * b->c[j];
            if (m != 1 && __builtin_mul_overflow(v, (i128)m, &v)) { ret = 1; break; }
            t[n++].v = v;
        }
    }
    if (!ret) {
        acc_sort(t, n);
        uint32_t w = 0;
        for (uint32_t i = 0; i < n; i++) {
            if (w && key_eq(&t[w - 1].k, &t[i].k)) {
                if (__builtin_add_overflow(t[w - 1].v, t[i].v, &t[w - 1].v)) { ret = 1; break; }
                continue;
            }
            t[w++] = t[i];
        }
        if (!ret) {
            uint32_t z = 0;
            for (uint32_t i = 0; i < w; i++) if (t[i].v) t[z++] = t[i];
            snam_key kb[STACK_TERMS];
            i128 vb[STACK_TERMS];
            snam_key *k = z <= STACK_TERMS ? kb : malloc(z * sizeof *k);
            i128 *v = z <= STACK_TERMS ? vb : malloc(z * sizeof *v);
            if (!k || !v) ret = -SNAM_ENOMEM;
            else {
                for (uint32_t i = 0; i < z; i++) { k[i] = t[i].k; v[i] = t[i].v; }
                snam_status s = snam__write_i128(r, k, v, z, (u128)(uint64_t)a->den * (uint64_t)b->den);
                if (s) ret = -(int)s;
            }
            if (k != kb) free(k);
            if (v != vb) free(v);
        }
    }
    if (t != stack) free(t);
    return ret;
}

typedef struct { snam_key k; mpz_t v; } bacc_t;

static int bacc_cmp(const void *x, const void *y) {
    return key_cmp(&((const bacc_t *)x)->k, &((const bacc_t *)y)->k);
}

static snam_status mul_big(snam_num *r, const snam_num *a, const snam_num *b) {
    enum { EXP_CAP = 4096 };
    size_t cap = (size_t)a->n * b->n, n = 0;
    bacc_t *t = malloc((cap ? cap : 1) * sizeof *t);
    /* a expansão geral (gerador acima do grau, multiplicador > 64 bits) é
       rara: os buffers dela só nascem quando precisa */
    snam_key *keys = NULL;
    mpz_t *mults = NULL;
    if (!t) return SNAM_ENOMEM;
    mpz_t ca, cb, p;
    mpz_inits(ca, cb, p, NULL);
    snam_status s = SNAM_OK;
    for (uint32_t i = 0; !s && i < a->n; i++) {
        snam__get_coef(ca, a, i);
        for (uint32_t j = 0; !s && j < b->n; j++) {
            snam__get_coef(cb, b, j);
            mpz_mul(p, ca, cb);
            snam_key kk;
            uint64_t mu;
            int ovf;
            const int kr = snam__key_mul(&kk, &mu, &ovf, &a->k[i], &b->k[j]);
            if (kr < 0) { s = (snam_status)-kr; break; }
            if (kr == 0 && !ovf) {   /* caso comum: um eixo vezes um inteiro */
                if (n + 1 > cap) {
                    size_t nc = (n + 1) * 2;
                    bacc_t *nt = realloc(t, nc * sizeof *nt);
                    if (!nt) { s = SNAM_ENOMEM; break; }
                    t = nt;
                    cap = nc;
                }
                t[n].k = kk;
                mpz_init(t[n].v);
                if (mu == 1) mpz_set(t[n].v, p);
                else mpz_mul_ui(t[n].v, p, (unsigned long)mu);
                n++;
                continue;
            }
            if (!mults) {
                keys = malloc(EXP_CAP * sizeof *keys);
                mults = malloc(EXP_CAP * sizeof *mults);
                if (!keys || !mults) { free(keys); free(mults); keys = NULL; mults = NULL; s = SNAM_ENOMEM; break; }
                for (int q = 0; q < EXP_CAP; q++) mpz_init(mults[q]);
            }
            int cnt = snam__key_mul_expand(keys, mults, EXP_CAP, &a->k[i], &b->k[j]);
            if (cnt < 0) { s = (snam_status)-cnt; break; }
            if (n + (size_t)cnt > cap) {
                size_t nc = (n + (size_t)cnt) * 2;
                bacc_t *nt = realloc(t, nc * sizeof *nt);
                if (!nt) { s = SNAM_ENOMEM; break; }
                t = nt;
                cap = nc;
            }
            for (int q = 0; q < cnt; q++) {
                t[n].k = keys[q];
                mpz_init(t[n].v);
                mpz_mul(t[n].v, p, mults[q]);
                n++;
            }
        }
    }
    if (!s) {
        qsort(t, n, sizeof *t, bacc_cmp);
        size_t w = 0;
        for (size_t i = 0; i < n; i++) {
            if (w && key_eq(&t[w - 1].k, &t[i].k)) { mpz_add(t[w - 1].v, t[w - 1].v, t[i].v); continue; }
            if (w != i) { t[w].k = t[i].k; mpz_swap(t[w].v, t[i].v); }
            w++;
        }
        size_t z = 0;
        for (size_t i = 0; i < w; i++) if (mpz_sgn(t[i].v)) z++;
        if (z > UINT32_MAX / 2) s = SNAM_ELIMIT;
        if (!s) s = snam__reserve(r, (uint32_t)z);
        if (!s) s = snam__zreserve(r, (uint32_t)z);
        if (!s) {
            uint32_t o = 0;
            for (size_t i = 0; i < w; i++) {
                if (!mpz_sgn(t[i].v)) continue;
                r->k[o] = t[i].k;
                mpz_swap(r->z[o + 1], t[i].v);
                o++;
            }
            snam__get_den(ca, a);
            snam__get_den(cb, b);
            mpz_mul(r->z[0], ca, cb);
            r->n = o;
            r->big = 1;
            s = finish_big(r);
        }
    }
    for (size_t i = 0; i < n; i++) mpz_clear(t[i].v);
    if (mults) for (int q = 0; q < EXP_CAP; q++) mpz_clear(mults[q]);
    free(t); free(keys); free(mults);
    mpz_clears(ca, cb, p, NULL);
    return s;
}

/* b é um racional c/d: só escala as coordenadas de a */
static snam_status mul_rational_small(snam_num *dst, const snam_num *a, int64_t c, int64_t d) {
    const uint32_t n = a->n;
    i128 vb[STACK_TERMS];
    snam_key kb[STACK_TERMS];
    i128 *v = n <= STACK_TERMS ? vb : malloc(n * sizeof *v);
    snam_key *k = n <= STACK_TERMS ? kb : malloc(n * sizeof *k);
    if (!v || !k) { if (v != vb) free(v); if (k != kb) free(k); return SNAM_ENOMEM; }
    for (uint32_t i = 0; i < n; i++) { v[i] = (i128)a->c[i] * c; k[i] = a->k[i]; }
    snam_status s = snam__write_i128(dst, k, v, n, (u128)(uint64_t)a->den * (uint64_t)d);
    if (v != vb) free(v);
    if (k != kb) free(k);
    return s;
}

/* Q(√p) e múltiplos de uma mesma constante: x = x0 + x1·√p, até dois termos.
 * 0 se x tem outra forma. *kp recebe a chave de √p, se aparecer. */
static int q1_split(const snam_num *x, uint64_t *t, uint32_t *f1, u128 *kp, int64_t v[2]) {
    if (x->n > 2) return 0;
    v[0] = v[1] = 0;
    *t = x->k[0].t;
    for (uint32_t i = 0; i < x->n; i++) {
        const snam_key *k = &x->k[i];
        if (k->t != *t) return 0;
        if (!k->a) { v[0] = x->c[i]; continue; }
        const uint32_t f = fac_get(k->a, 0);
        if (fac_get(k->a, 1) || fac_type(f) || fac_exp(f) != 30) return 0;
        if (*f1 && *f1 != f) return 0;
        *f1 = f;
        *kp = k->a;
        v[1] = x->c[i];
    }
    return 1;
}

/* (a0 + a1√p)(b0 + b1√p) = (a0b0 + p·a1b1) + (a0b1 + a1b0)√p, direto, sem
 * montar base (o qnf do FLINT). 1 = não se aplica ou pode estourar. */
static int mul_q1_small(snam_num *dst, const snam_num *a, const snam_num *b) {
    uint64_t ta, tb, t;
    uint32_t f = 0;
    u128 kp = 0;
    int64_t x[2], y[2];
    if (!q1_split(a, &ta, &f, &kp, x) || !q1_split(b, &tb, &f, &kp, y)) return 1;
    const uint64_t mx = (uint64_t)(x[0] < 0 ? -x[0] : x[0]) | (uint64_t)(x[1] < 0 ? -x[1] : x[1]);
    const uint64_t my = (uint64_t)(y[0] < 0 ? -y[0] : y[0]) | (uint64_t)(y[1] < 0 ? -y[1] : y[1]);
    const int64_t p = f ? (int64_t)fac_val(f) : 0;
    /* |r0| < 2^(bx+by) · (1 + p) ≤ 2^(bx+by+bp+1); |r1| < 2^(bx+by+1) */
    if (bitlen_u128(mx) + bitlen_u128(my) + bitlen_u128((u128)p) + 1 > 126) return 1;
    if (!trans_mul(&t, ta, tb)) return -SNAM_ERANGE;
    i128 v[2];
    snam_key k[2];
    uint32_t n = 0;
    const i128 r0 = (i128)x[0] * y[0] + (i128)p * ((i128)x[1] * y[1]);
    const i128 r1 = (i128)x[0] * y[1] + (i128)x[1] * y[0];
    if (r0) { k[n].a = 0; k[n].t = t; v[n++] = r0; }
    if (r1) { k[n].a = kp; k[n].t = t; v[n++] = r1; }
    const snam_status s = snam__write_i128(dst, k, v, n, (u128)(uint64_t)a->den * (uint64_t)b->den);
    return -(int)s;
}

snam_status snam_num_mul(snam_num *dst, const snam_num *a, const snam_num *b) {
    if (a->n == 0 || b->n == 0) { snam_num_set_zero(dst); return SNAM_OK; }
    if ((uint64_t)a->n * b->n > UINT32_MAX / 4) return SNAM_ELIMIT;
    if (!a->big && !b->big && !snam__force_big) {
        /* os caminhos pequenos leem tudo antes de escrever dst */
        if (b->n == 1 && key_is_one(&b->k[0])) return mul_rational_small(dst, a, b->c[0], b->den);
        if (a->n == 1 && key_is_one(&a->k[0])) return mul_rational_small(dst, b, a->c[0], a->den);
        int ret = mul_q1_small(dst, a, b);
        if (ret <= 0) return (snam_status)-ret;
        if (a->n * b->n >= 2) ret = snam__quad_mul(dst, a, b);
        if (ret == 1) ret = mul_small(dst, a, b);
        if (ret <= 0) return (snam_status)-ret;
    }
    if ((uint64_t)a->n * b->n >= 2) {
        /* só raízes quadradas: vetor denso de mpz, como o nf do FLINT */
        const int q = snam__quad_mul_big(dst, a, b);
        if (q <= 0) return (snam_status)-q;
    }
    snam_num tmp;
    snam_num *r = dst;
    if (dst == a || dst == b) { snam_num_init(&tmp); r = &tmp; }
    snam_status s = mul_big(r, a, b);
    if (r == &tmp) {
        if (!s) snam_num_swap(dst, &tmp);
        snam_num_clear(&tmp);
    }
    return s;
}

snam_status snam_num_div(snam_num *dst, const snam_num *a, const snam_num *b) {
    snam_num ib;
    snam_num_init(&ib);
    snam_status s = snam_num_inv(&ib, b);
    if (!s) s = snam_num_mul(dst, a, &ib);
    snam_num_clear(&ib);
    return s;
}

snam_status snam_num_pow_si(snam_num *dst, const snam_num *a, long k) {
    snam_num base, acc;
    snam_num_init(&base);
    snam_num_init(&acc);
    snam_status s;
    unsigned long e;
    if (k < 0) { s = snam_num_inv(&base, a); e = (unsigned long)(-(k + 1)) + 1; }
    else { s = snam_num_copy(&base, a); e = (unsigned long)k; }
    if (!s) s = snam_num_set_si(&acc, 1);
    while (!s && e) {
        if (e & 1) s = snam_num_mul(&acc, &acc, &base);
        e >>= 1;
        if (!s && e) s = snam_num_mul(&base, &base, &base);
    }
    if (!s) snam_num_swap(dst, &acc);
    snam_num_clear(&base);
    snam_num_clear(&acc);
    return s;
}

/* ================= consultas ================= */

int snam_num_is_zero(const snam_num *x) { return x->n == 0; }

int snam_num_is_rational(const snam_num *x) {
    return x->n == 0 || (x->n == 1 && key_is_one(&x->k[0]));
}

int snam_num_is_algebraic(const snam_num *x) {
    for (uint32_t i = 0; i < x->n; i++) if (x->k[i].t != T_ZERO) return 0;
    return 1;
}

int snam_num_equal(const snam_num *a, const snam_num *b) {
    if (a->n != b->n) return 0;
    for (uint32_t i = 0; i < a->n; i++) if (!key_eq(&a->k[i], &b->k[i])) return 0;
    if (!a->big && !b->big) {
        if (a->den != b->den) return 0;
        for (uint32_t i = 0; i < a->n; i++) if (a->c[i] != b->c[i]) return 0;
        return 1;
    }
    mpz_t x, y;
    mpz_inits(x, y, NULL);
    snam__get_den(x, a);
    snam__get_den(y, b);
    int eq = mpz_cmp(x, y) == 0;
    for (uint32_t i = 0; eq && i < a->n; i++) {
        snam__get_coef(x, a, i);
        snam__get_coef(y, b, i);
        eq = mpz_cmp(x, y) == 0;
    }
    mpz_clears(x, y, NULL);
    return eq;
}

int snam_num_get_mpq(mpq_t q, const snam_num *x) {
    if (!snam_num_is_rational(x)) return 0;
    if (x->n == 0) { mpq_set_ui(q, 0, 1); return 1; }
    snam__get_coef(mpq_numref(q), x, 0);
    snam__get_den(mpq_denref(q), x);
    return 1;
}

size_t snam_num_terms(const snam_num *x) { return x->n; }

void snam_num_term_coef(mpq_t q, const snam_num *x, size_t i) {
    snam__get_coef(mpq_numref(q), x, (uint32_t)i);
    snam__get_den(mpq_denref(q), x);
    mpq_canonicalize(q);
}

void snam_num_coord(mpz_t a, const snam_num *x, size_t i) { snam__get_coef(a, x, (uint32_t)i); }
void snam_num_den(mpz_t d, const snam_num *x) { snam__get_den(d, x); }

/* ================= texto ================= */

typedef struct { char *p; size_t n, cap; int oom; } sbuf;

static void sb_put(sbuf *b, const char *s) {
    size_t l = strlen(s);
    if (b->oom) return;
    if (b->n + l + 1 > b->cap) {
        size_t cap = b->cap ? b->cap : 64;
        while (cap < b->n + l + 1) cap *= 2;
        char *p = realloc(b->p, cap);
        if (!p) { b->oom = 1; return; }
        b->p = p;
        b->cap = cap;
    }
    memcpy(b->p + b->n, s, l + 1);
    b->n += l;
}

static const char *tr_name(int j, int u) {
    switch (j) {
    case TR_PI: return u ? "π" : "pi";
    case TR_E: return "e";
    case TR_LN2: return "ln2";
    default: return "t3";
    }
}

/* Escreve o eixo (sem coeficiente). first_sep vai antes do primeiro fator.
 * Devolve 1 se escreveu algo. */
static int put_axis(sbuf *b, const snam_key *k, int u, const char *first_sep) {
    const char *mul = u ? "·" : "*";
    const char *sep = first_sep;
    char tmp[64];
    int wrote = 0;
    for (int i = 0; i < FAC_MAX; i++) {
        uint32_t f = fac_get(k->a, i);
        if (!f) break;
        sb_put(b, sep);
        sep = mul;
        wrote = 1;
        unsigned v = fac_val(f), e = fac_exp(f);
        if (fac_type(f) == 0) {
            unsigned g = (unsigned)gcd_u64(e, ROOT_UNIT), num = e / g, den = ROOT_UNIT / g;
            if (num == 1 && den == 2) snprintf(tmp, sizeof tmp, u ? "√%u" : "sqrt%u", v);
            else if (u && num == 1 && den == 3) snprintf(tmp, sizeof tmp, "∛%u", v);
            else if (u && num == 1 && den == 4) snprintf(tmp, sizeof tmp, "∜%u", v);
            else snprintf(tmp, sizeof tmp, "%u^(%u/%u)", v, num, den);
        } else {
            const char *nm = v < snam__ngens ? snam__gens[v]->name : "?";
            if (e == 1) snprintf(tmp, sizeof tmp, "%s", nm);
            else snprintf(tmp, sizeof tmp, "%s^%u", nm, e);
        }
        sb_put(b, tmp);
    }
    for (int j = 0; j < TR_COUNT; j++) {
        int e = tr_get(k->t, j);
        if (!e) continue;
        sb_put(b, sep);
        sep = mul;
        wrote = 1;
        sb_put(b, tr_name(j, u));
        if (e != 1) { snprintf(tmp, sizeof tmp, "^%d", e); sb_put(b, tmp); }
    }
    return wrote;
}

static void put_mpz_str(sbuf *b, const mpz_t z) {
    char *s = mpz_get_str(NULL, 10, z);
    sb_put(b, s);
    void (*fr)(void *, size_t);
    mp_get_memory_functions(NULL, NULL, &fr);
    fr(s, strlen(s) + 1);
}

/*
 * Ordem de exibição: a mesma da versão anterior (π, depois e, depois ln 2;
 * na parte algébrica, o expoente do menor primo decide primeiro, ausente
 * antes de presente: 1, √3, √2, √2·√3). A ordem interna é a da chave
 * compacta, mais rápida de comparar; só o texto usa esta.
 */
static int display_cmp(const void *pa, const void *pb) {
    const snam_key *x = *(const snam_key *const *)pa, *y = *(const snam_key *const *)pb;
    if (x->t != y->t) return x->t < y->t ? -1 : 1;
    for (int i = 0, j = 0;;) {
        const uint32_t fx = i < FAC_MAX ? fac_get(x->a, i) : 0, fy = j < FAC_MAX ? fac_get(y->a, j) : 0;
        if (!fx || !fy) return (fx != 0) - (fy != 0);          /* quem ainda tem fator vem depois */
        if (fac_id(fx) != fac_id(fy)) return fac_id(fx) < fac_id(fy) ? 1 : -1;
        if (fac_exp(fx) != fac_exp(fy)) return fac_exp(fx) < fac_exp(fy) ? -1 : 1;
        i++;
        j++;
    }
}

char *snam_num_to_str(const snam_num *x, snam_fmt fmt) {
    const int u = fmt == SNAM_FMT_UTF8;
    const char *mul = u ? "·" : "*";
    sbuf b = {0};
    if (x->n == 0) sb_put(&b, "0");
    const snam_key *ob[64], **ord = x->n <= 64 ? ob : malloc(x->n * sizeof *ord);
    if (!ord) { free(b.p); return NULL; }
    for (uint32_t i = 0; i < x->n; i++) ord[i] = &x->k[i];
    if (x->n > 1) qsort(ord, x->n, sizeof *ord, display_cmp);
    mpz_t num, den, g;
    mpz_inits(num, den, g, NULL);
    for (uint32_t r = 0; r < x->n; r++) {
        const uint32_t i = (uint32_t)(ord[r] - x->k);
        snam__get_coef(num, x, i);
        snam__get_den(den, x);
        mpz_gcd(g, num, den);
        mpz_divexact(num, num, g);
        mpz_divexact(den, den, g);
        int neg = mpz_sgn(num) < 0;
        mpz_abs(num, num);
        if (r == 0) { if (neg) sb_put(&b, "-"); }
        else sb_put(&b, neg ? " - " : " + ");
        const int one = key_is_one(&x->k[i]);
        const int unit = mpz_cmp_ui(num, 1) == 0 && mpz_cmp_ui(den, 1) == 0;
        if (!unit || one) {
            put_mpz_str(&b, num);
            if (mpz_cmp_ui(den, 1) != 0) { sb_put(&b, "/"); put_mpz_str(&b, den); }
            put_axis(&b, &x->k[i], u, mul);
        } else {
            put_axis(&b, &x->k[i], u, "");
        }
    }
    mpz_clears(num, den, g, NULL);
    if (ord != ob) free(ord);
    if (b.oom) { free(b.p); return NULL; }
    return b.p;
}

char *snam_num_axis_str(const snam_num *x, size_t i, snam_fmt fmt) {
    if (i >= x->n) return NULL;
    sbuf b = {0};
    if (!put_axis(&b, &x->k[i], fmt == SNAM_FMT_UTF8, "")) sb_put(&b, "1");
    if (b.oom) { free(b.p); return NULL; }
    return b.p;
}
