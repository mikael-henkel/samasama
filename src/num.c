/* SNAM — aritmética exata em Q(√2, √3)[π^±1, e^±1]. */
#include "snam/num.h"

#include <ctype.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

const char *snam_status_str(snam_status s) {
    switch (s) {
    case SNAM_OK: return "ok";
    case SNAM_EDIVZERO: return "divisão por zero";
    case SNAM_ENOTREPR: return "resultado fora da forma canônica";
    case SNAM_ERANGE: return "expoente fora da faixa";
    case SNAM_EPREC: return "arredondamento não decidido";
    case SNAM_EPARSE: return "texto inválido";
    case SNAM_ENOMEM: return "sem memória";
    case SNAM_EINVAL: return "argumento inválido";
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

static int mono_is_one(snam_mono m) { return !m.r2 && !m.r3 && !m.pi && !m.e; }

/* ---------- armazenamento ---------- */

void snam_num_init(snam_num *x) { x->n = x->cap = 0; x->t = NULL; }

void snam_num_set_zero(snam_num *x) {
    for (size_t i = 0; i < x->n; i++) mpq_clear(x->t[i].c);
    x->n = 0;
}

void snam_num_clear(snam_num *x) {
    snam_num_set_zero(x);
    free(x->t);
    snam_num_init(x);
}

void snam_num_swap(snam_num *a, snam_num *b) { snam_num t = *a; *a = *b; *b = t; }

static snam_status reserve(snam_num *x, size_t n) {
    if (n <= x->cap) return SNAM_OK;
    size_t cap = x->cap ? x->cap : 4;
    while (cap < n) cap *= 2;
    snam_term *t = realloc(x->t, cap * sizeof *t);
    if (!t) return SNAM_ENOMEM;
    x->t = t;
    x->cap = cap;
    return SNAM_OK;
}

/* Acrescenta um termo sem normalizar; o mpq novo fica inicializado em c. */
static snam_status push(snam_num *x, snam_mono m, const mpq_t c) {
    snam_status s = reserve(x, x->n + 1);
    if (s) return s;
    x->t[x->n].m = m;
    mpq_init(x->t[x->n].c);
    mpq_set(x->t[x->n].c, c);
    x->n++;
    return SNAM_OK;
}

static int term_cmp(const void *pa, const void *pb) {
    const snam_term *a = pa, *b = pb;
    return snam_mono_cmp(&a->m, &b->m);
}

/* Restaura a forma canônica: ordena, junta monômios iguais, tira zeros. */
static void normalize(snam_num *x) {
    if (x->n > 1) qsort(x->t, x->n, sizeof *x->t, term_cmp);
    size_t w = 0;
    for (size_t r = 0; r < x->n; r++) {
        if (w > 0 && snam_mono_cmp(&x->t[w - 1].m, &x->t[r].m) == 0) {
            mpq_add(x->t[w - 1].c, x->t[w - 1].c, x->t[r].c);
            mpq_clear(x->t[r].c);
            continue;
        }
        if (w != r) x->t[w] = x->t[r];
        w++;
    }
    x->n = w;
    w = 0;
    for (size_t r = 0; r < x->n; r++) {
        if (mpq_sgn(x->t[r].c) == 0) { mpq_clear(x->t[r].c); continue; }
        if (w != r) x->t[w] = x->t[r];
        w++;
    }
    x->n = w;
}

snam_status snam_num_copy(snam_num *dst, const snam_num *src) {
    if (dst == src) return SNAM_OK;
    snam_num_set_zero(dst);
    snam_status s = reserve(dst, src->n);
    if (s) return s;
    for (size_t i = 0; i < src->n; i++) push(dst, src->t[i].m, src->t[i].c);
    return SNAM_OK;
}

/* ---------- construção ---------- */

snam_status snam_num_set_term(snam_num *x, const mpq_t c, snam_mono m) {
    snam_num_set_zero(x);
    if (m.r2 > 1 || m.r3 > 1) return SNAM_EINVAL;
    if (mpq_sgn(c) == 0) return SNAM_OK;
    return push(x, m, c);
}

snam_status snam_num_set_mpq(snam_num *x, const mpq_t q) {
    return snam_num_set_term(x, q, (snam_mono){0, 0, 0, 0});
}

snam_status snam_num_set_q(snam_num *x, long num, unsigned long den) {
    if (den == 0) return SNAM_EDIVZERO;
    mpq_t q;
    mpq_init(q);
    mpz_set_si(mpq_numref(q), num);
    mpz_set_ui(mpq_denref(q), den);
    mpq_canonicalize(q);
    snam_status s = snam_num_set_mpq(x, q);
    mpq_clear(q);
    return s;
}

snam_status snam_num_set_si(snam_num *x, long v) { return snam_num_set_q(x, v, 1); }

static snam_status set_unit(snam_num *x, snam_mono m) {
    mpq_t one;
    mpq_init(one);
    mpq_set_ui(one, 1, 1);
    snam_status s = snam_num_set_term(x, one, m);
    mpq_clear(one);
    return s;
}
snam_status snam_num_set_sqrt2(snam_num *x) { return set_unit(x, (snam_mono){1, 0, 0, 0}); }
snam_status snam_num_set_sqrt3(snam_num *x) { return set_unit(x, (snam_mono){0, 1, 0, 0}); }
snam_status snam_num_set_pi(snam_num *x) { return set_unit(x, (snam_mono){0, 0, 1, 0}); }
snam_status snam_num_set_e(snam_num *x) { return set_unit(x, (snam_mono){0, 0, 0, 1}); }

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

/* ---------- aritmética ---------- */

static snam_status add_scaled(snam_num *dst, const snam_num *a, const snam_num *b, int sign) {
    snam_num r;
    snam_num_init(&r);
    snam_status s = reserve(&r, a->n + b->n);
    for (size_t i = 0; !s && i < a->n; i++) s = push(&r, a->t[i].m, a->t[i].c);
    for (size_t i = 0; !s && i < b->n; i++) {
        s = push(&r, b->t[i].m, b->t[i].c);
        if (!s && sign < 0) mpq_neg(r.t[r.n - 1].c, r.t[r.n - 1].c);
    }
    if (s) { snam_num_clear(&r); return s; }
    normalize(&r);
    snam_num_swap(dst, &r);
    snam_num_clear(&r);
    return SNAM_OK;
}

snam_status snam_num_add(snam_num *dst, const snam_num *a, const snam_num *b) { return add_scaled(dst, a, b, +1); }
snam_status snam_num_sub(snam_num *dst, const snam_num *a, const snam_num *b) { return add_scaled(dst, a, b, -1); }

snam_status snam_num_neg(snam_num *dst, const snam_num *a) {
    snam_status s = snam_num_copy(dst, a);
    if (s) return s;
    for (size_t i = 0; i < dst->n; i++) mpq_neg(dst->t[i].c, dst->t[i].c);
    return SNAM_OK;
}

static int add_exp(int16_t *out, int a, int b) {
    int v = a + b;
    if (v < INT16_MIN || v > INT16_MAX) return 0;
    *out = (int16_t)v;
    return 1;
}

snam_status snam_num_mul(snam_num *dst, const snam_num *a, const snam_num *b) {
    snam_num r;
    snam_num_init(&r);
    snam_status s = reserve(&r, a->n * b->n);
    mpq_t c;
    mpq_init(c);
    for (size_t i = 0; !s && i < a->n; i++) {
        for (size_t j = 0; !s && j < b->n; j++) {
            const snam_mono *ma = &a->t[i].m, *mb = &b->t[j].m;
            snam_mono m;
            unsigned long factor = 1;
            m.r2 = ma->r2 + mb->r2;
            m.r3 = ma->r3 + mb->r3;
            if (m.r2 == 2) { m.r2 = 0; factor *= 2; }   /* √2·√2 = 2 */
            if (m.r3 == 2) { m.r3 = 0; factor *= 3; }   /* √3·√3 = 3 */
            if (!add_exp(&m.pi, ma->pi, mb->pi) || !add_exp(&m.e, ma->e, mb->e)) { s = SNAM_ERANGE; break; }
            mpq_mul(c, a->t[i].c, b->t[j].c);
            if (factor != 1) { mpz_mul_ui(mpq_numref(c), mpq_numref(c), factor); mpq_canonicalize(c); }
            s = push(&r, m, c);
        }
    }
    mpq_clear(c);
    if (s) { snam_num_clear(&r); return s; }
    normalize(&r);
    snam_num_swap(dst, &r);
    snam_num_clear(&r);
    return SNAM_OK;
}

/* Conjugado: troca o sinal de √2 (flip2) e/ou de √3 (flip3). */
static snam_status conj_flip(snam_num *dst, const snam_num *a, int flip2, int flip3) {
    snam_status s = snam_num_copy(dst, a);
    if (s) return s;
    for (size_t i = 0; i < dst->n; i++) {
        int neg = (flip2 && dst->t[i].m.r2) ^ (flip3 && dst->t[i].m.r3);
        if (neg) mpq_neg(dst->t[i].c, dst->t[i].c);
    }
    return SNAM_OK;
}

/*
 * 1/a = conj3(a)·conj2(y) / N, com y = a·conj3(a) (sem √3) e N = y·conj2(y)
 * (sem √2 nem √3). Quando N tem um único termo c·π^p·e^q, o inverso dele é
 * (1/c)·π^-p·e^-q e o resultado é exato. Caso contrário (ex.: 1/(1+π)) não há
 * forma canônica: SNAM_ENOTREPR.
 */
snam_status snam_num_inv(snam_num *dst, const snam_num *a) {
    if (a->n == 0) return SNAM_EDIVZERO;
    snam_num c3, y, c2, nrm, r;
    snam_num_init(&c3); snam_num_init(&y); snam_num_init(&c2);
    snam_num_init(&nrm); snam_num_init(&r);
    snam_status s = conj_flip(&c3, a, 0, 1);
    if (!s) s = snam_num_mul(&y, a, &c3);
    if (!s) s = conj_flip(&c2, &y, 1, 0);
    if (!s) s = snam_num_mul(&nrm, &y, &c2);
    if (!s && nrm.n == 0) s = SNAM_EDIVZERO;
    if (!s && nrm.n != 1) s = SNAM_ENOTREPR;
    if (!s) {
        snam_term *t = &nrm.t[0];
        if (t->m.r2 || t->m.r3) s = SNAM_ENOTREPR; /* não deveria ocorrer */
        else if (t->m.pi == INT16_MIN || t->m.e == INT16_MIN) s = SNAM_ERANGE;
        else {
            t->m.pi = (int16_t)-t->m.pi;
            t->m.e = (int16_t)-t->m.e;
            mpq_inv(t->c, t->c);
            s = snam_num_mul(&r, &c3, &c2);
            if (!s) s = snam_num_mul(&r, &r, &nrm);
        }
    }
    if (!s) snam_num_swap(dst, &r);
    snam_num_clear(&c3); snam_num_clear(&y); snam_num_clear(&c2);
    snam_num_clear(&nrm); snam_num_clear(&r);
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
    snam_status s = SNAM_OK;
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

/* ---------- consultas ---------- */

int snam_num_is_zero(const snam_num *x) { return x->n == 0; }

int snam_num_is_rational(const snam_num *x) {
    return x->n == 0 || (x->n == 1 && mono_is_one(x->t[0].m));
}

int snam_num_equal(const snam_num *a, const snam_num *b) {
    if (a->n != b->n) return 0;
    for (size_t i = 0; i < a->n; i++)
        if (snam_mono_cmp(&a->t[i].m, &b->t[i].m) || !mpq_equal(a->t[i].c, b->t[i].c)) return 0;
    return 1;
}

int snam_num_get_mpq(mpq_t q, const snam_num *x) {
    if (!snam_num_is_rational(x)) return 0;
    if (x->n == 0) mpq_set_ui(q, 0, 1);
    else mpq_set(q, x->t[0].c);
    return 1;
}

/* ---------- texto ---------- */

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

static void sb_pow(sbuf *b, const char *sym, int k, const char *mul) {
    char tmp[32];
    if (!k) return;
    sb_put(b, mul);
    sb_put(b, sym);
    if (k != 1) { snprintf(tmp, sizeof tmp, "^%d", k); sb_put(b, tmp); }
}

char *snam_num_to_str(const snam_num *x, snam_fmt fmt) {
    const int u = fmt == SNAM_FMT_UTF8;
    const char *mul = u ? "·" : "*";
    sbuf b = {0};
    if (x->n == 0) sb_put(&b, "0");
    mpq_t a;
    mpq_init(a);
    for (size_t i = 0; i < x->n; i++) {
        const snam_term *t = &x->t[i];
        int neg = mpq_sgn(t->c) < 0;
        if (i == 0) { if (neg) sb_put(&b, "-"); }
        else sb_put(&b, neg ? " - " : " + ");
        mpq_abs(a, t->c);
        int unit = mpz_cmp_ui(mpq_numref(a), 1) == 0 && mpz_cmp_ui(mpq_denref(a), 1) == 0;
        const char *m = "";
        if (!unit || mono_is_one(t->m)) {
            char *s = mpq_get_str(NULL, 10, a);
            sb_put(&b, s);
            void (*fr)(void *, size_t);
            mp_get_memory_functions(NULL, NULL, &fr);
            fr(s, strlen(s) + 1);
            m = mul;
        }
        /* O primeiro símbolo depois de um coeficiente unitário não leva "·". */
        const char *sep = m;
        if (t->m.r2) { sb_pow(&b, u ? "√2" : "sqrt2", 1, sep); sep = mul; }
        if (t->m.r3) { sb_pow(&b, u ? "√3" : "sqrt3", 1, sep); sep = mul; }
        if (t->m.pi) { sb_pow(&b, u ? "π" : "pi", t->m.pi, sep); sep = mul; }
        if (t->m.e) { sb_pow(&b, "e", t->m.e, sep); sep = mul; }
    }
    mpq_clear(a);
    if (b.oom) { free(b.p); return NULL; }
    return b.p;
}
