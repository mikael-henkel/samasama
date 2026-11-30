/*
 * SNAM no OrcaSlicer: corte exato de triângulos por planos (ver snam_slice.h).
 *
 * Caminho rápido: aritmética de intervalos "valor + cota" em double, com
 * arredondamento para o mais próximo. Cada operação soma à cota o erro de
 * arredondamento (|r|·u, u = 2^−53) e multiplica tudo por (1 + k·u) para
 * cobrir os arredondamentos da própria conta da cota. Produtos e quocientes
 * somam ainda 2^−1074 por causa de subnormais. Quando a cota impede a
 * decisão, a conta é refeita com snam_num (racionais exatos do SNAM).
 */
#include "snam_slice.h"

/* As cotas de erro supõem cada operação arredondada sozinha: sem FMA implícita. */
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("fp-contract=off")
#elif defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#endif

#include <float.h>
#include <gmp.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "snam/num.h"

#define U 0x1p-53
#define TINY 0x1p-1074

#define STAT(c, f) do { if ((c)->count_stats) (c)->f++; } while (0)

typedef struct { double v, e; } iv;

static inline iv iv_exact(double v) { iv r = { v, 0.0 }; return r; }
static inline iv iv_add(iv a, iv b) {
    iv r; r.v = a.v + b.v; r.e = (a.e + b.e + fabs(r.v) * U) * (1 + 4 * U); return r;
}
static inline iv iv_sub(iv a, iv b) {
    iv r; r.v = a.v - b.v; r.e = (a.e + b.e + fabs(r.v) * U) * (1 + 4 * U); return r;
}
static inline iv iv_mul(iv a, iv b) {
    iv r; r.v = a.v * b.v;
    r.e = (fabs(a.v) * b.e + fabs(b.v) * a.e + a.e * b.e + fabs(r.v) * U) * (1 + 8 * U) + TINY;
    return r;
}
/* Exige |b.v| > b.e (o chamador confere). */
static inline iv iv_div(iv a, iv b) {
    iv r; r.v = a.v / b.v;
    double den = (fabs(b.v) - b.e) * (1 - 4 * U);
    r.e = ((a.e + fabs(r.v) * (1 + 4 * U) * b.e) / den + fabs(r.v) * U) * (1 + 8 * U) + TINY;
    return r;
}
/* Sinal certo do intervalo, ou 2 se o zero está dentro. */
static inline int iv_sign(iv a) {
    if (a.v > a.e) return 1;
    if (-a.v > a.e) return -1;
    return 2;
}

/* ---------- caminho exato (SNAM) ---------- */

static snam_status num_from_double(snam_num *x, double d) {
    mpq_t q;
    mpq_init(q);
    mpq_set_d(q, d); /* exato: todo double finito é um racional diádico */
    snam_status s = snam_num_set_mpq(x, q);
    mpq_clear(q);
    return s;
}

#define TRY(expr) do { st = (expr); if (st != SNAM_OK) goto done; } while (0)

/* out = coordenada exata `axis` (0 = X, 1 = Y, 2 = Z) do vértice i. */
static snam_status exact_coord(const snam_slice_ctx *c, int i, int axis, snam_num *out) {
    snam_status st = SNAM_OK;
    snam_num t, p;
    snam_num_init(&t);
    snam_num_init(&p);
    TRY(num_from_double(out, c->m[axis][3]));
    for (int j = 0; j < 3; ++j) {
        TRY(num_from_double(&t, c->m[axis][j]));
        TRY(num_from_double(&p, (double)c->v[3 * (size_t)i + j]));
        TRY(snam_num_mul(&p, &p, &t));
        TRY(snam_num_add(out, out, &p));
    }
    if (axis < 2) {
        TRY(snam_num_set_si(&t, (long)c->scale_xy));
        TRY(snam_num_mul(out, out, &t));
    }
done:
    snam_num_clear(&t);
    snam_num_clear(&p);
    return st;
}

static int exact_sign(const snam_num *x) {
    mpq_t q;
    mpq_init(q);
    snam_num_get_mpq(q, x);
    int s = mpq_sgn(q);
    mpq_clear(q);
    return s;
}

/* floor(x + 1/2) para x racional. */
static snam_status exact_round(const snam_num *x, int64_t *out) {
    mpq_t q, h;
    mpz_t f;
    mpq_init(q); mpq_init(h); mpz_init(f);
    snam_status st = SNAM_OK;
    if (!snam_num_get_mpq(q, x)) { st = SNAM_EINVAL; goto end; }
    mpq_set_ui(h, 1, 2);
    mpq_add(q, q, h);
    mpz_fdiv_q(f, mpq_numref(q), mpq_denref(q));
    if (!mpz_fits_slong_p(f)) { st = SNAM_ERANGE; goto end; }
    *out = (int64_t)mpz_get_si(f);
end:
    mpq_clear(q); mpq_clear(h); mpz_clear(f);
    return st;
}

/* ---------- contexto ---------- */

snam_status snam_slice_init(snam_slice_ctx *c, const float *v, size_t nverts,
                            const double *m, int64_t scale_xy) {
    memset(c, 0, sizeof *c);
    if (scale_xy <= 0 || (nverts > 0 && v == NULL)) return SNAM_EINVAL;
    for (int a = 0; a < 3; ++a)
        for (int j = 0; j < 4; ++j) {
            if (!isfinite(m[4 * a + j])) return SNAM_EINVAL;
            c->m[a][j] = m[4 * a + j];
        }
    c->v = v;
    c->nverts = nverts;
    c->scale_xy = scale_xy;
    c->tv = (snam_slice_vtx *)malloc((nverts ? nverts : 1) * sizeof *c->tv);
    if (!c->tv) return SNAM_ENOMEM;
    const iv S = iv_exact((double)scale_xy);
    for (size_t i = 0; i < nverts; ++i) {
        iv r[3];
        for (int a = 0; a < 3; ++a) {
            iv acc = iv_exact(c->m[a][3]);
            for (int j = 0; j < 3; ++j) {
                double x = (double)v[3 * i + j];
                if (!isfinite(x)) { free(c->tv); c->tv = NULL; return SNAM_EINVAL; }
                acc = iv_add(acc, iv_mul(iv_exact(c->m[a][j]), iv_exact(x)));
            }
            r[a] = a < 2 ? iv_mul(acc, S) : acc;
        }
        snam_slice_vtx *t = &c->tv[i];
        t->x = r[0].v; t->ex = r[0].e;
        t->y = r[1].v; t->ey = r[1].e;
        t->z = r[2].v; t->ez = r[2].e;
    }
    return SNAM_OK;
}

void snam_slice_free(snam_slice_ctx *c) {
    free(c->tv);
    c->tv = NULL;
}

static inline iv vx(const snam_slice_ctx *c, int i) { iv r = { c->tv[i].x, c->tv[i].ex }; return r; }
static inline iv vy(const snam_slice_ctx *c, int i) { iv r = { c->tv[i].y, c->tv[i].ey }; return r; }
static inline iv vz(const snam_slice_ctx *c, int i) { iv r = { c->tv[i].z, c->tv[i].ez }; return r; }

int snam_slice_side(snam_slice_ctx *c, int i, float z) {
    int s = c->force_exact ? 2 : iv_sign(iv_sub(vz(c, i), iv_exact((double)z)));
    if (s != 2) { STAT(c, n_fast); return s; }
    STAT(c, n_exact);
    snam_num a, b;
    snam_num_init(&a); snam_num_init(&b);
    snam_status st = SNAM_OK;
    TRY(exact_coord(c, i, 2, &a));
    TRY(num_from_double(&b, (double)z));
    TRY(snam_num_sub(&a, &a, &b));
    s = exact_sign(&a);
done:
    snam_num_clear(&a); snam_num_clear(&b);
    /* Sem memória para decidir: o sinal aproximado é o melhor que resta. */
    if (st != SNAM_OK) s = (vz(c, i).v > (double)z) - (vz(c, i).v < (double)z);
    return s;
}

int snam_slice_cmp_z(snam_slice_ctx *c, int i, int j) {
    if (i == j) return 0;
    int s = c->force_exact ? 2 : iv_sign(iv_sub(vz(c, i), vz(c, j)));
    if (s != 2) { STAT(c, n_fast); return s; }
    STAT(c, n_exact);
    snam_num a, b;
    snam_num_init(&a); snam_num_init(&b);
    snam_status st = SNAM_OK;
    TRY(exact_coord(c, i, 2, &a));
    TRY(exact_coord(c, j, 2, &b));
    TRY(snam_num_sub(&a, &a, &b));
    s = exact_sign(&a);
done:
    snam_num_clear(&a); snam_num_clear(&b);
    if (st != SNAM_OK) s = (vz(c, i).v > vz(c, j).v) - (vz(c, i).v < vz(c, j).v);
    return s;
}

/* floor(x + 1/2) decidido pelo intervalo, ou 0 se não der. */
static inline int iv_round(iv x, int64_t *out) {
    if (!(fabs(x.v) < 0x1p62)) return 0;
    double k = floor(x.v + 0.5);
    /* x ∈ [k − 1/2, k + 1/2) com folga de 2·e + ulp. */
    double slack = 2 * x.e + fabs(x.v) * 4 * U;
    if (x.v - (k - 0.5) > slack && (k + 0.5) - x.v > slack) {
        *out = (int64_t)k;
        return 1;
    }
    return 0;
}

snam_status snam_slice_vertex_xy(snam_slice_ctx *c, int i, int64_t out[2]) {
    if (!c->force_exact && iv_round(vx(c, i), &out[0]) && iv_round(vy(c, i), &out[1])) { STAT(c, n_fast); return SNAM_OK; }
    STAT(c, n_exact);
    snam_num a;
    snam_num_init(&a);
    snam_status st = SNAM_OK;
    for (int k = 0; k < 2; ++k) {
        TRY(exact_coord(c, i, k, &a));
        TRY(exact_round(&a, &out[k]));
    }
done:
    snam_num_clear(&a);
    return st;
}

snam_status snam_slice_edge_point(snam_slice_ctx *c, int a, int b, float zf, int64_t out[2]) {
    const iv z = iv_exact((double)zf);
    const iv den = iv_sub(vz(c, a), vz(c, b));
    if (!c->force_exact && iv_sign(den) != 2) {
        const iv t = iv_div(iv_sub(z, vz(c, b)), den);
        const iv X = iv_add(vx(c, b), iv_mul(iv_sub(vx(c, a), vx(c, b)), t));
        const iv Y = iv_add(vy(c, b), iv_mul(iv_sub(vy(c, a), vy(c, b)), t));
        if (iv_round(X, &out[0]) && iv_round(Y, &out[1])) { STAT(c, n_fast); return SNAM_OK; }
    }
    STAT(c, n_exact);
    snam_status st = SNAM_OK;
    snam_num pa, pb, za, zb, t, d;
    snam_num_init(&pa); snam_num_init(&pb); snam_num_init(&za);
    snam_num_init(&zb); snam_num_init(&t); snam_num_init(&d);
    TRY(exact_coord(c, a, 2, &za));
    TRY(exact_coord(c, b, 2, &zb));
    TRY(num_from_double(&t, (double)zf));
    TRY(snam_num_sub(&t, &t, &zb));   /* z − Zb */
    TRY(snam_num_sub(&d, &za, &zb));  /* Za − Zb */
    TRY(snam_num_div(&t, &t, &d));    /* SNAM_EDIVZERO se Za = Zb */
    for (int k = 0; k < 2; ++k) {
        TRY(exact_coord(c, a, k, &pa));
        TRY(exact_coord(c, b, k, &pb));
        TRY(snam_num_sub(&d, &pa, &pb));
        TRY(snam_num_mul(&d, &d, &t));
        TRY(snam_num_add(&d, &d, &pb));
        TRY(exact_round(&d, &out[k]));
    }
done:
    snam_num_clear(&pa); snam_num_clear(&pb); snam_num_clear(&za);
    snam_num_clear(&zb); snam_num_clear(&t); snam_num_clear(&d);
    return st;
}

void snam_slice_face_zrange(const snam_slice_ctx *c, const int idx[3], float *zlo, float *zhi) {
    double lo = INFINITY, hi = -INFINITY;
    for (int k = 0; k < 3; ++k) {
        const snam_slice_vtx *t = &c->tv[idx[k]];
        double l = t->z - t->ez, h = t->z + t->ez;
        l -= fabs(l) * 4 * U + TINY;
        h += fabs(h) * 4 * U + TINY;
        if (l < lo) lo = l;
        if (h > hi) hi = h;
    }
    *zlo = nextafterf((float)lo, -INFINITY);
    *zhi = nextafterf((float)hi, INFINITY);
}

int snam_slice_lowest(snam_slice_ctx *c, const int idx[3]) {
    if (snam_slice_cmp_z(c, idx[1], idx[0]) <= 0 && snam_slice_cmp_z(c, idx[1], idx[2]) <= 0) return 1;
    if (snam_slice_cmp_z(c, idx[2], idx[0]) <= 0 && snam_slice_cmp_z(c, idx[2], idx[1]) <= 0) return 2;
    return 0;
}

int snam_slice_is_horizontal(snam_slice_ctx *c, const int idx[3]) {
    return snam_slice_cmp_z(c, idx[0], idx[1]) == 0 && snam_slice_cmp_z(c, idx[1], idx[2]) == 0;
}

typedef struct { int64_t x, y; int point_id, edge_id; } ipt;

snam_facet_type snam_slice_facet(snam_slice_ctx *c, float z, const int idx[3], const int edge_ids[3],
                                 int lowest, snam_slice_line *out, snam_status *st) {
    ipt pts[3];
    size_t n = 0, on_layer = (size_t)-1;
    int side[3];
    *st = SNAM_OK;
    for (int k = 0; k < 3; ++k) side[k] = snam_slice_side(c, idx[k], z);

    for (int j = 0; j < 3; ++j) {
        int k = (lowest + j) % 3, l = (k + 1) % 3;
        int edge_id = edge_ids[k];
        int a = k, b = l;
        int a_id = idx[k], b_id = idx[l];

        if (side[a] == 0 && side[b] == 0) {
            /* Aresta no plano; o terceiro vértice está acima ou abaixo. */
            int third_below = side[0] < 0 || side[1] < 0 || side[2] < 0;
            snam_facet_type r = third_below ? SNAM_FACET_SLICING : SNAM_FACET_CUTTING;
            if (third_below) {
                out->edge_type = SNAM_EDGE_TOP;
                int s = a; a = b; b = s;
                s = a_id; a_id = b_id; b_id = s;
            } else
                out->edge_type = SNAM_EDGE_BOTTOM;
            snam_status s1 = snam_slice_vertex_xy(c, a_id, out->a);
            snam_status s2 = snam_slice_vertex_xy(c, b_id, out->b);
            out->a_id = a_id; out->b_id = b_id;
            out->edge_a_id = out->edge_b_id = -1;
            *st = s1 != SNAM_OK ? s1 : s2;
            return *st == SNAM_OK ? r : SNAM_FACET_NOSLICE;
        }
        if (side[a] == 0 || side[b] == 0) {
            int pid = side[a] == 0 ? a_id : b_id;
            if (on_layer == (size_t)-1 || pts[on_layer].point_id != pid) {
                on_layer = n;
                ipt *p = &pts[n++];
                int64_t xy[2];
                snam_status s = snam_slice_vertex_xy(c, pid, xy);
                if (s != SNAM_OK) { *st = s; return SNAM_FACET_NOSLICE; }
                p->x = xy[0]; p->y = xy[1]; p->point_id = pid; p->edge_id = -1;
            }
        } else if ((side[a] < 0 && side[b] > 0) || (side[b] < 0 && side[a] > 0)) {
            if (a_id > b_id) { int s = a_id; a_id = b_id; b_id = s; }
            int64_t xy[2];
            snam_status s = snam_slice_edge_point(c, a_id, b_id, z, xy);
            if (s != SNAM_OK) { *st = s; return SNAM_FACET_NOSLICE; }
            ipt *p = &pts[n++];
            p->x = xy[0]; p->y = xy[1]; p->point_id = -1; p->edge_id = edge_id;
        }
    }
    if (n == 2) {
        out->edge_type = SNAM_EDGE_GENERAL;
        out->a[0] = pts[1].x; out->a[1] = pts[1].y;
        out->b[0] = pts[0].x; out->b[1] = pts[0].y;
        out->a_id = pts[1].point_id; out->b_id = pts[0].point_id;
        out->edge_a_id = pts[1].edge_id; out->edge_b_id = pts[0].edge_id;
        return SNAM_FACET_SLICING;
    }
    return SNAM_FACET_NOSLICE;
}
