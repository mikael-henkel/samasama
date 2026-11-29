/* SNAM — grades triangulares exatas e em f64. */
#include "snam/geo.h"

uint64_t snam_tri_vertex_count(unsigned level) {
    uint64_t n = 1ull << level;
    return (n + 1) * (n + 2) / 2;
}
uint64_t snam_tri_face_count(unsigned level) { return 1ull << (2 * level); }
uint64_t snam_tri_index_count(unsigned level) { return 3 * snam_tri_face_count(level); }

void snam_pt_init(snam_pt *p) { snam_num_init(&p->x); snam_num_init(&p->y); }
void snam_pt_clear(snam_pt *p) { snam_num_clear(&p->x); snam_num_clear(&p->y); }

snam_status snam_tri_equilateral(snam_pt out[3], const snam_num *side) {
    snam_num h, half;
    snam_num_init(&h);
    snam_num_init(&half);
    snam_status s = snam_num_set_q(&half, 1, 2);
    snam_num_set_zero(&out[0].x);
    snam_num_set_zero(&out[0].y);
    if (!s) s = snam_num_copy(&out[1].x, side);
    snam_num_set_zero(&out[1].y);
    if (!s) s = snam_num_mul(&out[2].x, side, &half);           /* s/2 */
    if (!s) s = snam_num_set_sqrt3(&h);
    if (!s) s = snam_num_mul(&h, &h, &out[2].x);                 /* s·√3/2 */
    if (!s) snam_num_swap(&out[2].y, &h);
    snam_num_clear(&h);
    snam_num_clear(&half);
    return s;
}

/* P(i,j) = (1 - i/N)·A + ((i-j)/N)·B + (j/N)·C */
snam_status snam_tri_vertex_exact(snam_pt *out, const snam_pt c[3], unsigned level,
                                  uint64_t i, uint64_t j) {
    const uint64_t n = 1ull << level;
    if (level > 30 || j > i || i > n) return SNAM_EINVAL;
    snam_num w[3], acc, t;
    for (int k = 0; k < 3; k++) snam_num_init(&w[k]);
    snam_num_init(&acc);
    snam_num_init(&t);
    snam_status s = snam_num_set_q(&w[0], (long)(n - i), (unsigned long)n);
    if (!s) s = snam_num_set_q(&w[1], (long)(i - j), (unsigned long)n);
    if (!s) s = snam_num_set_q(&w[2], (long)j, (unsigned long)n);
    for (int axis = 0; !s && axis < 2; axis++) {
        snam_num_set_zero(&acc);
        for (int k = 0; !s && k < 3; k++) {
            s = snam_num_mul(&t, &w[k], axis ? &c[k].y : &c[k].x);
            if (!s) s = snam_num_add(&acc, &acc, &t);
        }
        if (!s) snam_num_swap(axis ? &out->y : &out->x, &acc);
    }
    for (int k = 0; k < 3; k++) snam_num_clear(&w[k]);
    snam_num_clear(&acc);
    snam_num_clear(&t);
    return s;
}

/* Origem da linha i: A + (i/N)(B - A); passo na linha: (C - B)/N. */
void snam_tri_vertices_f64(snam_pt64 *out, const snam_pt64 c[3], unsigned level) {
    const uint64_t n = 1ull << level;
    const double inv = 1.0 / (double)n;  /* exato: potência de 2 */
    const double abx = (c[1].x - c[0].x) * inv, aby = (c[1].y - c[0].y) * inv;
    const double bcx = (c[2].x - c[1].x) * inv, bcy = (c[2].y - c[1].y) * inv;
    uint64_t k = 0;
    for (uint64_t i = 0; i <= n; i++) {
        const double ox = c[0].x + (double)i * abx, oy = c[0].y + (double)i * aby;
        for (uint64_t j = 0; j <= i; j++, k++) {
            out[k].x = ox + (double)j * bcx;
            out[k].y = oy + (double)j * bcy;
        }
    }
}

void snam_tri_indices_u32(uint32_t *out, unsigned level) {
    const uint64_t n = 1ull << level;
    uint64_t k = 0;
    for (uint64_t i = 0; i < n; i++) {
        for (uint64_t j = 0; j <= i; j++) {
            out[k++] = (uint32_t)snam_tri_vertex_id(i, j);
            out[k++] = (uint32_t)snam_tri_vertex_id(i + 1, j);
            out[k++] = (uint32_t)snam_tri_vertex_id(i + 1, j + 1);
            if (j < i) {
                out[k++] = (uint32_t)snam_tri_vertex_id(i, j);
                out[k++] = (uint32_t)snam_tri_vertex_id(i + 1, j + 1);
                out[k++] = (uint32_t)snam_tri_vertex_id(i, j + 1);
            }
        }
    }
}

void snam_affine_init(snam_affine *t) {
    snam_num_init(&t->a); snam_num_init(&t->b); snam_num_init(&t->c);
    snam_num_init(&t->d); snam_num_init(&t->tx); snam_num_init(&t->ty);
}
void snam_affine_clear(snam_affine *t) {
    snam_num_clear(&t->a); snam_num_clear(&t->b); snam_num_clear(&t->c);
    snam_num_clear(&t->d); snam_num_clear(&t->tx); snam_num_clear(&t->ty);
}

snam_status snam_affine_apply(snam_pt *out, const snam_affine *t, const snam_pt *p) {
    snam_num u, v, x, y;
    snam_num_init(&u); snam_num_init(&v); snam_num_init(&x); snam_num_init(&y);
    snam_status s = snam_num_mul(&u, &t->a, &p->x);
    if (!s) s = snam_num_mul(&v, &t->b, &p->y);
    if (!s) s = snam_num_add(&x, &u, &v);
    if (!s) s = snam_num_add(&x, &x, &t->tx);
    if (!s) s = snam_num_mul(&u, &t->c, &p->x);
    if (!s) s = snam_num_mul(&v, &t->d, &p->y);
    if (!s) s = snam_num_add(&y, &u, &v);
    if (!s) s = snam_num_add(&y, &y, &t->ty);
    if (!s) { snam_num_swap(&out->x, &x); snam_num_swap(&out->y, &y); }
    snam_num_clear(&u); snam_num_clear(&v); snam_num_clear(&x); snam_num_clear(&y);
    return s;
}
