/* SNAM — grades triangulares exatas e em f64. */
#include "snam/geo.h"

static uint64_t segments(unsigned level) {
    return level <= SNAM_TRI_MAX_LEVEL ? UINT64_C(1) << level : 0;
}

static uint64_t vertex_count(uint64_t n) {
    return n ? (n + 1) * (n + 2) / 2 : 0;
}

uint64_t snam_tri_vertex_count(unsigned level) { return vertex_count(segments(level)); }

uint64_t snam_tri_face_count(unsigned level) {
    const uint64_t n = segments(level);
    return n * n;
}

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
    const uint64_t n = segments(level);
    if (!out || !c || !n || j > i || i > n) return SNAM_EINVAL;
    snam_num w[3], acc[2], t;
    for (int k = 0; k < 3; k++) snam_num_init(&w[k]);
    for (int axis = 0; axis < 2; axis++) snam_num_init(&acc[axis]);
    snam_num_init(&t);
    snam_status s = snam_num_set_q(&w[0], (long)(n - i), (unsigned long)n);
    if (!s) s = snam_num_set_q(&w[1], (long)(i - j), (unsigned long)n);
    if (!s) s = snam_num_set_q(&w[2], (long)j, (unsigned long)n);
    for (int axis = 0; !s && axis < 2; axis++) {
        for (int k = 0; !s && k < 3; k++) {
            s = snam_num_mul(&t, &w[k], axis ? &c[k].y : &c[k].x);
            if (!s) s = snam_num_add(&acc[axis], &acc[axis], &t);
        }
    }
    if (!s) {
        snam_num_swap(&out->x, &acc[0]);
        snam_num_swap(&out->y, &acc[1]);
    }
    for (int k = 0; k < 3; k++) snam_num_clear(&w[k]);
    for (int axis = 0; axis < 2; axis++) snam_num_clear(&acc[axis]);
    snam_num_clear(&t);
    return s;
}

/* Origem da linha i: A + (i/N)(B - A); passo na linha: (C - B)/N. */
static void write_vertices(snam_pt64 *out, const snam_pt64 c[3], int32_t n) {
    const snam_pt64 a = c[0];
    const double inv = 1.0 / (double)n;  /* exato: potência de 2 */
    const double abx = (c[1].x - a.x) * inv, aby = (c[1].y - a.y) * inv;
    const double bcx = (c[2].x - c[1].x) * inv, bcy = (c[2].y - c[1].y) * inv;
    for (int32_t i = 0; i <= n; i++) {
        const double ox = a.x + (double)i * abx, oy = a.y + (double)i * aby;
        for (int32_t j = 0; j <= i; j++) {
            *out++ = (snam_pt64){ox + (double)j * bcx, oy + (double)j * bcy};
        }
    }
}

static void write_indices(uint32_t *out, uint32_t n) {
    uint32_t row = 0;
    uint32_t next = 1;
    for (uint32_t i = 0; i < n; i++) {
        for (uint32_t j = 0; j < i; j++) {
            const uint32_t a = row + j;
            const uint32_t b = next + j;
            out[0] = a;
            out[1] = b;
            out[2] = b + 1;
            out[3] = a;
            out[4] = b + 1;
            out[5] = a + 1;
            out += 6;
        }
        out[0] = row + i;
        out[1] = next + i;
        out[2] = next + i + 1;
        out += 3;
        row = next;
        next += i + 2;
    }
}

void snam_tri_vertices_f64(snam_pt64 *out, const snam_pt64 c[3], unsigned level) {
    const uint64_t n = segments(level);
    if (n && out && c && vertex_count(n) <= SIZE_MAX / sizeof(*out)) write_vertices(out, c, (int32_t)n);
}

void snam_tri_indices_u32(uint32_t *out, unsigned level) {
    if (level > SNAM_TRI_U32_MAX_LEVEL || !out) return;
    const uint64_t n = segments(level);
    if (3 * n * n <= SIZE_MAX / sizeof(*out)) write_indices(out, (uint32_t)n);
}

snam_status snam_tri_write_f64_u32(snam_pt64 *vertices, size_t vertex_capacity,
                                 const snam_pt64 corners[3], uint32_t *indices,
                                 size_t index_capacity, unsigned level) {
    if ((!vertices && !indices) || (!vertices && vertex_capacity) ||
        (!indices && index_capacity) || (vertices && !corners)) return SNAM_EINVAL;

    const uint64_t n = segments(level);
    const uint64_t nv = vertex_count(n);
    const uint64_t ni = 3 * n * n;
    if (!n || (vertices && nv > SIZE_MAX / sizeof(*vertices)) ||
        (indices && (level > SNAM_TRI_U32_MAX_LEVEL || ni > SIZE_MAX / sizeof(*indices)))) {
        return SNAM_ERANGE;
    }
    if ((vertices && nv > vertex_capacity) || (indices && ni > index_capacity)) return SNAM_EINVAL;
#ifdef UINTPTR_MAX
    if (vertices && indices) {
        const uintptr_t vertex_address = (uintptr_t)vertices;
        const uintptr_t index_address = (uintptr_t)indices;
        if (vertex_address <= index_address
                ? index_address - vertex_address < nv * sizeof(*vertices)
                : vertex_address - index_address < ni * sizeof(*indices)) {
            return SNAM_EINVAL;
        }
    }
#endif
    if (vertices) write_vertices(vertices, corners, (int32_t)n);
    if (indices) write_indices(indices, (uint32_t)n);
    return SNAM_OK;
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
