#include <limits.h>
#include <math.h>
#include <string.h>
#include "snam/snam.h"
#include "check.h"

static void test_buffers(void) {
    const snam_pt64 corners[3] = {{0, 0}, {2, 0}, {0, 2}};
    const snam_pt64 expected[6] = {{0, 0}, {1, 0}, {0, 1}, {2, 0}, {1, 1}, {0, 2}};
    const uint32_t topology[12] = {0, 1, 2, 1, 3, 4, 1, 4, 2, 2, 4, 5};
    snam_pt64 vertices[7] = {{0}};
    uint32_t indices[13] = {0};
    vertices[6].x = 42;
    indices[12] = 42;

    CHECK_OK(snam_tri_write_f64_u32(vertices, 7, corners, indices, 13, 1));
    for (size_t i = 0; i < 6; i++) {
        CHECK(vertices[i].x == expected[i].x && vertices[i].y == expected[i].y);
    }
    CHECK(memcmp(indices, topology, sizeof topology) == 0);
    CHECK(vertices[6].x == 42 && indices[12] == 42);

    const snam_pt64 translated[3] = {{7, -3}, {9, -3}, {7, -1}};
    CHECK(snam_tri_write_f64_u32(vertices, 5, translated, indices, 13, 1) == SNAM_EINVAL);
    CHECK(snam_tri_write_f64_u32(vertices, 7, translated, indices, 11, 1) == SNAM_EINVAL);
    CHECK(snam_tri_write_f64_u32(vertices, 7, NULL, indices, 13, 1) == SNAM_EINVAL);
    CHECK(snam_tri_write_f64_u32(vertices, 7, translated, indices, 13, 17) == SNAM_ERANGE);
    CHECK(snam_tri_write_f64_u32(vertices, 7, translated, NULL, 1, 1) == SNAM_EINVAL);
    CHECK(snam_tri_write_f64_u32(NULL, 0, NULL, NULL, 0, 1) == SNAM_EINVAL);
    CHECK(vertices[0].x == 0 && indices[0] == 0 && indices[12] == 42);

    CHECK_OK(snam_tri_write_f64_u32(vertices, 7, translated, NULL, 0, 1));
    CHECK(vertices[0].x == 7 && vertices[0].y == -3);
    CHECK(memcmp(indices, topology, sizeof topology) == 0);
    CHECK_OK(snam_tri_write_f64_u32(NULL, 0, NULL, indices, 13, 0));
    CHECK(indices[0] == 0 && indices[1] == 1 && indices[2] == 2 && indices[3] == 1);

#ifdef UINTPTR_MAX
    union {
        snam_pt64 vertices[6];
        uint32_t indices[12];
    } overlap;
    overlap.vertices[0].x = 42;
    CHECK(snam_tri_write_f64_u32(overlap.vertices, 6, corners, overlap.indices, 12, 1) == SNAM_EINVAL);
    CHECK(overlap.vertices[0].x == 42);
#endif
}

static void test_exact_failure(void) {
    snam_pt corners[3], vertex;
    for (int k = 0; k < 3; k++) snam_pt_init(&corners[k]);
    snam_pt_init(&vertex);
    CHECK_OK(snam_num_set_si(&corners[0].x, 1));
    CHECK_OK(snam_num_set_si(&corners[0].y, 1));
    CHECK_OK(snam_num_set_sqrt3(&corners[1].y));
    CHECK_OK(snam_num_set_si(&vertex.x, 7));
    CHECK_OK(snam_num_set_si(&vertex.y, 8));

    snam_limits saved = snam_get_limits();
    snam_limits restricted = saved;
    restricted.max_terms = 1;
    snam_set_limits(restricted);
    CHECK(snam_tri_vertex_exact(&vertex, corners, 1, 1, 0) == SNAM_ELIMIT);
    snam_set_limits(saved);
    CHECK_STR(&vertex.x, SNAM_FMT_ASCII, "7");
    CHECK_STR(&vertex.y, SNAM_FMT_ASCII, "8");
    snam_pt_clear(&vertex);
    for (int k = 0; k < 3; k++) snam_pt_clear(&corners[k]);
}

int main(void) {
    test_buffers();
    test_exact_failure();
    /* contagens do documento antigo, nível 10 */
    CHECK(snam_tri_vertex_count(10) == 525825);
    CHECK(snam_tri_index_count(10) == 3145728);
    CHECK(snam_tri_vertex_count(0) == 3);
    CHECK(snam_tri_vertex_count(SNAM_TRI_U32_MAX_LEVEL) - 1 <= UINT32_MAX);
    CHECK(snam_tri_vertex_count(SNAM_TRI_U32_MAX_LEVEL + 1) - 1 > UINT32_MAX);
    CHECK(snam_tri_vertex_count(SNAM_TRI_MAX_LEVEL + 1) == 0);
    CHECK(snam_tri_face_count(64) == 0 && snam_tri_index_count(UINT_MAX) == 0);

    /* triângulo equilátero de lado 1 */
    snam_num one;
    snam_num_init(&one);
    snam_num_set_si(&one, 1);
    snam_pt tri[3];
    for (int k = 0; k < 3; k++) snam_pt_init(&tri[k]);
    CHECK_OK(snam_tri_equilateral(tri, &one));
    CHECK_STR(&tri[2].y, SNAM_FMT_UTF8, "1/2·√3");

    /* rotação de 60° (cos = 1/2, sen = √3/2) + translação (1/3, 0): exata */
    snam_affine T;
    snam_affine_init(&T);
    snam_num_set_q(&T.a, 1, 2);
    snam_num_set_q(&T.d, 1, 2);
    snam_num_copy(&T.c, &tri[2].y);       /* √3/2 */
    snam_num_neg(&T.b, &tri[2].y);        /* -√3/2 */
    snam_num_set_q(&T.tx, 1, 3);

    snam_pt tc[3], pv, tv, iv;
    for (int k = 0; k < 3; k++) { snam_pt_init(&tc[k]); CHECK_OK(snam_affine_apply(&tc[k], &T, &tri[k])); }
    snam_pt_init(&pv); snam_pt_init(&tv); snam_pt_init(&iv);
    CHECK(snam_tri_vertex_exact(&pv, tri, UINT_MAX, 0, 0) == SNAM_EINVAL);
    CHECK(snam_tri_vertex_exact(&pv, tri, 0, 2, 0) == SNAM_EINVAL);
    CHECK(snam_tri_vertex_exact(&pv, tri, 0, 0, 1) == SNAM_EINVAL);
    CHECK(snam_num_is_zero(&pv.x) && snam_num_is_zero(&pv.y));

    /* T(vértice) == vértice interpolado dos cantos transformados, exatamente */
    const unsigned L = 3;
    const uint64_t N = 1u << L;
    int exact_ok = 1;
    for (uint64_t i = 0; i <= N; i++)
        for (uint64_t j = 0; j <= i; j++) {
            CHECK_OK(snam_tri_vertex_exact(&pv, tri, L, i, j));
            CHECK_OK(snam_affine_apply(&tv, &T, &pv));
            CHECK_OK(snam_tri_vertex_exact(&iv, tc, L, i, j));
            exact_ok &= snam_num_equal(&tv.x, &iv.x) && snam_num_equal(&tv.y, &iv.y);
        }
    CHECK(exact_ok);

    /* f64 a partir dos cantos transformados vs. referência exata arredondada */
    snam_pt64 c64[3];
    for (int k = 0; k < 3; k++) {
        CHECK_OK(snam_num_to_double(&c64[k].x, &tc[k].x));
        CHECK_OK(snam_num_to_double(&c64[k].y, &tc[k].y));
    }
    uint64_t nv = snam_tri_vertex_count(L);
    snam_pt64 *v = malloc(nv * sizeof *v);
    snam_tri_vertices_f64(v, c64, L);
    uint64_t same = 0;
    double maxerr = 0;
    for (uint64_t i = 0; i <= N; i++)
        for (uint64_t j = 0; j <= i; j++) {
            snam_tri_vertex_exact(&iv, tc, L, i, j);
            double rx, ry;
            snam_num_to_double(&rx, &iv.x);
            snam_num_to_double(&ry, &iv.y);
            const snam_pt64 *g = &v[snam_tri_vertex_id(i, j)];
            same += (g->x == rx) && (g->y == ry);
            maxerr = fmax(maxerr, fmax(fabs(g->x - rx), fabs(g->y - ry)));
        }
    printf("f64 nível %u: %llu/%llu vértices bit a bit, erro máx %.3g\n", L,
           (unsigned long long)same, (unsigned long long)nv, maxerr);
    CHECK(maxerr < 1e-15);

    /* índices: toda face tem área positiva (sentido anti-horário) */
    uint64_t ni = snam_tri_index_count(L);
    uint32_t *idx = malloc(ni * sizeof *idx);
    snam_tri_indices_u32(idx, L);
    int ccw = 1;
    for (uint64_t f = 0; f < ni; f += 3) {
        const snam_pt64 *A = &v[idx[f]], *B = &v[idx[f + 1]], *C = &v[idx[f + 2]];
        double cr = (B->x - A->x) * (C->y - A->y) - (B->y - A->y) * (C->x - A->x);
        ccw &= cr > 0;
    }
    CHECK(ccw);

    free(v); free(idx);
    for (int k = 0; k < 3; k++) { snam_pt_clear(&tri[k]); snam_pt_clear(&tc[k]); }
    snam_pt_clear(&pv); snam_pt_clear(&tv); snam_pt_clear(&iv);
    snam_affine_clear(&T);
    snam_num_clear(&one);
    CHECK_DONE();
}
