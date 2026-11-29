#include <math.h>
#include <string.h>
#include "snam/snam.h"
#include "check.h"

int main(void) {
    /* contagens do documento antigo, nível 10 */
    CHECK(snam_tri_vertex_count(10) == 525825);
    CHECK(snam_tri_index_count(10) == 3145728);
    CHECK(snam_tri_vertex_count(0) == 3);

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
