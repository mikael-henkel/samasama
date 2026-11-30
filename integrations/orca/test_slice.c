/*
 * Testes do snam_slice:
 *   1. casos feitos à mão (vértice no plano, empate a meio caminho, sinais);
 *   2. diferencial: o caminho com filtro precisa dar exatamente o mesmo que
 *      o caminho 100% exato (force_exact), em malhas aleatórias com muitos
 *      vértices em cima dos planos e transformações variadas.
 */
#include "snam_slice.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../tests/check.h"

static uint64_t rng = 0x2545f4914f6cdd1dull;
static uint64_t next(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static double urand(void) { return (double)(next() >> 11) * 0x1p-53; }

static void test_hand(void) {
    /* scale_xy = 1 e identidade: X = x, então dá para montar empates. */
    const double I[12] = { 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0 };
    const float v[] = { 0, 0, 0,   3, 0, 1,   -3, 0, 1,   0.5f, 7, 0.5f };
    snam_slice_ctx c;
    CHECK(snam_slice_init(&c, v, 4, I, 1) == SNAM_OK);
    c.count_stats = 1;
    int64_t p[2];
    CHECK(snam_slice_edge_point(&c, 0, 1, 0.5f, p) == SNAM_OK);
    CHECK(p[0] == 2 && p[1] == 0);            /* 1,5 → 2 (empate para cima) */
    CHECK(snam_slice_edge_point(&c, 1, 0, 0.5f, p) == SNAM_OK);
    CHECK(p[0] == 2);                         /* simétrico */
    CHECK(snam_slice_edge_point(&c, 0, 2, 0.5f, p) == SNAM_OK);
    CHECK(p[0] == -1);                        /* −1,5 → −1, como floor(x + 0.5) */
    CHECK(snam_slice_edge_point(&c, 0, 1, 0.25f, p) == SNAM_OK);
    CHECK(p[0] == 1);                         /* 0,75 → 1 */
    CHECK(snam_slice_side(&c, 3, 0.5f) == 0); /* vértice exatamente no plano */
    CHECK(snam_slice_side(&c, 3, nextafterf(0.5f, 1)) == -1);
    CHECK(snam_slice_side(&c, 3, nextafterf(0.5f, 0)) == 1);
    CHECK(snam_slice_vertex_xy(&c, 3, p) == SNAM_OK);
    CHECK(p[0] == 1 && p[1] == 7);            /* 0,5 → 1 */
    CHECK(c.n_exact > 0);                     /* empates foram para o SNAM */
    snam_slice_free(&c);

    /* Translação que o float erra: z = −4,7f + 5 fica 0,19 µm acima de 0,3f. */
    const double T[12] = { 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 5 };
    const float w[] = { 0, 0, -4.7f };
    CHECK(snam_slice_init(&c, w, 1, T, 1000000) == SNAM_OK);
    CHECK(snam_slice_side(&c, 0, 0.3f) == 1);
    CHECK(snam_slice_side(&c, 0, (float)(-4.7f + 5.0f)) == 0);
    snam_slice_free(&c);

    /* Entradas inválidas. */
    const float bad[] = { 0, NAN, 0 };
    CHECK(snam_slice_init(&c, bad, 1, I, 1) == SNAM_EINVAL);
    CHECK(snam_slice_init(&c, v, 4, I, 0) == SNAM_EINVAL);
}

static void random_trafo(double *m) {
    double ax = urand() * 6.3, az = urand() * 6.3, s = 0.5 + urand();
    int kind = (int)(next() % 4);
    if (kind == 0) ax = az = 0, s = 1;           /* só translação */
    if (kind == 1) ax = 0;                       /* gira em Z */
    double cx = cos(ax), sx = sin(ax), cz = cos(az), sz = sin(az);
    double R[3][3] = { { cz, -sz * cx, sz * sx }, { sz, cz * cx, -cz * sx }, { 0, sx, cx } };
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) m[4 * i + j] = s * R[i][j];
        m[4 * i + 3] = (kind == 0 ? 5.0 : (urand() - 0.5) * 40);
    }
    if (kind == 3) m[11] = (double)(int)(urand() * 20) * 0.1; /* z "redondo" */
}

static void test_differential(int rounds) {
    size_t lines = 0, cmp = 0;
    for (int round = 0; round < rounds; ++round) {
        const int nv = 60, nf = 120;
        float v[3 * 60];
        int f[3 * 120];
        double m[12];
        random_trafo(m);
        for (int i = 0; i < 3 * nv; ++i) {
            double x = (urand() - 0.5) * 60;
            /* metade dos vértices numa grade de 0,1 mm: coincidências. */
            if (next() & 1) x = (double)(long)(x * 10) / 10;
            v[i] = (float)x;
        }
        for (int i = 0; i < 3 * nf; ++i) f[i] = (int)(next() % nv);
        snam_slice_ctx a, b;
        CHECK(snam_slice_init(&a, v, nv, m, 1000000) == SNAM_OK);
        CHECK(snam_slice_init(&b, v, nv, m, 1000000) == SNAM_OK);
        b.force_exact = 1;
        /* planos: os de camada e os Z (arredondados para float) dos vértices */
        float zs[80];
        int nz = 0;
        for (int k = 0; k < 40; ++k) zs[nz++] = (float)(0.2 * k - 4.1);
        for (int k = 0; k < 40; ++k) zs[nz++] = (float)a.tv[k].z;
        for (int fi = 0; fi < nf; ++fi) {
            const int *idx = &f[3 * fi];
            if (idx[0] == idx[1] || idx[1] == idx[2] || idx[0] == idx[2]) continue;
            int eids[3] = { 3 * fi, 3 * fi + 1, 3 * fi + 2 };
            CHECK(snam_slice_lowest(&a, idx) == snam_slice_lowest(&b, idx));
            CHECK(snam_slice_is_horizontal(&a, idx) == snam_slice_is_horizontal(&b, idx));
            float lo, hi;
            snam_slice_face_zrange(&a, idx, &lo, &hi);
            int low = snam_slice_lowest(&a, idx);
            for (int k = 0; k < nz; ++k) {
                snam_slice_line la, lb;
                snam_status sa, sb;
                memset(&la, 0, sizeof la);
                memset(&lb, 0, sizeof lb);
                snam_facet_type ta = snam_slice_facet(&a, zs[k], idx, eids, low, &la, &sa);
                snam_facet_type tb = snam_slice_facet(&b, zs[k], idx, eids, low, &lb, &sb);
                CHECK(sa == SNAM_OK && sb == SNAM_OK);
                CHECK(ta == tb);
                if (ta != SNAM_FACET_NOSLICE) {
                    CHECK(memcmp(&la, &lb, sizeof la) == 0);
                    ++lines;
                }
                /* fora da faixa não pode haver corte */
                if (zs[k] < lo || zs[k] > hi) CHECK(ta == SNAM_FACET_NOSLICE);
                ++cmp;
            }
        }
        snam_slice_free(&a);
        snam_slice_free(&b);
    }
    printf("diferencial: %zu cortes, %zu segmentos iguais ao exato\n", cmp, lines);
    CHECK(lines > (size_t)rounds * 1000);
}

/* Uso: test_slice [rodadas]  (padrão 10; cada rodada tem 120 faces × 80 planos) */
int main(int argc, char **argv) {
    test_hand();
    test_differential(argc > 1 ? atoi(argv[1]) : 10);
    CHECK_DONE();
}
