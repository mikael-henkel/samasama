/*
 * Matrizes exatas para o pipeline de vértices do Fast3D (libultraship).
 *
 * No GBI original as matrizes chegam em ponto fixo s15.16 e os vértices em
 * int16. Os dois são racionais exatos: k/2^16 e n. Aqui cada matriz guarda
 * numeradores inteiros sobre 2^shift, produtos de matrizes e a transformação
 * de vértices são feitos em inteiros sem perda, e a coordenada de recorte
 * (x, y, z, w) só arredonda uma vez, no fim, para float.
 *
 * Se um produto não couber em 128 bits, a matriz é marcada como inexata e o
 * chamador volta para o caminho float. Só cabeçalho; C99 ou C++, GCC/Clang.
 */
#ifndef SNAM_MTX_H
#define SNAM_MTX_H

#include <math.h>
#include <stdint.h>
#include <string.h>

#if defined(__SIZEOF_INT128__)
#define SNAM_MTX_AVAILABLE 1

__extension__ typedef __int128 snam_mtx_i128;
__extension__ typedef unsigned __int128 snam_mtx_u128;

typedef struct {
    snam_mtx_i128 n[4][4];  /* valor real = n / 2^shift */
    int64_t hi[4][4], lo[4][4]; /* n = hi·2^32 + lo, lo ∈ [0, 2^32), quando bits ≤ 63 */
    int shift;
    int bits;               /* bits do maior |n| */
    int ok;                 /* 0 = inexata, use o caminho float */
} snam_mtx;

static inline int snam_mtx_bitlen(snam_mtx_i128 v) {
    snam_mtx_u128 a = v < 0 ? (snam_mtx_u128)0 - (snam_mtx_u128)v : (snam_mtx_u128)v;
    uint64_t hi = (uint64_t)(a >> 64), lo = (uint64_t)a;
    if (hi) return 128 - __builtin_clzll(hi);
    return lo ? 64 - __builtin_clzll(lo) : 0;
}

static inline void snam_mtx_measure(snam_mtx *m) {
    int b = 0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) {
            int t = snam_mtx_bitlen(m->n[i][j]);
            if (t > b) b = t;
        }
    m->bits = b;
    if (b <= 63)
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++) {
                const int64_t v = (int64_t)m->n[i][j];
                m->hi[i][j] = v >> 32;                      /* deslocamento aritmético */
                m->lo[i][j] = (int64_t)((uint64_t)v & 0xffffffffu);
            }
}

/* Matriz s15.16 já desempacotada: k[i][j] é o inteiro de 32 bits do valor. */
static inline void snam_mtx_from_fixed(snam_mtx *m, int32_t k[4][4]) {
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++) m->n[i][j] = k[i][j];
    m->shift = 16;
    m->ok = 1;
    snam_mtx_measure(m);
}

/* res = a × b (mesma convenção do MatrixMul do Fast3D). res pode ser a ou b. */
static inline void snam_mtx_mul(snam_mtx *res, const snam_mtx *a, const snam_mtx *b) {
    if (!a->ok || !b->ok || a->bits + b->bits + 2 > 126) {
        res->ok = 0;
        res->shift = 0;
        res->bits = 0;
        return;
    }
    snam_mtx_i128 t[4][4];
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            t[i][j] = a->n[i][0] * b->n[0][j] + a->n[i][1] * b->n[1][j] + a->n[i][2] * b->n[2][j] +
                      a->n[i][3] * b->n[3][j];
    memcpy(res->n, t, sizeof t);
    res->shift = a->shift + b->shift;
    res->ok = 1;
    snam_mtx_measure(res);
}

/* Um vértice cabe sem estouro: 3 produtos por int16 mais a translação. */
static inline int snam_mtx_vertex_ok(const snam_mtx *m) { return m->ok && m->bits + 18 <= 126; }

/* Inteiro de 128 bits sobre 2^shift → float com um único arredondamento.
 * A conversão de inteiro para float arredonda certo (para o mais próximo);
 * a escala por scale = 2^-shift é exata enquanto o resultado é normal.
 * O caso comum cabe em int64 e vira uma instrução (cvtsi2ss). */
static inline float snam_mtx_to_float(snam_mtx_i128 v, float scale) {
    if (__builtin_expect((snam_mtx_u128)(v + ((snam_mtx_i128)1 << 63)) < ((snam_mtx_u128)1 << 64), 1))
        return (float)(int64_t)v * scale;
    return (float)v * scale;
}

/* 2^-shift como float (exato para shift ≤ 126). */
static inline float snam_mtx_scale(const snam_mtx *m) { return ldexpf(1.0f, -m->shift); }

/* (x, y, z, w) de recorte do vértice ob com a matriz m: out[c] = Σ ob[k]·m[k][c] + m[3][c].
 * scale = snam_mtx_scale(m), calculado uma vez por matriz. */
static inline void snam_mtx_vertex(float out[4], const snam_mtx *m, float scale, const int16_t ob[3]) {
    const int64_t o0 = ob[0], o1 = ob[1], o2 = ob[2];
    if (__builtin_expect(m->bits <= 63, 1)) {
        /* Só int64: com |ob| < 2^15 e |hi| < 2^31, as duas somas cabem
         * (|h| < 2^48, |l| < 2^50). v = h·2^32 + l é exato. */
        for (int c = 0; c < 4; c++) {
            const int64_t h = o0 * m->hi[0][c] + o1 * m->hi[1][c] + o2 * m->hi[2][c] + m->hi[3][c];
            const int64_t l = o0 * m->lo[0][c] + o1 * m->lo[1][c] + o2 * m->lo[2][c] + m->lo[3][c];
            const int64_t t = h + (l >> 32);                 /* v ∈ [t·2^32, (t+1)·2^32) */
            if (__builtin_expect(t >= -((int64_t)1 << 31) && t < ((int64_t)1 << 31), 1))
                out[c] = (float)(int64_t)(((uint64_t)h << 32) + (uint64_t)l) * scale;
            else
                out[c] = (float)(((snam_mtx_i128)h << 32) + l) * scale;
        }
        return;
    }
    for (int c = 0; c < 4; c++) {
        const snam_mtx_i128 v = o0 * m->n[0][c] + o1 * m->n[1][c] + o2 * m->n[2][c] + m->n[3][c];
        out[c] = snam_mtx_to_float(v, scale);
    }
}
#endif
#endif
