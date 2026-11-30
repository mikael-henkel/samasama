/*
 * SNAM no OrcaSlicer: corte exato de triângulos por planos de camada.
 *
 * Entradas, tomadas como números racionais exatos:
 *   - vértices da malha em float (como o Orca guarda: indexed_triangle_set);
 *   - transformação afim do objeto em double (MeshSlicingParams::trafo);
 *   - alturas dos planos em float (os zs do Orca);
 *   - escala inteira de XY (1/SCALING_FACTOR: 1000000, ou 100000 em
 *     impressoras grandes).
 *
 * O vértice transformado é  X = S·(m0·v + m03),  Y = S·(m1·v + m13),
 * Z = m2·v + m23, sem arredondar nada. De que lado do plano cada vértice
 * fica é decidido de forma exata, e cada ponto de corte de aresta,
 *   P = Pb + (Pa − Pb)·(z − Zb)/(Za − Zb),
 * é arredondado uma única vez para o inteiro mais próximo (empate para
 * cima, como o floor(x + 0.5) do Orca).
 *
 * Caminho rápido: cada valor é calculado em double com uma cota de erro
 * rigorosa. Quando a cota não basta para decidir (vértice no plano, ponto a
 * meio caminho entre dois inteiros), o valor é refeito em aritmética
 * racional exata do SNAM (snam_num). O resultado é sempre o exato; o
 * filtro só muda o tempo.
 *
 * Seguro para várias threads depois de snam_slice_init: as consultas só
 * leem o contexto. A exceção são os contadores (count_stats = 1), que são
 * para uso numa thread só.
 */
#ifndef SNAM_SLICE_H
#define SNAM_SLICE_H

#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

/* status.h não tem extern "C" próprio. */
#include "snam/status.h"

typedef struct snam_slice_vtx {
    double x, y, z;    /* aproximação em double do vértice transformado */
    double ex, ey, ez; /* cota do erro absoluto de cada coordenada */
} snam_slice_vtx;

typedef struct snam_slice_ctx {
    const float *v;       /* xyz intercalados, nverts·3 floats (do chamador) */
    size_t nverts;
    double m[3][4];       /* parte afim da transformação, linha a linha */
    int64_t scale_xy;
    snam_slice_vtx *tv;   /* cache do caminho rápido, um por vértice */
    /* estatística, só com count_stats = 1 (uma thread): quantas decisões
     * saíram do filtro e quantas foram para o caminho exato */
    int count_stats;
    unsigned long long n_fast, n_exact;
    /* testes: 1 desliga o caminho rápido (tudo em snam_num) */
    int force_exact;
} snam_slice_ctx;

/* m: 3×4 linha a linha, 12 doubles (m[4·i + 3] é a translação da linha i).
 * Copia m, não copia v. */
snam_status snam_slice_init(snam_slice_ctx *c, const float *v, size_t nverts,
                            const double *m, int64_t scale_xy);
void snam_slice_free(snam_slice_ctx *c);

/* Sinal exato de Z(i) − z: −1, 0 ou 1. */
int snam_slice_side(snam_slice_ctx *c, int i, float z);
/* Sinal exato de Z(i) − Z(j). */
int snam_slice_cmp_z(snam_slice_ctx *c, int i, int j);
/* XY do vértice i arredondados (empate para cima). */
snam_status snam_slice_vertex_xy(snam_slice_ctx *c, int i, int64_t out[2]);
/* Ponto de corte da aresta (a, b) com o plano z, arredondado uma vez.
 * Exige Za ≠ Zb. Simétrico em (a, b). */
snam_status snam_slice_edge_point(snam_slice_ctx *c, int a, int b, float z, int64_t out[2]);
/* Faixa em float que contém com certeza o Z de todos os vértices da face
 * (para escolher os planos candidatos; a decisão final é exata). */
void snam_slice_face_zrange(const snam_slice_ctx *c, const int idx[3], float *zlo, float *zhi);

/* Espelho do slice_facet() do Orca (modo horizontal = false). */
typedef enum { SNAM_FACET_NOSLICE = 0, SNAM_FACET_SLICING = 1, SNAM_FACET_CUTTING = 2 } snam_facet_type;
typedef enum { SNAM_EDGE_GENERAL = 0, SNAM_EDGE_TOP, SNAM_EDGE_BOTTOM, SNAM_EDGE_HORIZONTAL } snam_edge_type;

typedef struct snam_slice_line {
    int64_t a[2], b[2];
    int a_id, b_id;           /* vértice da malha em cada ponta, ou −1 */
    int edge_a_id, edge_b_id; /* aresta da malha em cada ponta, ou −1 */
    snam_edge_type edge_type;
} snam_slice_line;

/* Vértice mais baixo da face, com o mesmo desempate do Orca
 * (1 se empata com o mínimo, senão 2, senão 0). */
int snam_slice_lowest(snam_slice_ctx *c, const int idx[3]);
/* 1 se os três vértices têm exatamente o mesmo Z (face horizontal). */
int snam_slice_is_horizontal(snam_slice_ctx *c, const int idx[3]);

/* idx: vértices da face; edge_ids: arestas (k → aresta k, k+1).
 * Devolve o tipo e preenche *out quando não é NOSLICE. Em erro do SNAM
 * (memória, limite), devolve NOSLICE e grava o status em *st. */
snam_facet_type snam_slice_facet(snam_slice_ctx *c, float z, const int idx[3], const int edge_ids[3],
                                 int lowest, snam_slice_line *out, snam_status *st);

#ifdef __cplusplus
}
#endif

#endif
