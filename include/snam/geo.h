/*
 * SNAM — geometria de grades triangulares.
 *
 * Um triângulo (A, B, C) subdividido no nível L tem N = 2^L segmentos por
 * lado. O vértice (i, j), com 0 ≤ j ≤ i ≤ N, tem pesos baricêntricos
 *   u = (i - j)/N,  v = j/N,  peso de A = 1 - i/N.
 * Um mapa afim T preserva essas combinações; por isso basta transformar os
 * três cantos e interpolar no espaço de saída.
 */
#ifndef SNAM_GEO_H
#define SNAM_GEO_H

#include <stddef.h>
#include <stdint.h>
#include "snam/num.h"

typedef struct { snam_num x, y; } snam_pt;   /* ponto exato */
typedef struct { double x, y; } snam_pt64;

enum { SNAM_TRI_MAX_LEVEL = 30, SNAM_TRI_U32_MAX_LEVEL = 16 };

/* Contagens da grade. Retornam zero para nível acima de SNAM_TRI_MAX_LEVEL. */
uint64_t snam_tri_vertex_count(unsigned level); /* (N+1)(N+2)/2 */
uint64_t snam_tri_face_count(unsigned level);   /* 4^L */
uint64_t snam_tri_index_count(unsigned level);  /* 3·4^L */
/* Índice linear do vértice (i, j), com j <= i <= 2^SNAM_TRI_MAX_LEVEL. */
static inline uint64_t snam_tri_vertex_id(uint64_t i, uint64_t j) { return i * (i + 1) / 2 + j; }

void snam_pt_init(snam_pt *p);
void snam_pt_clear(snam_pt *p);

/* Triângulo equilátero de lado s com A na origem: A=(0,0) B=(s,0) C=(s/2, s·√3/2). */
snam_status snam_tri_equilateral(snam_pt out[3], const snam_num *side);

/* Vértice exato (i, j) da grade de nível L. Em caso de erro, preserva out. */
snam_status snam_tri_vertex_exact(snam_pt *out, const snam_pt corners[3],
                                  unsigned level, uint64_t i, uint64_t j);

/* Gera os vértices interpolando os cantos já transformados. O chamador
 * garante espaço para snam_tri_vertex_count(level) vértices. */
void snam_tri_vertices_f64(snam_pt64 *out, const snam_pt64 corners[3], unsigned level);

/* Gera os índices (3 por face, sentido anti-horário). Requer nível até
 * SNAM_TRI_U32_MAX_LEVEL e espaço para snam_tri_index_count(level) índices. */
void snam_tri_indices_u32(uint32_t *out, unsigned level);

/* Materializa vértices e/ou índices em buffers reutilizáveis do chamador.
 * Capacidades em elementos. Para omitir uma saída, passe NULL e zero para
 * ela. Os cantos já transformados só são necessários quando há vértices.
 * Os dois buffers de saída não podem se sobrepor.
 * Em caso de erro, nenhuma saída é modificada. Retorna SNAM_ERANGE quando
 * a contagem, o tamanho em bytes ou um índice não cabe no formato pedido. */
snam_status snam_tri_write_f64_u32(snam_pt64 *vertices, size_t vertex_capacity,
                                 const snam_pt64 corners[3], uint32_t *indices,
                                 size_t index_capacity, unsigned level);

/* Mapa afim exato 2D: (x, y) → (a·x + b·y + tx, c·x + d·y + ty). */
typedef struct { snam_num a, b, c, d, tx, ty; } snam_affine;
void snam_affine_init(snam_affine *t);
void snam_affine_clear(snam_affine *t);
snam_status snam_affine_apply(snam_pt *out, const snam_affine *t, const snam_pt *p);

#endif
