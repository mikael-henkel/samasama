/*
 * O caminho em float do OrcaSlicer, isolado para comparação.
 *
 * Adaptado de src/libslic3r/TriangleMeshSlicer.cpp do OrcaSlicer (commit
 * d2f99d04, AGPL-3.0): transform_mesh_vertices_for_slicing(),
 * slice_facet() com horizontal = false e o laço de slice_facet_at_zs().
 * Só os tipos foram trocados por structs simples; as contas são as mesmas,
 * com os mesmos tipos (float, double, Eigen).
 *
 * orca_ref.cpp inclui este arquivo; o CMake compila duas vezes, com e sem
 * FMA, para medir quanto a saída do Orca depende do compilador.
 */
#pragma once

#include <cstdint>
#include <vector>

namespace orca_ref {

struct Line {
    int64_t a[2], b[2];
    int a_id, b_id, edge_a_id, edge_b_id;
    int edge_type; /* 0 general, 1 top, 2 bottom */
    int face, layer;
};

struct Mesh {
    std::vector<float> v; /* xyz */
    std::vector<int> f;   /* 3 por face */
};

}

#define ORCA_REF_DECL(ns)                                                                          \
    namespace ns {                                                                                 \
    std::vector<orca_ref::Line> slice(const orca_ref::Mesh &mesh, const double m[3][4],            \
                                      double scaling_factor, const std::vector<float> &zs);       \
    }

ORCA_REF_DECL(orca_plain)
ORCA_REF_DECL(orca_fma)
