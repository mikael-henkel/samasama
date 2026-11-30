/*
 * Conferência de ponta a ponta dentro do próprio OrcaSlicer: chama o
 * slice_mesh() real (TriangleMeshSlicer.cpp com o patch, mais make_loops)
 * num .obj, com o objeto inclinado `ângulo` graus em X e erguido 20 mm,
 * e imprime polígonos, pontos, área total e um hash das coordenadas.
 * Rode duas vezes, com e sem SNAM_EXACT_SLICE=1. Compilado por check_orca.sh.
 *
 * Uso: orca_slice_check modelo.obj [ângulo]
 */
#include "libslic3r/TriangleMeshSlicer.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/Polygon.hpp"
#include <cstdio>
#include <fstream>
#include <sstream>
using namespace Slic3r;
int main(int argc, char **argv) {
    indexed_triangle_set its;
    std::ifstream in(argv[1]); std::string line;
    while (std::getline(in, line)) { std::istringstream ss(line); std::string t; ss >> t;
        if (t == "v") { float x, y, z; ss >> x >> y >> z; its.vertices.emplace_back(x, y, z); }
        else if (t == "f") { std::vector<int> p; std::string k; while (ss >> k) p.push_back(std::atoi(k.c_str()) - 1);
            for (size_t i = 1; i + 1 < p.size(); ++i) its.indices.emplace_back(p[0], p[i], p[i + 1]); } }
    MeshSlicingParams params;
    double ang = argc > 2 ? std::atof(argv[2]) : 0;
    params.trafo = Transform3d::Identity();
    params.trafo.rotate(Eigen::AngleAxisd(ang * M_PI / 180, Vec3d::UnitX()));
    params.trafo.pretranslate(Vec3d(0, 0, 20));
    std::vector<float> zs; for (int k = 1; k < 400; ++k) zs.push_back(float(0.2 * k - 0.1));
    auto layers = slice_mesh(its, zs, params, [] {});
    size_t np = 0, pts = 0; double area = 0; unsigned long long h = 1469598103934665603ull;
    for (auto &L : layers) for (auto &p : L) { np++; pts += p.points.size(); area += p.area();
        for (auto &q : p.points) { int64_t w[2] = { q.x(), q.y() }; auto *c = (unsigned char *)w; for (int i = 0; i < 16; ++i) h = (h ^ c[i]) * 1099511628211ull; } }
    std::printf("polígonos %zu, pontos %zu, área total %.6f mm², hash %016llx\n", np, pts, area * SCALING_FACTOR * SCALING_FACTOR, h);
}
