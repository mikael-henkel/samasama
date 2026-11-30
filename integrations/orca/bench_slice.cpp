/*
 * Fatiamento do OrcaSlicer: float (como o Orca faz) contra SNAM exato.
 *
 * Para cada modelo e cada transformação do objeto:
 *   - fatia com o código do Orca (orca_ref.cpp), compilado sem FMA;
 *   - fatia com o mesmo código compilado com FMA (-march=x86-64-v3,
 *     -ffp-contract=fast), como num build com outras flags ou outra CPU;
 *   - fatia com snam_slice (exato, um arredondamento por coordenada).
 * Compara segmento a segmento (mesma face, mesmo plano):
 *   - topologia: segmentos que só um lado produz, ou com outra
 *     classificação (vértice no plano, aresta no plano, tipo);
 *   - geometria: pontas diferentes e o maior desvio, em unidades do Orca
 *     (1 unidade = SCALING_FACTOR mm = 1 nm);
 *   - segmentos de comprimento zero (o FIXME do slice_facet);
 *   - tempo de cada caminho e quantas decisões foram para o caminho exato.
 *
 * Uso: bench_slice [modelos .obj/.stl ...]   (sem argumentos: só os sintéticos)
 */
#include "orca_ref.hpp"
#include "snam_slice.h"

#include <algorithm>
#include <array>
#include <tuple>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using orca_ref::Line;
using orca_ref::Mesh;

static const double SCALING = 0.000001; /* SCALING_FACTOR_INTERNAL do Orca */
static const int64_t SCALE_XY = 1000000;

/* ---------- leitura de malhas ---------- */

static bool load_obj(const char *path, Mesh &m) {
    std::ifstream in(path);
    if (!in) return false;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream ss(line);
        std::string tag;
        ss >> tag;
        if (tag == "v") {
            float x, y, z;
            ss >> x >> y >> z;
            m.v.push_back(x); m.v.push_back(y); m.v.push_back(z);
        } else if (tag == "f") {
            std::vector<int> poly;
            std::string tok;
            while (ss >> tok) poly.push_back(std::atoi(tok.c_str()) - 1);
            for (size_t k = 1; k + 1 < poly.size(); ++k) {
                m.f.push_back(poly[0]); m.f.push_back(poly[k]); m.f.push_back(poly[k + 1]);
            }
        }
    }
    return !m.f.empty();
}

static void add_stl_vertex(Mesh &m, const float *p) {
    m.v.push_back(p[0]); m.v.push_back(p[1]); m.v.push_back(p[2]);
    m.f.push_back(int(m.v.size() / 3 - 1));
}

/* STL: vértices iguais (bit a bit) viram um só, como o admesh faz. */
static void weld(Mesh &m) {
    const size_t n = m.v.size() / 3;
    std::vector<int> order(n);
    for (size_t i = 0; i < n; ++i) order[i] = int(i);
    auto key = [&](int i) { return std::make_tuple(m.v[3 * i], m.v[3 * i + 1], m.v[3 * i + 2]); };
    std::sort(order.begin(), order.end(), [&](int a, int b) { return key(a) < key(b); });
    std::vector<int> remap(n);
    std::vector<float> nv;
    for (size_t k = 0; k < n; ++k) {
        if (k == 0 || key(order[k]) != key(order[k - 1])) {
            nv.push_back(m.v[3 * order[k]]); nv.push_back(m.v[3 * order[k] + 1]); nv.push_back(m.v[3 * order[k] + 2]);
        }
        remap[order[k]] = int(nv.size() / 3 - 1);
    }
    for (int &i : m.f) i = remap[i];
    m.v.swap(nv);
}

static bool load_stl(const char *path, Mesh &m) {
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    std::vector<char> buf((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    if (buf.size() >= 84) {
        uint32_t nt;
        std::memcpy(&nt, buf.data() + 80, 4);
        if (84 + size_t(nt) * 50 == buf.size()) {
            for (uint32_t t = 0; t < nt; ++t) {
                const char *p = buf.data() + 84 + size_t(t) * 50 + 12;
                for (int k = 0; k < 3; ++k) {
                    float xyz[3];
                    std::memcpy(xyz, p + 12 * k, 12);
                    add_stl_vertex(m, xyz);
                }
            }
            weld(m);
            return nt > 0;
        }
    }
    std::istringstream ss(std::string(buf.begin(), buf.end()));
    std::string tok;
    while (ss >> tok) {
        if (tok == "vertex") {
            float xyz[3];
            ss >> xyz[0] >> xyz[1] >> xyz[2];
            add_stl_vertex(m, xyz);
        }
    }
    weld(m);
    return !m.f.empty();
}

/* ---------- modelos sintéticos ---------- */

/* Caixa [x0,x1]×[y0,y1]×[z0,z1] fechada, 12 triângulos. */
static void add_box(Mesh &m, float x0, float y0, float z0, float x1, float y1, float z1) {
    int b = int(m.v.size() / 3);
    float c[8][3] = { { x0, y0, z0 }, { x1, y0, z0 }, { x1, y1, z0 }, { x0, y1, z0 },
                      { x0, y0, z1 }, { x1, y0, z1 }, { x1, y1, z1 }, { x0, y1, z1 } };
    for (auto &p : c) { m.v.push_back(p[0]); m.v.push_back(p[1]); m.v.push_back(p[2]); }
    int f[12][3] = { { 0, 2, 1 }, { 0, 3, 2 }, { 4, 5, 6 }, { 4, 6, 7 }, { 0, 1, 5 }, { 0, 5, 4 },
                     { 1, 2, 6 }, { 1, 6, 5 }, { 2, 3, 7 }, { 2, 7, 6 }, { 3, 0, 4 }, { 3, 4, 7 } };
    for (auto &t : f) for (int k : t) m.f.push_back(b + k);
}

/* Escada como sai de um CAD: degraus de 0,2 mm cujos topos caem no meio das
 * camadas (onde o Orca corta), com o modelo exportado em z ∈ [−5, …]. */
static Mesh make_stairs() {
    Mesh m;
    for (int k = 0; k < 40; ++k) {
        float z1 = float(-5.0 + 0.3 + 0.2 * k);
        add_box(m, float(1.7 * k), 0.f, -5.f, float(1.7 * (k + 1)), 12.5f, z1);
    }
    return m;
}

/* Cilindro facetado (furo de parafuso, pino): 256 lados, raio 7,3 mm. */
static Mesh make_cylinder() {
    Mesh m;
    const int n = 256;
    const double r = 7.3, h = 10.0;
    for (int i = 0; i < n; ++i) {
        double a = 2 * M_PI * i / n;
        float x = float(r * std::cos(a)), y = float(r * std::sin(a));
        m.v.insert(m.v.end(), { x, y, 0.f, x, y, float(h) });
    }
    int c0 = int(m.v.size() / 3);
    m.v.insert(m.v.end(), { 0.f, 0.f, 0.f, 0.f, 0.f, float(h) });
    for (int i = 0; i < n; ++i) {
        int j = (i + 1) % n;
        int a0 = 2 * i, a1 = 2 * i + 1, b0 = 2 * j, b1 = 2 * j + 1;
        m.f.insert(m.f.end(), { a0, b0, b1, a0, b1, a1, c0, b0, a0, c0 + 1, a1, b1 });
    }
    return m;
}

/* ---------- transformações ---------- */

struct Trafo { const char *name; double m[3][4]; };

static void mat_mul(double out[3][4], const double a[3][3], const double t[3]) {
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) out[i][j] = a[i][j];
        out[i][3] = t[i];
    }
}

/* Como o Orca: o objeto vai para o centro em XY e encosta na mesa (z = 0). */
static void place(const Mesh &mesh, const double lin[3][3], double out[3][4]) {
    double lo[3] = { INFINITY, INFINITY, INFINITY }, hi[3] = { -INFINITY, -INFINITY, -INFINITY };
    for (size_t i = 0; i < mesh.v.size() / 3; ++i)
        for (int a = 0; a < 3; ++a) {
            double s = 0;
            for (int j = 0; j < 3; ++j) s += lin[a][j] * double(mesh.v[3 * i + j]);
            lo[a] = std::min(lo[a], s);
            hi[a] = std::max(hi[a], s);
        }
    double t[3] = { -0.5 * (lo[0] + hi[0]), -0.5 * (lo[1] + hi[1]), -lo[2] };
    mat_mul(out, lin, t);
}

static std::vector<Trafo> trafos_for(const Mesh &mesh) {
    std::vector<Trafo> v;
    const double I[3][3] = { { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } };
    double c = std::cos(30 * M_PI / 180), s = std::sin(30 * M_PI / 180);
    const double Rz[3][3] = { { c, -s, 0 }, { s, c, 0 }, { 0, 0, 1 } };
    const double S[3][3] = { { 1.13, 0, 0 }, { 0, 1.13, 0 }, { 0, 0, 1.13 } };
    double c2 = std::cos(17 * M_PI / 180), s2 = std::sin(17 * M_PI / 180);
    const double Rx[3][3] = { { 1, 0, 0 }, { 0, c2, -s2 }, { 0, s2, c2 } };
    Trafo t;
    t.name = "centrado";     place(mesh, I, t.m);  v.push_back(t);
    t.name = "girado 30° Z"; place(mesh, Rz, t.m); v.push_back(t);
    t.name = "escala 1,13";  place(mesh, S, t.m);  v.push_back(t);
    t.name = "inclinado 17° X"; place(mesh, Rx, t.m); v.push_back(t);
    return v;
}

/* Camadas: 0,2 mm; o Orca corta no meio de cada camada. */
static std::vector<float> layer_zs(const Mesh &mesh, const double m[3][4]) {
    double hi = -INFINITY;
    for (size_t i = 0; i < mesh.v.size() / 3; ++i) {
        double z = m[2][3];
        for (int j = 0; j < 3; ++j) z += m[2][j] * double(mesh.v[3 * i + j]);
        hi = std::max(hi, z);
    }
    std::vector<float> zs;
    for (int k = 1; 0.2 * k - 0.1 < hi; ++k) zs.push_back(float(0.2 * k - 0.1));
    return zs;
}

/* ---------- caminho exato ---------- */

static std::vector<Line> slice_exact(const Mesh &mesh, const double m[3][4], const std::vector<float> &zs,
                                     unsigned long long *n_fast, unsigned long long *n_exact) {
    snam_slice_ctx c;
    if (snam_slice_init(&c, mesh.v.data(), mesh.v.size() / 3, &m[0][0], SCALE_XY) != SNAM_OK) {
        std::fprintf(stderr, "snam_slice_init falhou\n");
        std::exit(1);
    }
    c.count_stats = 1;
    std::vector<Line> lines;
    const size_t nf = mesh.f.size() / 3;
    for (size_t fi = 0; fi < nf; ++fi) {
        const int *idx = &mesh.f[3 * fi];
        int edge_ids[3] = { int(3 * fi), int(3 * fi + 1), int(3 * fi + 2) };
        float zlo, zhi;
        snam_slice_face_zrange(&c, idx, &zlo, &zhi);
        auto lo = std::lower_bound(zs.begin(), zs.end(), zlo);
        auto hi = std::upper_bound(lo, zs.end(), zhi);
        if (lo == hi || snam_slice_is_horizontal(&c, idx)) continue;
        int lowest = snam_slice_lowest(&c, idx);
        for (auto it = lo; it != hi; ++it) {
            snam_slice_line sl;
            snam_status st;
            if (snam_slice_facet(&c, *it, idx, edge_ids, lowest, &sl, &st) == SNAM_FACET_SLICING) {
                Line l;
                std::memcpy(l.a, sl.a, sizeof l.a);
                std::memcpy(l.b, sl.b, sizeof l.b);
                l.a_id = sl.a_id; l.b_id = sl.b_id;
                l.edge_a_id = sl.edge_a_id; l.edge_b_id = sl.edge_b_id;
                l.edge_type = int(sl.edge_type);
                l.face = int(fi);
                l.layer = int(it - zs.begin());
                lines.push_back(l);
            } else if (st != SNAM_OK) {
                std::fprintf(stderr, "snam_slice_facet: %s\n", snam_status_str(st));
                std::exit(1);
            }
        }
    }
    *n_fast = c.n_fast;
    *n_exact = c.n_exact;
    snam_slice_free(&c);
    return lines;
}

/* ---------- comparação ---------- */

struct Diff {
    size_t only_a = 0, only_b = 0, topo = 0, both = 0;
    size_t ends_diff = 0; /* pontas com coordenada diferente */
    int64_t max_dev = 0;
};

static Diff compare(const std::vector<Line> &A, const std::vector<Line> &B) {
    Diff d;
    size_t i = 0, j = 0;
    auto key = [](const Line &l) { return std::make_pair(l.face, l.layer); };
    while (i < A.size() || j < B.size()) {
        if (j == B.size() || (i < A.size() && key(A[i]) < key(B[j]))) { d.only_a++; i++; continue; }
        if (i == A.size() || key(B[j]) < key(A[i])) { d.only_b++; j++; continue; }
        const Line &a = A[i++], &b = B[j++];
        if (a.edge_type != b.edge_type || a.a_id != b.a_id || a.b_id != b.b_id || a.edge_a_id != b.edge_a_id ||
            a.edge_b_id != b.edge_b_id) {
            d.topo++;
            continue;
        }
        d.both++;
        for (int e = 0; e < 2; ++e) {
            const int64_t *p = e ? a.b : a.a, *q = e ? b.b : b.a;
            int64_t dev = std::max(std::llabs(p[0] - q[0]), std::llabs(p[1] - q[1]));
            if (dev) d.ends_diff++;
            d.max_dev = std::max(d.max_dev, dev);
        }
    }
    return d;
}

static size_t zero_len(const std::vector<Line> &L) {
    size_t n = 0;
    for (const Line &l : L) n += (l.a[0] == l.b[0] && l.a[1] == l.b[1]);
    return n;
}

template <class F> static double time_ms(F f, int reps) {
    double best = 1e300;
    for (int r = 0; r < reps; ++r) {
        auto t0 = std::chrono::steady_clock::now();
        f();
        auto t1 = std::chrono::steady_clock::now();
        best = std::min(best, std::chrono::duration<double, std::milli>(t1 - t0).count());
    }
    return best;
}

static uint64_t h_exact = 1469598103934665603ull, h_orca = 1469598103934665603ull;
static void hash_lines(uint64_t &h, const std::vector<Line> &L) {
    for (const Line &l : L) {
        int64_t w[10] = { l.a[0], l.a[1], l.b[0], l.b[1], l.a_id, l.b_id, l.edge_a_id, l.edge_b_id, l.edge_type, l.layer };
        const unsigned char *p = reinterpret_cast<const unsigned char *>(w);
        for (size_t k = 0; k < sizeof w; ++k) h = (h ^ p[k]) * 1099511628211ull;
    }
}

static void run(const char *name, const Mesh &mesh, int reps) {
    for (const Trafo &t : trafos_for(mesh)) {
        std::vector<float> zs = layer_zs(mesh, t.m);
        std::vector<Line> plain = orca_plain::slice(mesh, t.m, SCALING, zs);
        std::vector<Line> fma = orca_fma::slice(mesh, t.m, SCALING, zs);
        unsigned long long nf = 0, ne = 0;
        std::vector<Line> ex = slice_exact(mesh, t.m, zs, &nf, &ne);
        Diff dx = compare(plain, ex), df = compare(plain, fma);
        hash_lines(h_exact, ex);
        hash_lines(h_orca, plain);
        double t_orca = time_ms([&] { (void)orca_plain::slice(mesh, t.m, SCALING, zs); }, reps);
        double t_ex = time_ms([&] { unsigned long long a, b; (void)slice_exact(mesh, t.m, zs, &a, &b); }, reps);
        std::printf("| %s | %s | %zu | %zu | %zu+%zu+%zu | %.1f%% | %lld | %zu | %zu / %zu | %.2f | %.2f | %.4f%% |\n",
                    name, t.name, mesh.f.size() / 3, plain.size(), dx.only_a, dx.only_b, dx.topo,
                    plain.empty() ? 0.0 : 100.0 * double(dx.ends_diff) / double(2 * dx.both), (long long)dx.max_dev,
                    df.ends_diff + df.only_a + df.only_b + df.topo, zero_len(plain), zero_len(ex), t_orca, t_ex,
                    nf + ne ? 100.0 * double(ne) / double(nf + ne) : 0.0);
        std::fflush(stdout);
    }
}

int main(int argc, char **argv) {
    std::printf("| modelo | posição | faces | segmentos | topologia ≠ (só Orca+só exato+outra) | pontas ≠ | desvio máx (nm) "
                "| float sem×com FMA ≠ | comprimento zero Orca / exato | Orca ms | exato ms | caminho exato |\n");
    std::printf("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n");
    run("escada (CAD em z=−5)", make_stairs(), 5);
    run("cilindro 256 lados", make_cylinder(), 5);
    for (int i = 1; i < argc; ++i) {
        Mesh m;
        const char *p = argv[i];
        size_t n = std::strlen(p);
        bool ok = (n > 4 && (std::strcmp(p + n - 4, ".obj") == 0)) ? load_obj(p, m) : load_stl(p, m);
        if (!ok) { std::fprintf(stderr, "não li %s\n", p); continue; }
        const char *base = std::strrchr(p, '/');
        run(base ? base + 1 : p, m, 3);
    }
    /* Para comparar builds: o hash do exato não pode mudar com as flags. */
    std::printf("\nhash exato %016llx, hash Orca (este build, sem FMA) %016llx\n", (unsigned long long)h_exact,
                (unsigned long long)h_orca);
    return 0;
}
