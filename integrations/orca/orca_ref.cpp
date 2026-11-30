/*
 * Caminho em float do OrcaSlicer (ver orca_ref.hpp). Compile com
 * -DORCA_REF_NS=orca_plain ou -DORCA_REF_NS=orca_fma.
 *
 * Adaptado de OrcaSlicer, src/libslic3r/TriangleMeshSlicer.cpp (AGPL-3.0).
 */
#include "orca_ref.hpp"

#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>

#ifndef ORCA_REF_NS
#error "defina ORCA_REF_NS"
#endif

namespace ORCA_REF_NS {

using Vec3f       = Eigen::Matrix<float, 3, 1, Eigen::DontAlign>;
using Vec3d       = Eigen::Matrix<double, 3, 1, Eigen::DontAlign>;
using Transform3f = Eigen::Transform<float, 3, Eigen::Affine, Eigen::DontAlign>;
using Transform3d = Eigen::Transform<double, 3, Eigen::Affine, Eigen::DontAlign>;
using stl_vertex  = Vec3f;
using coord_t     = int64_t;

struct IPoint { coord_t x, y; int point_id = -1, edge_id = -1; };

/* transform_mesh_vertices_for_slicing() */
static std::vector<stl_vertex> transform(const orca_ref::Mesh &mesh, const Transform3d &trafo, double scaling_factor)
{
    const double s = 1. / scaling_factor;
    std::vector<stl_vertex> out(mesh.v.size() / 3);
    for (size_t i = 0; i < out.size(); ++i)
        out[i] = Vec3f(mesh.v[3 * i], mesh.v[3 * i + 1], mesh.v[3 * i + 2]);
    if (trafo.matrix() == Transform3d::Identity().matrix()) {
        for (stl_vertex &v : out) {
            v.x() *= float(s);
            v.y() *= float(s);
        }
    } else {
        auto t = trafo;
        t.prescale(Vec3d(s, s, 1.));
        auto tf = t.cast<float>();
        for (stl_vertex &v : out)
            v = tf * v;
    }
    return out;
}

/* slice_facet(), horizontal = false. 0 = NoSlice, 1 = Slicing, 2 = Cutting. */
static int slice_facet(float slice_z, const stl_vertex *vertices, const int *indices, const int *edge_ids,
                       int idx_vertex_lowest, orca_ref::Line &line_out)
{
    IPoint points[3];
    size_t num_points     = 0;
    auto   point_on_layer = size_t(-1);
    for (int j = 0; j < 3; ++j) {
        int               edge_id;
        const stl_vertex *a, *b;
        int               a_id, b_id;
        {
            int k   = (idx_vertex_lowest + j) % 3;
            int l   = (k + 1) % 3;
            edge_id = edge_ids[k];
            a_id    = indices[k];
            a       = vertices + k;
            b_id    = indices[l];
            b       = vertices + l;
        }
        if (a->z() == slice_z && b->z() == slice_z) {
            const stl_vertex &v0 = vertices[0];
            const stl_vertex &v1 = vertices[1];
            const stl_vertex &v2 = vertices[2];
            bool third_below = v0.z() < slice_z || v1.z() < slice_z || v2.z() < slice_z;
            int  result      = third_below ? 1 : 2;
            if (third_below) {
                line_out.edge_type = 1;
                std::swap(a, b);
                std::swap(a_id, b_id);
            } else
                line_out.edge_type = 2;
            line_out.a[0] = coord_t(a->x());
            line_out.a[1] = coord_t(a->y());
            line_out.b[0] = coord_t(b->x());
            line_out.b[1] = coord_t(b->y());
            line_out.a_id = a_id;
            line_out.b_id = b_id;
            line_out.edge_a_id = line_out.edge_b_id = -1;
            return result;
        }
        if (a->z() == slice_z) {
            if (point_on_layer == size_t(-1) || points[point_on_layer].point_id != a_id) {
                point_on_layer = num_points;
                IPoint &point  = points[num_points++];
                point.x        = coord_t(a->x());
                point.y        = coord_t(a->y());
                point.point_id = a_id;
            }
        } else if (b->z() == slice_z) {
            if (point_on_layer == size_t(-1) || points[point_on_layer].point_id != b_id) {
                point_on_layer = num_points;
                IPoint &point  = points[num_points++];
                point.x        = coord_t(b->x());
                point.y        = coord_t(b->y());
                point.point_id = b_id;
            }
        } else if ((a->z() < slice_z && b->z() > slice_z) || (b->z() < slice_z && a->z() > slice_z)) {
            if (a_id > b_id) {
                std::swap(a_id, b_id);
                std::swap(a, b);
            }
            IPoint &point = points[num_points];
            double  t     = (double(slice_z) - double(b->z())) / (double(a->z()) - double(b->z()));
            if (t <= 0.) {
                if (point_on_layer == size_t(-1) || points[point_on_layer].point_id != a_id) {
                    point.x        = coord_t(a->x());
                    point.y        = coord_t(a->y());
                    point_on_layer = num_points++;
                    point.point_id = a_id;
                }
            } else if (t >= 1.) {
                if (point_on_layer == size_t(-1) || points[point_on_layer].point_id != b_id) {
                    point.x        = coord_t(b->x());
                    point.y        = coord_t(b->y());
                    point_on_layer = num_points++;
                    point.point_id = b_id;
                }
            } else {
                point.x       = coord_t(floor(double(b->x()) + (double(a->x()) - double(b->x())) * t + 0.5));
                point.y       = coord_t(floor(double(b->y()) + (double(a->y()) - double(b->y())) * t + 0.5));
                point.edge_id = edge_id;
                ++num_points;
            }
        }
    }
    if (num_points == 2) {
        line_out.edge_type = 0;
        line_out.a[0]      = points[1].x;
        line_out.a[1]      = points[1].y;
        line_out.b[0]      = points[0].x;
        line_out.b[1]      = points[0].y;
        line_out.a_id      = points[1].point_id;
        line_out.b_id      = points[0].point_id;
        line_out.edge_a_id = points[1].edge_id;
        line_out.edge_b_id = points[0].edge_id;
        return 1;
    }
    return 0;
}

/* slice_facet_at_zs(), em série e na ordem das faces. */
std::vector<orca_ref::Line> slice(const orca_ref::Mesh &mesh, const double m[3][4], double scaling_factor,
                                  const std::vector<float> &zs)
{
    Transform3d trafo = Transform3d::Identity();
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 4; ++j)
            trafo.matrix()(i, j) = m[i][j];
    const std::vector<stl_vertex> tv = transform(mesh, trafo, scaling_factor);
    std::vector<orca_ref::Line>   lines;
    const size_t                  nf = mesh.f.size() / 3;
    for (size_t fi = 0; fi < nf; ++fi) {
        const int *indices = &mesh.f[3 * fi];
        int        edge_ids[3] = { int(3 * fi), int(3 * fi + 1), int(3 * fi + 2) };
        stl_vertex vertices[3] { tv[indices[0]], tv[indices[1]], tv[indices[2]] };
        const float min_z = fminf(vertices[0].z(), fminf(vertices[1].z(), vertices[2].z()));
        const float max_z = fmaxf(vertices[0].z(), fmaxf(vertices[1].z(), vertices[2].z()));
        auto min_layer = std::lower_bound(zs.begin(), zs.end(), min_z);
        auto max_layer = std::upper_bound(min_layer, zs.end(), max_z);
        int  idx_vertex_lowest = (vertices[1].z() == min_z) ? 1 : ((vertices[2].z() == min_z) ? 2 : 0);
        for (auto it = min_layer; it != max_layer; ++it) {
            orca_ref::Line il;
            if (min_z != max_z && slice_facet(*it, vertices, indices, edge_ids, idx_vertex_lowest, il) == 1) {
                il.face  = int(fi);
                il.layer = int(it - zs.begin());
                lines.push_back(il);
            }
        }
    }
    return lines;
}

} // namespace ORCA_REF_NS
