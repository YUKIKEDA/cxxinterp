// SPDX-License-Identifier: Apache-2.0
/// @file qhull_delaunay.cpp
/// @brief Reentrant Qhull (libqhull_r) Delaunay triangulation backend with affine-rank diagnostics.

#include "cxxinterp/scattered/delaunay.hpp"

#include <libqhull_r/qhull_ra.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <numeric>
#include <ranges>
#include <type_traits>
#include <vector>

namespace cxxinterp::detail
{

    static_assert(std::is_same_v<coordT, double>, "Qhull coordT must be double");

    namespace
    {

        struct NullFileSink
        {
            std::FILE* fp = nullptr;

            NullFileSink() noexcept
            {
#ifdef _WIN32
                fp = std::fopen("NUL", "w");
#else
                fp = std::fopen("/dev/null", "w");
#endif
            }

            ~NullFileSink() noexcept
            {
                if (fp != nullptr)
                {
                    (void)std::fclose(fp);
                }
            }

            NullFileSink(const NullFileSink&) = delete;
            NullFileSink& operator=(const NullFileSink&) = delete;
            NullFileSink(NullFileSink&&) = delete;
            NullFileSink& operator=(NullFileSink&&) = delete;
        };

        [[nodiscard]] std::FILE* shared_null_file() noexcept
        {
            static const NullFileSink sink{};
            return sink.fp;
        }

        struct QhullGuard
        {
            qhT* qh = nullptr;

            explicit QhullGuard(qhT* q) noexcept : qh(q) {}

            ~QhullGuard() noexcept
            {
                if (qh != nullptr)
                {
                    qh_freeqhull(qh, False);
                    int curlong = 0;
                    int totlong = 0;
                    qh_memfreeshort(qh, &curlong, &totlong);
                }
            }

            QhullGuard(const QhullGuard&) = delete;
            QhullGuard& operator=(const QhullGuard&) = delete;
            QhullGuard(QhullGuard&&) = delete;
            QhullGuard& operator=(QhullGuard&&) = delete;
        };

        [[nodiscard]] std::uint64_t hash_flat_point(const double* coords, std::size_t dim) noexcept
        {
            std::uint64_t h = 0x9e3779b97f4a7c15ULL;
            for (std::size_t d = 0U; d < dim; ++d)
            {
                auto x = std::bit_cast<std::uint64_t>(coords[d] + 0.0);
                x = (x ^ (x >> 30U)) * 0xbf58476d1ce4e5b9ULL;
                x = (x ^ (x >> 27U)) * 0x94d049bb133111ebULL;
                x = x ^ (x >> 31U);
                h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6U) + (h >> 2U);
            }
            return h;
        }

        [[nodiscard]] bool flat_points_equal(const double* pa, const double* pb, std::size_t dim) noexcept
        {
            for (std::size_t d = 0U; d < dim; ++d)
            {
                if (std::bit_cast<std::uint64_t>(pa[d] + 0.0) != std::bit_cast<std::uint64_t>(pb[d] + 0.0))
                {
                    return false;
                }
            }
            return true;
        }

        [[nodiscard]] std::vector<std::uint32_t> deduplicate_flat_points(
            const double* coords, std::size_t n_points, std::size_t dim
        )
        {
            const std::size_t cap = std::max<std::size_t>(16U, std::bit_ceil(n_points * 2U));
            const std::size_t mask = cap - 1U;
            std::vector<std::uint32_t> table(cap, k_no_neighbor);
            std::vector<std::uint32_t> first_orig_idx;
            first_orig_idx.reserve(n_points);

            for (std::size_t i = 0U; i < n_points; ++i)
            {
                const double* pi = coords + (i * dim);
                std::size_t slot = static_cast<std::size_t>(hash_flat_point(pi, dim)) & mask;
                for (;;)
                {
                    const std::uint32_t cur = table[slot];
                    if (cur == k_no_neighbor)
                    {
                        const auto idx = static_cast<std::uint32_t>(i);
                        table[slot] = idx;
                        first_orig_idx.push_back(idx);
                        break;
                    }
                    const double* pc = coords + (static_cast<std::size_t>(cur) * dim);
                    if (flat_points_equal(pc, pi, dim))
                    {
                        break;
                    }
                    slot = (slot + 1U) & mask;
                }
            }
            return first_orig_idx;
        }

        /// @brief Computes affine dimension via pivoted Modified Gram-Schmidt on shifted unique points.
        [[nodiscard]] std::size_t estimate_affine_dim(
            const std::vector<double>& unique_coords, std::size_t m, std::size_t dim
        )
        {
            std::vector<double> residual(m * dim, 0.0);
            const double* origin = unique_coords.data();
            double max_norm_sq = 0.0;
            for (std::size_t i = 1U; i < m; ++i)
            {
                double n2 = 0.0;
                for (std::size_t d = 0U; d < dim; ++d)
                {
                    const double diff = unique_coords[(i * dim) + d] - origin[d];
                    residual[(i * dim) + d] = diff;
                    n2 += diff * diff;
                }
                max_norm_sq = std::max(max_norm_sq, n2);
            }
            if (!(max_norm_sq > 0.0))
            {
                return 0U;
            }
            const double max_spread = std::sqrt(max_norm_sq);
            const double tol_sq = (1.0e-12 * max_spread) * (1.0e-12 * max_spread);

            std::vector<double> basis(dim, 0.0);
            for (std::size_t r = 0U; r < dim; ++r)
            {
                std::size_t pivot = 0U;
                double best_sq = -1.0;
                for (std::size_t i = 1U; i < m; ++i)
                {
                    double n2 = 0.0;
                    for (std::size_t d = 0U; d < dim; ++d)
                    {
                        const double v = residual[(i * dim) + d];
                        n2 += v * v;
                    }
                    if (n2 > best_sq)
                    {
                        best_sq = n2;
                        pivot = i;
                    }
                }
                if (!(best_sq > tol_sq))
                {
                    return r;
                }
                const double inv_norm = 1.0 / std::sqrt(best_sq);
                for (std::size_t d = 0U; d < dim; ++d)
                {
                    basis[d] = residual[(pivot * dim) + d] * inv_norm;
                }
                for (std::size_t i = 1U; i < m; ++i)
                {
                    double dot = 0.0;
                    for (std::size_t d = 0U; d < dim; ++d)
                    {
                        dot += residual[(i * dim) + d] * basis[d];
                    }
                    for (std::size_t d = 0U; d < dim; ++d)
                    {
                        residual[(i * dim) + d] -= dot * basis[d];
                    }
                }
            }
            return dim;
        }

        [[nodiscard]] DelaunayTriangulation triangulate_1d(
            const std::vector<double>& unique_coords, const std::vector<std::uint32_t>& first_orig_idx
        )
        {
            const std::size_t m = first_orig_idx.size();
            std::vector<std::size_t> order(m);
            std::ranges::iota(order, std::size_t{0});
            std::ranges::sort(order, [&](std::size_t a, std::size_t b) noexcept {
                return unique_coords[a] < unique_coords[b];
            });
            const std::size_t n_simplices = m - 1U;
            DelaunayTriangulation out;
            out.simplices.resize(n_simplices * 2U);
            out.neighbors.resize(n_simplices * 2U);
            for (std::size_t s = 0U; s < n_simplices; ++s)
            {
                out.simplices[2U * s] = first_orig_idx[order[s]];
                out.simplices[(2U * s) + 1U] = first_orig_idx[order[s + 1U]];
                // Neighbor opposite vertex 0 (left) is simplex s + 1; opposite vertex 1 (right) is s - 1.
                out.neighbors[2U * s] = (s + 1U < n_simplices) ? static_cast<std::uint32_t>(s + 1U) : k_no_neighbor;
                out.neighbors[(2U * s) + 1U] = (s > 0U) ? static_cast<std::uint32_t>(s - 1U) : k_no_neighbor;
            }
            return out;
        }

    }  // namespace

    std::expected<DelaunayTriangulation, InterpolateError> triangulate_delaunay(
        std::span<const double> points_row_major, std::size_t n_points, std::size_t dim
    )
    {
        if (dim == 0U)
        {
            return DelaunayTriangulation{};
        }
        if (n_points < dim + 1U)
        {
            return std::unexpected(InterpolateError::insufficient_points(dim + 1U, n_points));
        }

        // Deduplicate identical points via a single-allocation flat hash table, preserving first index.
        const std::vector<std::uint32_t> first_orig_idx =
            deduplicate_flat_points(points_row_major.data(), n_points, dim);

        const std::size_t m = first_orig_idx.size();
        if (m < dim + 1U)
        {
            return std::unexpected(InterpolateError::insufficient_points(dim + 1U, m));
        }

        std::vector<double> unique_coords(m * dim);
        for (std::size_t u = 0U; u < m; ++u)
        {
            const double* src = points_row_major.data() + (static_cast<std::size_t>(first_orig_idx[u]) * dim);
            double* dst = unique_coords.data() + (u * dim);
            for (std::size_t d = 0U; d < dim; ++d)
            {
                dst[d] = src[d] + 0.0;
            }
        }

        if (dim == 1U)
        {
            return triangulate_1d(unique_coords, first_orig_idx);
        }

        const std::size_t affine_dim = estimate_affine_dim(unique_coords, m, dim);
        if (affine_dim < dim)
        {
            return std::unexpected(InterpolateError::lower_dimensional(affine_dim));
        }

        std::FILE* err_fp = shared_null_file();
        qhT qh_state{};
        qhT* qh = &qh_state;
        qh_zero(qh, err_fp);
        const QhullGuard guard{qh};

        const char* flags_str = (dim <= 3U) ? "qhull d Qt Qbb Qc Qz Q12" : "qhull d Qt Qbb Qc Qx Q12";
        std::vector<char> flags(flags_str, flags_str + std::strlen(flags_str) + 1U);

        const int exitcode = qh_new_qhull(
            qh, static_cast<int>(dim), static_cast<int>(m), unique_coords.data(), False, flags.data(), nullptr, err_fp
        );

        if (exitcode != 0)
        {
            if (exitcode == qh_ERRmem)
            {
                return std::unexpected(InterpolateError::allocation_failed(0U));
            }
            if (exitcode == qh_ERRsingular || exitcode == qh_ERRinput)
            {
                return std::unexpected(InterpolateError::lower_dimensional(dim - 1U));
            }
            return std::unexpected(InterpolateError::numerical_limit());
        }

        const int expected_verts = static_cast<int>(dim + 1U);
        const int num_unique = static_cast<int>(m);
        std::vector<std::uint32_t> facet_to_simplex(static_cast<std::size_t>(qh->facet_id) + 1U, k_no_neighbor);
        std::vector<const facetT*> valid_facets;
        valid_facets.reserve(static_cast<std::size_t>(qh->num_facets));

        for (facetT* facet = qh->facet_list; facet != nullptr && facet->next != nullptr; facet = facet->next)
        {
            if (facet->upperdelaunay != 0U)
            {
                continue;
            }
            if (qh_setsize(qh, facet->vertices) != expected_verts || qh_setsize(qh, facet->neighbors) != expected_verts)
            {
                continue;
            }
            bool real_simplex = true;
            for (int k = 0; k < expected_verts; ++k)
            {
                const auto* vertex = static_cast<const vertexT*>(SETelem_(facet->vertices, k));
                const int pt_id = qh_pointid(qh, vertex->point);
                if (pt_id < 0 || pt_id >= num_unique)
                {
                    real_simplex = false;
                    break;
                }
            }
            if (!real_simplex)
            {
                continue;
            }
            const auto fid = static_cast<std::size_t>(facet->id);
            if (fid >= facet_to_simplex.size())
            {
                facet_to_simplex.resize(fid + 1U, k_no_neighbor);
            }
            facet_to_simplex[fid] = static_cast<std::uint32_t>(valid_facets.size());
            valid_facets.push_back(facet);
        }

        const std::size_t n_simplices = valid_facets.size();
        if (n_simplices == 0U)
        {
            return std::unexpected(InterpolateError::lower_dimensional(dim - 1U));
        }

        DelaunayTriangulation out;
        out.simplices.resize(n_simplices * (dim + 1U));
        out.neighbors.resize(n_simplices * (dim + 1U));

        for (std::size_t s = 0U; s < n_simplices; ++s)
        {
            const facetT* facet = valid_facets[s];
            const std::size_t base = s * (dim + 1U);
            for (int k = 0; k < expected_verts; ++k)
            {
                const auto uk = static_cast<std::size_t>(k);
                const auto* vertex = static_cast<const vertexT*>(SETelem_(facet->vertices, k));
                const int pt_id = qh_pointid(qh, vertex->point);
                out.simplices[base + uk] = first_orig_idx[static_cast<std::size_t>(pt_id)];

                const auto* nb = static_cast<const facetT*>(SETelem_(facet->neighbors, k));
                std::uint32_t nb_id = k_no_neighbor;
                if (nb != nullptr)
                {
                    const auto nb_fid = static_cast<std::size_t>(nb->id);
                    if (nb_fid < facet_to_simplex.size())
                    {
                        nb_id = facet_to_simplex[nb_fid];
                    }
                }
                out.neighbors[base + uk] = nb_id;
            }
        }

        return out;
    }

}  // namespace cxxinterp::detail
