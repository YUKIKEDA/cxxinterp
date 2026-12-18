// SPDX-License-Identifier: Apache-2.0
/// @file mesh.hpp
/// @brief Delaunay mesh storage, per-simplex LU barycentric transforms, spatial jump cells, and point location.

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/scattered/delaunay.hpp"
#include "cxxinterp/scattered/scaling.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace cxxinterp::detail
{

    inline constexpr double k_simplex_eps = 100.0 * std::numeric_limits<double>::epsilon();
    inline constexpr double k_simplex_eps_broad = 1.4901161193847656e-8;
    inline constexpr double k_rcond_limit = 1000.0 * std::numeric_limits<double>::epsilon();

    /// @brief Computes the largest integer `p >= 1` such that `p^dim <= n`.
    [[nodiscard]] inline std::size_t cells_per_axis(std::size_t n, std::size_t dim) noexcept
    {
        if (dim == 0U || n == 0U)
        {
            return 1U;
        }
        auto fits = [n, dim](std::size_t p) noexcept -> bool
        {
            if (p <= 1U)
            {
                return true;
            }
            std::size_t prod = 1U;
            for (std::size_t d = 0U; d < dim; ++d)
            {
                if (prod > n / p)
                {
                    return false;
                }
                prod *= p;
            }
            return prod <= n;
        };
        auto p = static_cast<std::size_t>(std::floor(std::pow(static_cast<double>(n), 1.0 / static_cast<double>(dim))));
        p = std::max<std::size_t>(p, 1U);
        while (p > 1U && !fits(p))
        {
            --p;
        }
        while (fits(p + 1U))
        {
            ++p;
        }
        return p;
    }

    /// @brief Result of `Mesh::find`: simplex index, first `D` barycentric coords, and the `(D+1)`-th coord.
    template <std::size_t D> struct SimplexHit
    {
        std::uint32_t simplex = 0U;
        std::array<double, D> coords{};
        double last = 0.0;
    };

    /// @brief Delaunay mesh with LU-factored barycentric transforms and snake-ordered jump cells.
    template <std::size_t D> class Mesh
    {
    public:
        static constexpr std::size_t kDimSlots = (D == 0U ? 1U : D);
        static constexpr std::size_t kTransformStride = (D == 0U ? 1U : (2U * D * D + D));

        /// @brief Builds the triangulated mesh from validated points, optionally rescaling axes first.
        [[nodiscard]] static std::expected<Mesh, InterpolateError> build(
            std::vector<std::array<double, D>> points, bool rescale
        )
        {
            std::optional<Scaling<D>> scaling;
            if (rescale)
            {
                auto sc = Scaling<D>::of(points);
                if (!sc)
                {
                    return std::unexpected(sc.error());
                }
                scaling = *sc;
                for (auto& pt : points)
                {
                    pt = scaling->apply(pt);
                }
            }

            if constexpr (D == 0U)
            {
                Mesh mesh;
                mesh.points_ = std::move(points);
                mesh.scaling_ = scaling;
                return mesh;
            }
            else
            {
                static_assert(sizeof(std::array<double, D>) == D * sizeof(double));
                const std::span<const double> flat_pts(points.data()->data(), points.size() * D);
                auto tri = triangulate_delaunay(flat_pts, points.size(), D);
                if (!tri)
                {
                    return std::unexpected(tri.error());
                }
                return assemble(std::move(points), std::move(tri->simplices), std::move(tri->neighbors), scaling);
            }
        }

        [[nodiscard]] std::size_t simplex_count() const noexcept { return simplices_.size() / (D + 1U); }

        [[nodiscard]] std::span<const std::array<double, D>> points() const noexcept { return points_; }

        [[nodiscard]] std::span<const std::uint32_t> vertices(std::uint32_t simplex) const noexcept
        {
            return std::span<const std::uint32_t>(simplices_)
                .subspan(static_cast<std::size_t>(simplex) * (D + 1U), D + 1U);
        }

        [[nodiscard]] std::expected<void, InterpolateError> set_tolerance(double tolerance) noexcept
        {
            if (!std::isfinite(tolerance))
            {
                return std::unexpected(InterpolateError::invalid_parameter_non_finite("simplex_tolerance"));
            }
            if (tolerance <= 0.0)
            {
                return std::unexpected(InterpolateError::invalid_parameter_not_positive("simplex_tolerance"));
            }
            tolerance_ = tolerance;
            eps_ = k_simplex_eps * tolerance;
            return {};
        }

        [[nodiscard]] double tolerance() const noexcept { return tolerance_; }

        [[nodiscard]] std::optional<SimplexHit<D>> find(const std::array<double, D>& point) const noexcept
        {
            if constexpr (D == 0U)
            {
                return SimplexHit<D>{0U, {}, 1.0};
            }
            else
            {
                if (!point_all_finite(point))
                {
                    return std::nullopt;
                }
                const std::array<double, D> x = scaling_.has_value() ? scaling_->apply(point) : point;
                if (fully_outside(x))
                {
                    return std::nullopt;
                }
                return locate(x, start_cell(x));
            }
        }

    private:
        enum class WalkKind : std::uint8_t
        {
            Found,
            Outside,
            Lost,
        };

        struct WalkResult
        {
            WalkKind kind = WalkKind::Lost;
            std::uint32_t simplex = 0U;
            std::array<double, D> coords{};
            double last = 0.0;
            double outside_coord = 0.0;
        };

        static void push_transform(
            std::span<const std::array<double, D>> points,
            std::span<const std::uint32_t> simplex,
            std::vector<double>& out
        )
        {
            if constexpr (D == 0U)
            {
                return;
            }
            else
            {
                const auto& last = points[simplex[D]];
                std::array<std::array<double, D>, D> a{};
                for (std::size_t j = 0U; j < D; ++j)
                {
                    const auto& vertex = points[simplex[j]];
                    for (std::size_t r = 0U; r < D; ++r)
                    {
                        a[r][j] = vertex[r] - last[r];
                    }
                }
                auto norm1 = [](const std::array<std::array<double, D>, D>& mat) noexcept
                {
                    double best = 0.0;
                    for (std::size_t j = 0U; j < D; ++j)
                    {
                        double col_sum = 0.0;
                        for (std::size_t i = 0U; i < D; ++i)
                        {
                            col_sum += std::abs(mat[i][j]);
                        }
                        best = std::max(best, col_sum);
                    }
                    return best;
                };

                const double norm = norm1(a);
                std::array<std::size_t, D> order{};
                for (std::size_t k = 0U; k < D; ++k)
                {
                    order[k] = k;
                }

                bool singular = false;
                for (std::size_t col = 0U; col < D; ++col)
                {
                    std::size_t pivot = col;
                    double pivot_abs = std::abs(a[col][col]);
                    for (std::size_t i = col + 1U; i < D; ++i)
                    {
                        const double cand = std::abs(a[i][col]);
                        if (cand > pivot_abs)
                        {
                            pivot_abs = cand;
                            pivot = i;
                        }
                    }
                    if (!(pivot_abs > 0.0) || !std::isfinite(pivot_abs))
                    {
                        singular = true;
                        break;
                    }
                    if (pivot != col)
                    {
                        std::swap(a[col], a[pivot]);
                        std::swap(order[col], order[pivot]);
                    }
                    for (std::size_t row = col + 1U; row < D; ++row)
                    {
                        const double factor = a[row][col] / a[col][col];
                        a[row][col] = factor;
                        for (std::size_t j = col + 1U; j < D; ++j)
                        {
                            a[row][j] -= factor * a[col][j];
                        }
                    }
                }

                bool usable = !singular;
                std::array<std::array<double, D>, D> m{};
                if (usable)
                {
                    for (std::size_t k = 0U; k < D; ++k)
                    {
                        std::array<double, D> z{};
                        for (std::size_t i = 0U; i < D; ++i)
                        {
                            double sum = (order[i] == k) ? 1.0 : 0.0;
                            for (std::size_t j = 0U; j < i; ++j)
                            {
                                sum -= a[i][j] * z[j];
                            }
                            z[i] = sum;
                            m[i][k] = sum;
                            usable = usable && std::isfinite(sum);
                        }
                    }
                }

                if (usable)
                {
                    std::array<std::array<double, D>, D> inv{};
                    for (std::size_t k = 0U; k < D; ++k)
                    {
                        std::array<double, D> x{};
                        for (std::size_t i = D; i-- > 0U;)
                        {
                            double sum = m[i][k];
                            for (std::size_t j = i + 1U; j < D; ++j)
                            {
                                sum -= a[i][j] * x[j];
                            }
                            x[i] = sum / a[i][i];
                            inv[i][k] = x[i];
                            usable = usable && std::isfinite(x[i]);
                        }
                    }
                    const double inv_norm = norm1(inv);
                    usable = usable && std::isfinite(inv_norm) && ((1.0 / (norm * inv_norm)) >= k_rcond_limit);
                }

                if (usable)
                {
                    for (std::size_t i = 0U; i < D; ++i)
                    {
                        out.insert(out.end(), m[i].begin(), m[i].end());
                    }
                    for (std::size_t i = 0U; i < D; ++i)
                    {
                        a[i][i] = 1.0 / a[i][i];
                        out.insert(out.end(), a[i].begin(), a[i].end());
                    }
                    out.insert(out.end(), last.begin(), last.end());
                }
                else
                {
                    out.insert(out.end(), kTransformStride, std::numeric_limits<double>::quiet_NaN());
                }
            }
        }

        [[nodiscard]] static Mesh assemble(
            std::vector<std::array<double, D>> points,
            std::vector<std::uint32_t> simplices,
            std::vector<std::uint32_t> neighbors,
            std::optional<Scaling<D>> scaling
        )
        {
            const std::size_t count = simplices.size() / (D + 1U);
            std::vector<double> transforms;
            transforms.reserve(count * kTransformStride);
            for (std::size_t s = 0U; s < count; ++s)
            {
                const auto simp = std::span<const std::uint32_t>(simplices).subspan(s * (D + 1U), D + 1U);
                push_transform(points, simp, transforms);
            }

            std::array<double, kDimSlots> lower{};
            std::array<double, kDimSlots> upper{};
            lower.fill(std::numeric_limits<double>::infinity());
            upper.fill(-std::numeric_limits<double>::infinity());
            if constexpr (D > 0U)
            {
                for (const auto& pt : points)
                {
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        lower[d] = std::min(lower[d], pt[d]);
                        upper[d] = std::max(upper[d], pt[d]);
                    }
                }
            }

            Mesh mesh;
            mesh.points_ = std::move(points);
            mesh.simplices_ = std::move(simplices);
            mesh.neighbors_ = std::move(neighbors);
            mesh.transforms_ = std::move(transforms);
            mesh.lower_ = lower;
            mesh.upper_ = upper;
            mesh.scaling_ = scaling;
            mesh.place_cells();
            return mesh;
        }

        void place_cells()
        {
            if constexpr (D == 0U)
            {
                return;
            }
            else
            {
                const std::size_t count = simplex_count();
                if (count == 0U)
                {
                    return;
                }
                const std::size_t per_axis = cells_per_axis(2U * points_.size(), D);
                std::array<double, D> width{};
                for (std::size_t d = 0U; d < D; ++d)
                {
                    width[d] = (upper_[d] - lower_[d]) / static_cast<double>(per_axis);
                    cell_scale_[d] = 1.0 / width[d];
                }
                per_axis_ = per_axis;

                std::size_t total = 1U;
                for (std::size_t d = 0U; d < D; ++d)
                {
                    total *= per_axis;
                }
                cells_.assign(total, 0U);
                std::uint32_t start = 0U;
                std::array<std::size_t, D> at{};
                std::array<bool, D> forward{};
                forward.fill(true);

                for (std::size_t step = 0U; step < total; ++step)
                {
                    std::array<double, D> middle{};
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        middle[d] = lower_[d] + (static_cast<double>(at[d]) + 0.5) * width[d];
                    }
                    start = walk(middle, start).simplex;
                    std::size_t cell_idx = 0U;
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        cell_idx = cell_idx * per_axis + at[d];
                    }
                    cells_[cell_idx] = start;
                    for (std::size_t d = D; d-- > 0U;)
                    {
                        if (forward[d] && at[d] + 1U < per_axis)
                        {
                            ++at[d];
                            break;
                        }
                        if (!forward[d] && at[d] > 0U)
                        {
                            --at[d];
                            break;
                        }
                        forward[d] = !forward[d];
                    }
                }
            }
        }

        [[nodiscard]] const double* transform_ptr(std::uint32_t simplex) const noexcept
        {
            return transforms_.data() + static_cast<std::size_t>(simplex) * kTransformStride;
        }

        [[nodiscard]] std::uint32_t neighbor(std::uint32_t simplex, std::size_t face) const noexcept
        {
            return neighbors_[static_cast<std::size_t>(simplex) * (D + 1U) + face];
        }

        [[nodiscard]] std::uint32_t start_cell(const std::array<double, D>& x) const noexcept
        {
            std::size_t cell = 0U;
            for (std::size_t d = 0U; d < D; ++d)
            {
                const double scaled = (x[d] - lower_[d]) * cell_scale_[d];
                std::size_t place = 0U;
                if (scaled > 0.0)
                {
                    place = std::min(per_axis_ - 1U, static_cast<std::size_t>(scaled));
                }
                cell = cell * per_axis_ + place;
            }
            return cells_[cell];
        }

        [[nodiscard]] bool fully_outside(const std::array<double, D>& x) const noexcept
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                if (x[d] < lower_[d] - eps_ || x[d] > upper_[d] + eps_)
                {
                    return true;
                }
            }
            return false;
        }

        [[nodiscard]] std::pair<std::array<double, D>, double> barycentric(
            std::uint32_t simplex, const std::array<double, D>& x
        ) const noexcept
        {
            const double* tr = transform_ptr(simplex);
            const double* m = tr;
            const double* u = tr + D * D;
            const double* origin = u + D * D;

            std::array<double, D> y{};
            for (std::size_t k = 0U; k < D; ++k)
            {
                y[k] = x[k] - origin[k];
            }
            std::array<double, D> c{};
            for (std::size_t i = 0U; i < D; ++i)
            {
                const double* m_row = m + i * D;
                double dot = 0.0;
                for (std::size_t j = 0U; j < D; ++j)
                {
                    dot += m_row[j] * y[j];
                }
                c[i] = dot;
            }
            for (std::size_t i = D; i-- > 0U;)
            {
                const double* u_row = u + i * D;
                double sum = c[i];
                for (std::size_t j = i + 1U; j < D; ++j)
                {
                    sum -= u_row[j] * c[j];
                }
                c[i] = sum * u_row[i];
            }
            double last = 1.0;
            for (std::size_t i = 0U; i < D; ++i)
            {
                last -= c[i];
            }
            return {c, last};
        }

        [[nodiscard]] WalkResult walk(const std::array<double, D>& x, std::uint32_t start) const noexcept
        {
            std::uint32_t simplex = start;
            const std::size_t max_steps = simplex_count();
            for (std::size_t step = 0U; step < max_steps; ++step)
            {
                const auto [c, last] = barycentric(simplex, x);
                bool inside = true;
                bool crossed = false;
                std::size_t face = 0U;
                double ck_out = 0.0;

                for (std::size_t k = 0U; k <= D; ++k)
                {
                    const double ck = (k < D) ? c[k] : last;
                    if (ck < -eps_)
                    {
                        crossed = true;
                        face = k;
                        ck_out = ck;
                        break;
                    }
                    if (std::isnan(ck) || ck > 1.0 + eps_)
                    {
                        inside = false;
                    }
                }
                if (crossed)
                {
                    const std::uint32_t next = neighbor(simplex, face);
                    if (next == k_no_neighbor)
                    {
                        return WalkResult{WalkKind::Outside, simplex, {}, 0.0, ck_out};
                    }
                    simplex = next;
                }
                else if (inside)
                {
                    return WalkResult{WalkKind::Found, simplex, c, last, 0.0};
                }
                else
                {
                    return WalkResult{WalkKind::Lost, simplex, {}, 0.0, 0.0};
                }
            }
            return WalkResult{WalkKind::Lost, simplex, {}, 0.0, 0.0};
        }

        [[nodiscard]] std::optional<SimplexHit<D>> locate(
            const std::array<double, D>& x, std::uint32_t start
        ) const noexcept
        {
            const WalkResult wr = walk(x, start);
            if (wr.kind == WalkKind::Found)
            {
                return SimplexHit<D>{wr.simplex, wr.coords, wr.last};
            }
            if (wr.kind == WalkKind::Outside && wr.outside_coord < -k_simplex_eps_broad)
            {
                return std::nullopt;
            }
            return brute_force_search(x);
        }

        [[nodiscard]] std::optional<SimplexHit<D>> brute_force_search(const std::array<double, D>& x) const noexcept
        {
            const std::size_t total = simplex_count();
            for (std::size_t s_idx = 0U; s_idx < total; ++s_idx)
            {
                const auto s = static_cast<std::uint32_t>(s_idx);
                if (!std::isnan(transform_ptr(s)[0U]))
                {
                    const auto [c, last] = barycentric(s, x);
                    bool ok = true;
                    for (std::size_t k = 0U; k <= D; ++k)
                    {
                        const double ck = (k < D) ? c[k] : last;
                        ok = ok && (-eps_ <= ck && ck <= 1.0 + eps_);
                    }
                    if (ok)
                    {
                        return SimplexHit<D>{s, c, last};
                    }
                    continue;
                }
                for (std::size_t face = 0U; face <= D; ++face)
                {
                    const std::uint32_t next = neighbor(s, face);
                    if (next == k_no_neighbor || std::isnan(transform_ptr(next)[0U]))
                    {
                        continue;
                    }
                    const auto [c, last] = barycentric(next, x);
                    bool ok = true;
                    for (std::size_t k = 0U; k <= D; ++k)
                    {
                        const double ck = (k < D) ? c[k] : last;
                        const double low = (neighbor(next, k) == s) ? k_simplex_eps_broad : eps_;
                        ok = ok && (-low <= ck && ck <= 1.0 + eps_);
                    }
                    if (ok)
                    {
                        return SimplexHit<D>{next, c, last};
                    }
                }
            }
            return std::nullopt;
        }

        std::vector<std::array<double, D>> points_;
        std::vector<std::uint32_t> simplices_;
        std::vector<std::uint32_t> neighbors_;
        std::vector<double> transforms_;
        std::array<double, kDimSlots> lower_{};
        std::array<double, kDimSlots> upper_{};
        std::vector<std::uint32_t> cells_;
        std::size_t per_axis_ = 0U;
        std::array<double, kDimSlots> cell_scale_{};
        std::optional<Scaling<D>> scaling_;
        double tolerance_ = 1.0;
        double eps_ = k_simplex_eps;
    };

}  // namespace cxxinterp::detail
