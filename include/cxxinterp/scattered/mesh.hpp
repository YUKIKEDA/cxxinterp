// SPDX-License-Identifier: Apache-2.0
/// @file mesh.hpp
/// @brief Delaunay mesh storage, explicit inverse barycentric transforms, spatial jump cells, and point location.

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

namespace cxxinterp
{

    /// @brief Caller-held cursor remembering the last located simplex during spatially coherent N-D queries.
    struct SimplexHint
    {
        /// @brief Index of the simplex used by the previous evaluation.
        std::uint32_t simplex = 0U;

        /// @brief Equality comparison for testing and state inspection.
        [[nodiscard]] constexpr bool operator==(const SimplexHint& other) const noexcept = default;
    };

    namespace detail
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
            auto p =
                static_cast<std::size_t>(std::floor(std::pow(static_cast<double>(n), 1.0 / static_cast<double>(dim))));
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

        /// @brief Delaunay mesh with explicit inverse barycentric transforms `[A^-1, origin]` and snake-ordered jump
        /// cells.
        template <std::size_t D> class Mesh
        {
        public:
            static constexpr std::size_t kDimSlots = (D == 0U ? 1U : D);
            static constexpr std::size_t kTransformStride = (D == 0U ? 1U : (D * D + D));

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

            [[nodiscard]] std::optional<SimplexHit<D>> find_hinted(
                const std::array<double, D>& point, SimplexHint& hint
            ) const noexcept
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
                    const std::size_t count = simplex_count();
                    const std::uint32_t start =
                        (static_cast<std::size_t>(hint.simplex) < count) ? hint.simplex : start_cell(x);
                    const auto hit = locate(x, start);
                    if (hit.has_value())
                    {
                        hint.simplex = hit->simplex;
                    }
                    return hit;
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

            static void write_transform(
                std::span<const std::array<double, D>> points, std::span<const std::uint32_t> simplex, double* dst
            ) noexcept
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
                    std::array<std::array<double, D>, D> inv{};
                    bool usable = true;

                    if constexpr (D == 1U)
                    {
                        const double det = a[0U][0U];
                        if (!(std::abs(det) > 0.0) || !std::isfinite(det))
                        {
                            usable = false;
                        }
                        else
                        {
                            inv[0U][0U] = 1.0 / det;
                            usable = std::isfinite(inv[0U][0U]);
                        }
                    }
                    else if constexpr (D == 2U)
                    {
                        if (!(norm > 0.0) || !std::isfinite(norm))
                        {
                            usable = false;
                        }
                        else
                        {
                            const bool rescale_exp = (norm < 1.0e-140) || (norm > 1.0e140);
                            const int exp_shift = rescale_exp ? std::ilogb(norm) : 0;
                            auto s = a;
                            if (rescale_exp)
                            {
                                for (auto& row : s)
                                {
                                    for (double& v : row)
                                    {
                                        v = std::scalbn(v, -exp_shift);
                                    }
                                }
                            }
                            const double det = (s[0U][0U] * s[1U][1U]) - (s[0U][1U] * s[1U][0U]);
                            if (!(std::abs(det) > 0.0) || !std::isfinite(det))
                            {
                                usable = false;
                            }
                            else
                            {
                                const double inv_det = 1.0 / det;
                                inv[0U][0U] = s[1U][1U] * inv_det;
                                inv[0U][1U] = -s[0U][1U] * inv_det;
                                inv[1U][0U] = -s[1U][0U] * inv_det;
                                inv[1U][1U] = s[0U][0U] * inv_det;
                                for (std::size_t r = 0U; r < 2U; ++r)
                                {
                                    for (std::size_t c = 0U; c < 2U; ++c)
                                    {
                                        if (rescale_exp)
                                        {
                                            inv[r][c] = std::scalbn(inv[r][c], -exp_shift);
                                        }
                                        usable = usable && std::isfinite(inv[r][c]);
                                    }
                                }
                            }
                        }
                    }
                    else if constexpr (D == 3U)
                    {
                        if (!(norm > 0.0) || !std::isfinite(norm))
                        {
                            usable = false;
                        }
                        else
                        {
                            const bool rescale_exp = (norm < 1.0e-90) || (norm > 1.0e90);
                            const int exp_shift = rescale_exp ? std::ilogb(norm) : 0;
                            auto s = a;
                            if (rescale_exp)
                            {
                                for (auto& row : s)
                                {
                                    for (double& v : row)
                                    {
                                        v = std::scalbn(v, -exp_shift);
                                    }
                                }
                            }
                            const double c00 = (s[1U][1U] * s[2U][2U]) - (s[1U][2U] * s[2U][1U]);
                            const double c01 = -((s[1U][0U] * s[2U][2U]) - (s[1U][2U] * s[2U][0U]));
                            const double c02 = (s[1U][0U] * s[2U][1U]) - (s[1U][1U] * s[2U][0U]);
                            const double det = (s[0U][0U] * c00) + (s[0U][1U] * c01) + (s[0U][2U] * c02);
                            if (!(std::abs(det) > 0.0) || !std::isfinite(det))
                            {
                                usable = false;
                            }
                            else
                            {
                                const double inv_det = 1.0 / det;
                                inv[0U][0U] = c00 * inv_det;
                                inv[0U][1U] = -((s[0U][1U] * s[2U][2U]) - (s[0U][2U] * s[2U][1U])) * inv_det;
                                inv[0U][2U] = ((s[0U][1U] * s[1U][2U]) - (s[0U][2U] * s[1U][1U])) * inv_det;
                                inv[1U][0U] = c01 * inv_det;
                                inv[1U][1U] = ((s[0U][0U] * s[2U][2U]) - (s[0U][2U] * s[2U][0U])) * inv_det;
                                inv[1U][2U] = -((s[0U][0U] * s[1U][2U]) - (s[0U][2U] * s[1U][0U])) * inv_det;
                                inv[2U][0U] = c02 * inv_det;
                                inv[2U][1U] = -((s[0U][0U] * s[2U][1U]) - (s[0U][1U] * s[2U][0U])) * inv_det;
                                inv[2U][2U] = ((s[0U][0U] * s[1U][1U]) - (s[0U][1U] * s[1U][0U])) * inv_det;
                                for (std::size_t r = 0U; r < 3U; ++r)
                                {
                                    for (std::size_t c = 0U; c < 3U; ++c)
                                    {
                                        if (rescale_exp)
                                        {
                                            inv[r][c] = std::scalbn(inv[r][c], -exp_shift);
                                        }
                                        usable = usable && std::isfinite(inv[r][c]);
                                    }
                                }
                            }
                        }
                    }
                    else
                    {
                        std::array<std::size_t, D> order{};
                        for (std::size_t k = 0U; k < D; ++k)
                        {
                            order[k] = k;
                        }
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
                                usable = false;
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
                                }
                                for (std::size_t i = D; i-- > 0U;)
                                {
                                    double sum = z[i];
                                    for (std::size_t j = i + 1U; j < D; ++j)
                                    {
                                        sum -= a[i][j] * inv[j][k];
                                    }
                                    inv[i][k] = sum / a[i][i];
                                    usable = usable && std::isfinite(inv[i][k]);
                                }
                            }
                        }
                    }

                    if (usable)
                    {
                        const double inv_norm = norm1(inv);
                        usable = std::isfinite(inv_norm) && ((1.0 / (norm * inv_norm)) >= k_rcond_limit);
                    }

                    if (usable)
                    {
                        for (std::size_t i = 0U; i < D; ++i)
                        {
                            for (std::size_t j = 0U; j < D; ++j)
                            {
                                dst[i * D + j] = inv[i][j];
                            }
                        }
                        for (std::size_t d = 0U; d < D; ++d)
                        {
                            dst[D * D + d] = last[d];
                        }
                    }
                    else
                    {
                        for (std::size_t k = 0U; k < kTransformStride; ++k)
                        {
                            dst[k] = std::numeric_limits<double>::quiet_NaN();
                        }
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
                std::vector<double> transforms(count * kTransformStride);
                for (std::size_t s = 0U; s < count; ++s)
                {
                    const auto simp = std::span<const std::uint32_t>(simplices).subspan(s * (D + 1U), D + 1U);
                    write_transform(points, simp, transforms.data() + (s * kTransformStride));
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
                    for (std::size_t s = 0U; s < count; ++s)
                    {
                        const auto cand = static_cast<std::uint32_t>(s);
                        if (!std::isnan(transform_ptr(cand)[0U]))
                        {
                            start = cand;
                            break;
                        }
                    }
                    std::array<std::size_t, D> at{};
                    std::array<bool, D> forward{};
                    forward.fill(true);

                    for (std::size_t step = 0U; step < total; ++step)
                    {
                        std::array<double, D> middle{};
                        for (std::size_t d = 0U; d < D; ++d)
                        {
                            middle[d] = lower_[d] + ((static_cast<double>(at[d]) + 0.5) * width[d]);
                        }
                        const WalkResult wr = walk(middle, start);
                        if (!std::isnan(transform_ptr(wr.simplex)[0U]))
                        {
                            start = wr.simplex;
                        }
                        std::size_t cell_idx = 0U;
                        for (std::size_t d = 0U; d < D; ++d)
                        {
                            cell_idx = (cell_idx * per_axis) + at[d];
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
                return transforms_.data() + (static_cast<std::size_t>(simplex) * kTransformStride);
            }

            [[nodiscard]] std::uint32_t neighbor(std::uint32_t simplex, std::size_t face) const noexcept
            {
                return neighbors_[(static_cast<std::size_t>(simplex) * (D + 1U)) + face];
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
                    cell = (cell * per_axis_) + place;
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
                const double* origin = tr + (D * D);

                std::array<double, D> y{};
                for (std::size_t k = 0U; k < D; ++k)
                {
                    y[k] = x[k] - origin[k];
                }
                std::array<double, D> c{};
                double last = 1.0;
                for (std::size_t i = 0U; i < D; ++i)
                {
                    const double* row = tr + (i * D);
                    double dot = 0.0;
                    for (std::size_t j = 0U; j < D; ++j)
                    {
                        dot += row[j] * y[j];
                    }
                    c[i] = dot;
                    last -= dot;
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
                    double most_neg = -eps_;

                    for (std::size_t k = 0U; k <= D; ++k)
                    {
                        const double ck = (k < D) ? c[k] : last;
                        if (ck < most_neg)
                        {
                            crossed = true;
                            face = k;
                            most_neg = ck;
                        }
                        else if (std::isnan(ck) || ck > 1.0 + eps_)
                        {
                            inside = false;
                        }
                    }
                    if (crossed)
                    {
                        const std::uint32_t next = neighbor(simplex, face);
                        if (next == k_no_neighbor)
                        {
                            return WalkResult{WalkKind::Outside, simplex, {}, 0.0, most_neg};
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

    }  // namespace detail

}  // namespace cxxinterp
