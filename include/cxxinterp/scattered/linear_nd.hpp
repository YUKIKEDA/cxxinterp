// SPDX-License-Identifier: Apache-2.0
/// @file linear_nd.hpp
/// @brief Piecewise linear barycentric interpolation on a Qhull Delaunay triangulation (LinearNDInterpolator).

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/interpolator.hpp"
#include "cxxinterp/core/value.hpp"
#include "cxxinterp/scattered/mesh.hpp"
#include "cxxinterp/scattered/scaling.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace cxxinterp
{

    /// @brief Piecewise linear interpolator over the Delaunay triangulation of scattered `D`-D points.
    /// @details Uses Qhull at construction and evaluates queries via explicit inverse barycentric
    /// transforms (`A^-1`) and snake-seeded simplex walks with zero hot-path heap allocations.
    /// @tparam D Spatial dimension (`D >= 0`).
    /// @tparam V Output value type (`double` or `std::array<double, M>`).
    template <std::size_t D, typename V = double>
        requires Value<V, double>
    class LinearNDInterpolator : public InterpolatorBase<LinearNDInterpolator<D, V>, std::array<double, D>, V>
    {
    public:
        /// @brief Builds the interpolant by copying `points` and `values`.
        [[nodiscard]] static std::expected<LinearNDInterpolator, InterpolateError> create(
            std::span<const std::array<double, D>> points, std::span<const V> values
        )
        {
            return build(
                std::vector<std::array<double, D>>(points.begin(), points.end()),
                std::vector<V>(values.begin(), values.end()), false
            );
        }

        /// @brief Builds the interpolant by taking ownership of `points` and `values`.
        [[nodiscard]] static std::expected<LinearNDInterpolator, InterpolateError> from_owned(
            std::vector<std::array<double, D>> points, std::vector<V> values
        )
        {
            return build(std::move(points), std::move(values), false);
        }

        /// @brief Builds the interpolant after rescaling each coordinate axis by `(x - mean) / range`.
        [[nodiscard]] static std::expected<LinearNDInterpolator, InterpolateError> rescaled(
            std::span<const std::array<double, D>> points, std::span<const V> values
        )
        {
            return build(
                std::vector<std::array<double, D>>(points.begin(), points.end()),
                std::vector<V>(values.begin(), values.end()), true
            );
        }

        /// @brief Builds a rescaled interpolant by taking ownership of `points` and `values`.
        [[nodiscard]] static std::expected<LinearNDInterpolator, InterpolateError> rescaled_from_owned(
            std::vector<std::array<double, D>> points, std::vector<V> values
        )
        {
            return build(std::move(points), std::move(values), true);
        }

        /// @brief Returns a copy with barycentric hull tolerance scaled by `tolerance` (`> 0` and finite).
        [[nodiscard]] std::expected<LinearNDInterpolator, InterpolateError> with_simplex_tolerance(
            double tolerance
        ) const&
        {
            LinearNDInterpolator copy(*this);
            if (auto ok = copy.mesh_.set_tolerance(tolerance); !ok)
            {
                return std::unexpected(ok.error());
            }
            return copy;
        }

        /// @brief Updates simplex tolerance on an rvalue `LinearNDInterpolator`.
        [[nodiscard]] std::expected<LinearNDInterpolator, InterpolateError> with_simplex_tolerance(double tolerance) &&
        {
            if (auto ok = mesh_.set_tolerance(tolerance); !ok)
            {
                return std::unexpected(ok.error());
            }
            return std::move(*this);
        }

        /// @brief Returns the active simplex tolerance multiplier (default 1.0).
        [[nodiscard]] double simplex_tolerance() const noexcept { return mesh_.tolerance(); }

        /// @brief Returns the number of simplices in the triangulation.
        [[nodiscard]] std::size_t simplex_count() const noexcept { return mesh_.simplex_count(); }

        /// @brief Returns the number of input points passed to the constructor.
        [[nodiscard]] std::size_t size() const noexcept { return values_.size(); }

        /// @brief Returns the number of input points (`interpx`-compatible alias for `size()`).
        [[nodiscard]] std::size_t len() const noexcept { return values_.size(); }

        /// @brief Returns the points as triangulated (rescaled if built with `rescaled`).
        [[nodiscard]] std::span<const std::array<double, D>> points() const noexcept { return mesh_.points(); }

        /// @brief Returns the stored output values in input point order.
        [[nodiscard]] std::span<const V> values() const noexcept { return values_; }

        /// @brief Evaluates the piecewise linear interpolant at `point`, or `std::nullopt` outside the convex hull.
        [[nodiscard]] std::optional<V> eval(const std::array<double, D>& point) const noexcept
        {
            if constexpr (D == 0U)
            {
                return values_[0U];
            }
            else
            {
                const auto hit = mesh_.find(point);
                if (!hit.has_value())
                {
                    return std::nullopt;
                }
                return combine_vertices(*hit);
            }
        }

        /// @brief Evaluates at `point`, starting the simplex walk from `hint` for spatially coherent queries.
        [[nodiscard]] std::optional<V> eval_hinted(const std::array<double, D>& point, SimplexHint& hint) const noexcept
        {
            if constexpr (D == 0U)
            {
                return values_[0U];
            }
            else
            {
                const auto hit = mesh_.find_hinted(point, hint);
                if (!hit.has_value())
                {
                    return std::nullopt;
                }
                return combine_vertices(*hit);
            }
        }

    private:
        LinearNDInterpolator(detail::Mesh<D> mesh, std::vector<V> values) noexcept :
            mesh_(std::move(mesh)),
            values_(std::move(values))
        {
        }

        [[nodiscard]] V combine_vertices(const detail::SimplexHit<D>& hit) const noexcept
        {
            const auto verts = mesh_.vertices(hit.simplex);
            V acc = ValueOps<V, double>::axpy(ValueOps<V, double>::zero(), hit.coords[0U], values_[verts[0U]]);
            for (std::size_t k = 1U; k < D; ++k)
            {
                acc = ValueOps<V, double>::axpy(acc, hit.coords[k], values_[verts[k]]);
            }
            return ValueOps<V, double>::axpy(acc, hit.last, values_[verts[D]]);
        }

        [[nodiscard]] static std::expected<LinearNDInterpolator, InterpolateError> build(
            std::vector<std::array<double, D>> points, std::vector<V> values, bool rescale
        )
        {
            if (auto ok = detail::check_scattered_inputs<D, V>(points, values, D + 1U); !ok)
            {
                return std::unexpected(ok.error());
            }
            auto mesh = detail::Mesh<D>::build(std::move(points), rescale);
            if (!mesh)
            {
                return std::unexpected(mesh.error());
            }
            return LinearNDInterpolator(std::move(*mesh), std::move(values));
        }

        detail::Mesh<D> mesh_;
        std::vector<V> values_;
    };

}  // namespace cxxinterp
