// SPDX-License-Identifier: Apache-2.0
/// @file nearest_nd.hpp
/// @brief N-dimensional scattered nearest-neighbor interpolation (NearestNDInterpolator).

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/interpolator.hpp"
#include "cxxinterp/core/value.hpp"
#include "cxxinterp/scattered/kdtree.hpp"
#include "cxxinterp/scattered/scaling.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace cxxinterp
{

    /// @brief Nearest-neighbor interpolator for scattered data in `D` dimensions.
    /// @details Deduplicates identical points keeping the first occurrence's value, builds a cache-optimal
    /// flat bucketed k-d tree, and evaluates queries with zero hot-path heap allocations.
    /// @tparam D Spatial dimension (`D >= 0`).
    /// @tparam V Output value type (`double` or `std::array<double, M>`).
    template <std::size_t D, typename V = double>
        requires Value<V, double>
    class NearestNDInterpolator : public InterpolatorBase<NearestNDInterpolator<D, V>, std::array<double, D>, V>
    {
    public:
        /// @brief Builds the interpolator by copying `points` and `values`.
        [[nodiscard]] static std::expected<NearestNDInterpolator, InterpolateError> create(
            std::span<const std::array<double, D>> points, std::span<const V> values
        )
        {
            return build(points, std::vector<V>(values.begin(), values.end()), false);
        }

        /// @brief Builds the interpolator, taking ownership of `values` (`points` are placed into the k-d tree).
        [[nodiscard]] static std::expected<NearestNDInterpolator, InterpolateError> from_owned(
            std::span<const std::array<double, D>> points, std::vector<V> values
        )
        {
            return build(points, std::move(values), false);
        }

        /// @brief Builds the interpolator after rescaling each axis by `(x - mean) / range`.
        [[nodiscard]] static std::expected<NearestNDInterpolator, InterpolateError> rescaled(
            std::span<const std::array<double, D>> points, std::span<const V> values
        )
        {
            return build(points, std::vector<V>(values.begin(), values.end()), true);
        }

        /// @brief Builds a rescaled interpolator, taking ownership of `values`.
        [[nodiscard]] static std::expected<NearestNDInterpolator, InterpolateError> rescaled_from_owned(
            std::span<const std::array<double, D>> points, std::vector<V> values
        )
        {
            return build(points, std::move(values), true);
        }

        /// @brief Returns a copy that yields `std::nullopt` unless nearest distance `< bound`.
        /// @details Positive infinity removes the bound; NaN, zero, or negative bounds reject all queries.
        [[nodiscard]] NearestNDInterpolator with_distance_bound(double bound) const&
        {
            NearestNDInterpolator copy(*this);
            const bool open = std::isinf(bound) && (bound > 0.0);
            copy.bound_ = open ? std::nullopt : std::optional<double>{bound};
            return copy;
        }

        /// @brief Updates the distance bound on an rvalue `NearestNDInterpolator`.
        [[nodiscard]] NearestNDInterpolator with_distance_bound(double bound) && noexcept
        {
            const bool open = std::isinf(bound) && (bound > 0.0);
            bound_ = open ? std::nullopt : std::optional<double>{bound};
            return std::move(*this);
        }

        /// @brief Returns the active distance bound, or `std::nullopt` when unbounded.
        [[nodiscard]] std::optional<double> distance_bound() const noexcept { return bound_; }

        /// @brief Returns the number of input points passed to the constructor.
        [[nodiscard]] std::size_t size() const noexcept { return values_.size(); }

        /// @brief Returns the number of input points (`interpx`-compatible alias for `size()`).
        [[nodiscard]] std::size_t len() const noexcept { return values_.size(); }

        /// @brief Returns the stored output values in input point order.
        [[nodiscard]] std::span<const V> values() const noexcept { return values_; }

        /// @brief Evaluates the value of the nearest data point at `point`.
        [[nodiscard]] std::optional<V> eval(const std::array<double, D>& point) const noexcept
        {
            if (!detail::point_all_finite(point))
            {
                return std::nullopt;
            }
            const std::array<double, D> query = scaling_.has_value() ? scaling_->apply(point) : point;
            std::size_t item = 0U;
            double dist_sq = 0.0;
            if constexpr (D > 0U)
            {
                const auto hit = tree_->nearest_one(query);
                item = hit.item;
                dist_sq = hit.dist_sq;
            }
            if (!std::isfinite(dist_sq))
            {
                return std::nullopt;
            }
            if (bound_.has_value())
            {
                if (!(std::sqrt(dist_sq) < *bound_))
                {
                    return std::nullopt;
                }
            }
            return values_[first_[item]];
        }

    private:
        NearestNDInterpolator(
            std::shared_ptr<const detail::FlatKdTree<D>> tree,
            std::vector<std::uint32_t> first,
            std::vector<V> values,
            std::optional<detail::Scaling<D>> scaling
        ) noexcept :
            tree_(std::move(tree)),
            first_(std::move(first)),
            values_(std::move(values)),
            scaling_(scaling)
        {
        }

        [[nodiscard]] static std::expected<NearestNDInterpolator, InterpolateError> build(
            std::span<const std::array<double, D>> points, std::vector<V> values, bool rescale
        )
        {
            if (auto ok = detail::check_scattered_inputs<D, V>(points, values, 1U); !ok)
            {
                return std::unexpected(ok.error());
            }
            std::optional<detail::Scaling<D>> scaling;
            if (rescale)
            {
                auto sc = detail::Scaling<D>::of(points);
                if (!sc)
                {
                    return std::unexpected(sc.error());
                }
                scaling = *sc;
            }
            std::vector<std::uint32_t> first = detail::first_of_each<D>(points);
            std::shared_ptr<const detail::FlatKdTree<D>> tree;
            if constexpr (D > 0U)
            {
                std::vector<std::array<double, D>> kept;
                kept.reserve(first.size());
                for (const std::uint32_t idx : first)
                {
                    const auto& pt = points[idx];
                    kept.push_back(scaling.has_value() ? scaling->apply(pt) : pt);
                }
                tree = std::make_shared<detail::FlatKdTree<D>>(detail::FlatKdTree<D>::build(kept));
            }
            return NearestNDInterpolator(std::move(tree), std::move(first), std::move(values), scaling);
        }

        std::shared_ptr<const detail::FlatKdTree<D>> tree_;
        std::vector<std::uint32_t> first_;
        std::vector<V> values_;
        std::optional<detail::Scaling<D>> scaling_;
        std::optional<double> bound_;
    };

}  // namespace cxxinterp
