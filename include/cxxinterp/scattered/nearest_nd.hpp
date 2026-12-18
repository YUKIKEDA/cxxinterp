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
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace cxxinterp
{

    /// @brief Nearest-neighbor interpolator for scattered data in `D` dimensions.
    /// @details Deduplicates identical points keeping the first occurrence's value, builds a cache-optimal
    /// flat bucketed k-d tree storing original indices directly in leaves, and evaluates queries with zero
    /// hot-path heap allocations.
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
            copy.apply_distance_bound(bound);
            return copy;
        }

        /// @brief Updates the distance bound on an rvalue `NearestNDInterpolator`.
        [[nodiscard]] NearestNDInterpolator with_distance_bound(double bound) && noexcept
        {
            apply_distance_bound(bound);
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
            if (!detail::point_all_finite(point) || reject_all_)
            {
                return std::nullopt;
            }
            const std::array<double, D> query = scaling_.has_value() ? scaling_->apply(point) : point;
            std::uint32_t orig_idx = 0U;
            double dist_sq = 0.0;
            if constexpr (D > 0U)
            {
                const auto hit = tree_->nearest_one(query, prune_bound_sq_);
                if (hit.item == std::numeric_limits<std::uint32_t>::max())
                {
                    return std::nullopt;
                }
                orig_idx = hit.item;
                dist_sq = hit.dist_sq;
            }
            if (!std::isfinite(dist_sq))
            {
                return std::nullopt;
            }
            if (bound_.has_value())
            {
                if (dist_sq > fast_accept_sq_ && !(std::sqrt(dist_sq) < *bound_))
                {
                    return std::nullopt;
                }
            }
            return values_[orig_idx];
        }

    private:
        NearestNDInterpolator(
            std::shared_ptr<const detail::FlatKdTree<D>> tree,
            std::vector<V> values,
            std::optional<detail::Scaling<D>> scaling
        ) noexcept :
            tree_(std::move(tree)),
            values_(std::move(values)),
            scaling_(scaling)
        {
        }

        void apply_distance_bound(double bound) noexcept
        {
            constexpr double k_inf = std::numeric_limits<double>::infinity();
            if (std::isinf(bound) && bound > 0.0)
            {
                bound_ = std::nullopt;
                prune_bound_sq_ = k_inf;
                fast_accept_sq_ = k_inf;
                reject_all_ = false;
                return;
            }
            bound_ = bound;
            if (!(bound > 0.0))
            {
                prune_bound_sq_ = -1.0;
                fast_accept_sq_ = -1.0;
                reject_all_ = true;
                return;
            }
            reject_all_ = false;
            const double b2 = bound * bound;
            if (!std::isfinite(b2))
            {
                prune_bound_sq_ = k_inf;
                fast_accept_sq_ = -1.0;
            }
            else if (b2 < std::numeric_limits<double>::min())
            {
                prune_bound_sq_ = std::numeric_limits<double>::min();
                fast_accept_sq_ = -1.0;
            }
            else
            {
                constexpr double k_eps = std::numeric_limits<double>::epsilon();
                const double padded = b2 * (1.0 + (16.0 * k_eps));
                prune_bound_sq_ = std::isfinite(padded) ? std::max(padded, std::nextafter(b2, k_inf)) : k_inf;
                const double prev_b = std::nextafter(bound, 0.0);
                fast_accept_sq_ = std::nextafter(prev_b * prev_b, 0.0);
            }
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
            const std::vector<std::uint32_t> first = detail::first_of_each<D>(points);
            std::shared_ptr<const detail::FlatKdTree<D>> tree;
            if constexpr (D > 0U)
            {
                using BuildPoint = typename detail::FlatKdTree<D>::BuildPoint;
                std::vector<BuildPoint> entries(first.size());
                for (std::size_t k = 0U; k < first.size(); ++k)
                {
                    const std::uint32_t orig = first[k];
                    entries[k].coords = scaling.has_value() ? scaling->apply(points[orig]) : points[orig];
                    entries[k].orig_idx = orig;
                }
                tree = std::make_shared<detail::FlatKdTree<D>>(detail::FlatKdTree<D>::build_from_entries(entries));
            }
            return NearestNDInterpolator(std::move(tree), std::move(values), scaling);
        }

        std::shared_ptr<const detail::FlatKdTree<D>> tree_;
        std::vector<V> values_;
        std::optional<detail::Scaling<D>> scaling_;
        std::optional<double> bound_;
        double prune_bound_sq_ = std::numeric_limits<double>::infinity();
        double fast_accept_sq_ = std::numeric_limits<double>::infinity();
        bool reject_all_ = false;
    };

}  // namespace cxxinterp
