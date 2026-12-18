// SPDX-License-Identifier: Apache-2.0
/// @file scaling.hpp
/// @brief Axis scaling and canonical point deduplication shared by N-D scattered interpolators.

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/validate.hpp"
#include "cxxinterp/core/value.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <span>
#include <unordered_set>
#include <vector>

namespace cxxinterp::detail
{

    /// @brief Checks whether every coordinate of an N-D point is finite.
    template <std::size_t D> [[nodiscard]] inline bool point_all_finite(const std::array<double, D>& pt) noexcept
    {
        bool ok = true;
        if constexpr (D > 0U)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                ok = ok && std::isfinite(pt[d]);
            }
        }
        return ok;
    }

    /// @brief Canonical bit key for an N-D point so `-0.0` and `+0.0` hash and compare identically.
    template <std::size_t D> struct PointKey
    {
        std::array<std::uint64_t, (D == 0U ? 1U : D)> bits{};

        [[nodiscard]] static PointKey from_point(const std::array<double, D>& pt) noexcept
        {
            PointKey key{};
            if constexpr (D > 0U)
            {
                for (std::size_t d = 0U; d < D; ++d)
                {
                    key.bits[d] = std::bit_cast<std::uint64_t>(pt[d] + 0.0);
                }
            }
            return key;
        }

        [[nodiscard]] bool operator==(const PointKey& other) const noexcept = default;
    };

    template <std::size_t D> struct PointKeyHash
    {
        [[nodiscard]] std::size_t operator()(const PointKey<D>& key) const noexcept
        {
            std::size_t h = 0x9e3779b97f4a7c15ULL;
            if constexpr (D > 0U)
            {
                for (std::size_t d = 0U; d < D; ++d)
                {
                    std::uint64_t x = key.bits[d];
                    x = (x ^ (x >> 30U)) * 0xbf58476d1ce4e5b9ULL;
                    x = (x ^ (x >> 27U)) * 0x94d049bb133111ebULL;
                    x = x ^ (x >> 31U);
                    h ^= static_cast<std::size_t>(x) + 0x9e3779b97f4a7c15ULL + (h << 6U) + (h >> 2U);
                }
            }
            return h;
        }
    };

    /// @brief Returns the first index of each distinct point in increasing order.
    template <std::size_t D>
    [[nodiscard]] std::vector<std::uint32_t> first_of_each(std::span<const std::array<double, D>> points)
    {
        if constexpr (D == 0U)
        {
            return points.empty() ? std::vector<std::uint32_t>{} : std::vector<std::uint32_t>{0U};
        }
        else
        {
            std::unordered_set<PointKey<D>, PointKeyHash<D>> seen;
            seen.reserve(points.size());
            std::vector<std::uint32_t> first;
            first.reserve(points.size());
            for (std::size_t i = 0U; i < points.size(); ++i)
            {
                if (seen.insert(PointKey<D>::from_point(points[i])).second)
                {
                    first.push_back(static_cast<std::uint32_t>(i));
                }
            }
            return first;
        }
    }

    /// @brief Per-axis `(x - mean) / range` coordinate rescaling matching SciPy `rescale=True`.
    template <std::size_t D> struct Scaling
    {
        std::array<double, (D == 0U ? 1U : D)> offset{};
        std::array<double, (D == 0U ? 1U : D)> scale{};

        [[nodiscard]] static std::expected<Scaling, InterpolateError> of(
            std::span<const std::array<double, D>> points
        ) noexcept
        {
            Scaling s{};
            if constexpr (D == 0U)
            {
                return s;
            }
            else
            {
                const double count = static_cast<double>(points.size());
                s.offset.fill(0.0);
                s.scale.fill(1.0);
                for (std::size_t d = 0U; d < D; ++d)
                {
                    double sum = 0.0;
                    double least = std::numeric_limits<double>::infinity();
                    double most = -std::numeric_limits<double>::infinity();
                    std::size_t largest = 0U;
                    for (std::size_t idx = 0U; idx < points.size(); ++idx)
                    {
                        const double coord = points[idx][d];
                        sum += coord;
                        if (!std::isfinite(sum))
                        {
                            return std::unexpected(InterpolateError::non_finite(idx));
                        }
                        least = std::min(least, coord);
                        if (coord > most)
                        {
                            most = coord;
                            largest = idx;
                        }
                    }
                    s.offset[d] = sum / count;
                    const double range = most - least;
                    if (!std::isfinite(range))
                    {
                        return std::unexpected(InterpolateError::non_finite(largest));
                    }
                    if (range > 0.0)
                    {
                        s.scale[d] = range;
                    }
                }
                return s;
            }
        }

        [[nodiscard]] std::array<double, D> apply(const std::array<double, D>& point) const noexcept
        {
            std::array<double, D> out{};
            if constexpr (D > 0U)
            {
                for (std::size_t d = 0U; d < D; ++d)
                {
                    out[d] = (point[d] - offset[d]) / scale[d];
                }
            }
            return out;
        }
    };

    /// @brief Shared input checks for scattered N-D interpolators.
    template <std::size_t D, typename V>
        requires Value<V, double>
    [[nodiscard]] std::expected<void, InterpolateError> check_scattered_inputs(
        std::span<const std::array<double, D>> points, std::span<const V> values, std::size_t required_points
    ) noexcept
    {
        if (auto ok = check_length(values.size(), points.size()); !ok)
        {
            return ok;
        }
        if (auto ok = check_enough(points.size(), required_points); !ok)
        {
            return ok;
        }
        constexpr std::size_t kMaxPoints = static_cast<std::size_t>(std::numeric_limits<std::uint32_t>::max());
        if (points.size() > kMaxPoints)
        {
            return std::unexpected(InterpolateError::invalid_parameter_too_large("points", kMaxPoints));
        }
        if (const auto bad =
                first_failing(points, [](const std::array<double, D>& pt) noexcept { return point_all_finite(pt); }))
        {
            return std::unexpected(InterpolateError::non_finite(*bad));
        }
        if (const auto bad =
                first_failing(values, [](const V& v) noexcept { return ValueOps<V, double>::all_finite(v); }))
        {
            return std::unexpected(InterpolateError::non_finite(*bad));
        }
        return {};
    }

}  // namespace cxxinterp::detail
