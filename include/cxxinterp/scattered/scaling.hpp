// SPDX-License-Identifier: Apache-2.0
/// @file scaling.hpp
/// @brief Axis scaling and canonical point deduplication shared by N-D scattered interpolators.

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/validate.hpp"
#include "cxxinterp/core/value.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <span>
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

    /// @brief Hashes an N-D point canonicalizing `-0.0` and `+0.0` identically via splitmix64 mixing.
    template <std::size_t D>
    [[nodiscard]] inline std::uint64_t hash_point_bits(const std::array<double, D>& pt) noexcept
    {
        std::uint64_t h = 0x9e3779b97f4a7c15ULL;
        if constexpr (D > 0U)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                auto x = std::bit_cast<std::uint64_t>(pt[d] + 0.0);
                x = (x ^ (x >> 30U)) * 0xbf58476d1ce4e5b9ULL;
                x = (x ^ (x >> 27U)) * 0x94d049bb133111ebULL;
                x = x ^ (x >> 31U);
                h ^= x + 0x9e3779b97f4a7c15ULL + (h << 6U) + (h >> 2U);
            }
        }
        return h;
    }

    /// @brief Compares two finite N-D points by canonical IEEE-754 bits (`-0.0` equals `+0.0`).
    template <std::size_t D>
    [[nodiscard]] inline bool points_bit_equal(const std::array<double, D>& a, const std::array<double, D>& b) noexcept
    {
        if constexpr (D > 0U)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                if (std::bit_cast<std::uint64_t>(a[d] + 0.0) != std::bit_cast<std::uint64_t>(b[d] + 0.0))
                {
                    return false;
                }
            }
        }
        return true;
    }

    /// @brief Returns the first index of each distinct point in increasing order using a flat index hash table.
    template <std::size_t D>
    [[nodiscard]] std::vector<std::uint32_t> first_of_each(std::span<const std::array<double, D>> points)
    {
        if constexpr (D == 0U)
        {
            return points.empty() ? std::vector<std::uint32_t>{} : std::vector<std::uint32_t>{0U};
        }
        else
        {
            const std::size_t n = points.size();
            if (n == 0U)
            {
                return {};
            }
            const std::size_t cap = std::max<std::size_t>(16U, std::bit_ceil(n * 2U));
            const std::size_t mask = cap - 1U;
            constexpr std::uint32_t k_empty = std::numeric_limits<std::uint32_t>::max();
            std::vector<std::uint32_t> table(cap, k_empty);
            std::vector<std::uint32_t> first;
            first.reserve(n);

            for (std::size_t i = 0U; i < n; ++i)
            {
                const auto& pt = points[i];
                std::size_t slot = static_cast<std::size_t>(hash_point_bits<D>(pt)) & mask;
                for (;;)
                {
                    const std::uint32_t cur = table[slot];
                    if (cur == k_empty)
                    {
                        const auto idx = static_cast<std::uint32_t>(i);
                        table[slot] = idx;
                        first.push_back(idx);
                        break;
                    }
                    if (points_bit_equal<D>(points[cur], pt))
                    {
                        break;
                    }
                    slot = (slot + 1U) & mask;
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
        std::array<double, (D == 0U ? 1U : D)> inv_scale{};
        bool use_inv_mul = true;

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
                s.inv_scale.fill(1.0);
                s.use_inv_mul = true;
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
                        const double inv = 1.0 / range;
                        if (std::isfinite(inv))
                        {
                            s.inv_scale[d] = inv;
                        }
                        else
                        {
                            s.use_inv_mul = false;
                        }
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
                if (use_inv_mul)
                {
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        out[d] = (point[d] - offset[d]) * inv_scale[d];
                    }
                }
                else
                {
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        out[d] = (point[d] - offset[d]) / scale[d];
                    }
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
