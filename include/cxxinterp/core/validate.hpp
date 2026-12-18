// SPDX-License-Identifier: Apache-2.0
/// @file validate.hpp
/// @brief Ordered, SIMD-friendly input validation helpers matching interpx semantics.

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/scalar.hpp"
#include "cxxinterp/core/value.hpp"

#include <algorithm>
#include <cstddef>
#include <expected>
#include <optional>
#include <span>

namespace cxxinterp::detail
{

    /// @brief Chunk size used by branchless validation loops so compilers vectorize clean runs.
    inline constexpr std::size_t kValidateRun = 64U;

    /// @brief Returns the index of the first element in `entries` for which `holds(entry)` is false.
    template <typename Entry, typename Pred>
    [[nodiscard]] std::optional<std::size_t> first_failing(std::span<const Entry> entries, Pred&& holds) noexcept
    {
        const std::size_t n = entries.size();
        for (std::size_t start = 0; start < n; start += kValidateRun)
        {
            const std::size_t end = std::min(n, start + kValidateRun);
            bool all_ok = true;
            for (std::size_t i = start; i < end; ++i)
            {
                all_ok = all_ok && holds(entries[i]);
            }
            if (!all_ok)
            {
                for (std::size_t i = start; i < end; ++i)
                {
                    if (!holds(entries[i]))
                    {
                        return i;
                    }
                }
            }
        }
        return std::nullopt;
    }

    /// @brief Checks that `actual == expected`, returning `LengthMismatch` otherwise.
    [[nodiscard]] inline std::expected<void, InterpolateError> check_length(
        std::size_t actual, std::size_t expected
    ) noexcept
    {
        if (actual == expected)
        {
            return {};
        }
        return std::unexpected(InterpolateError::length_mismatch(expected, actual));
    }

    /// @brief Checks that `actual >= required`, returning `InsufficientPoints` otherwise.
    [[nodiscard]] inline std::expected<void, InterpolateError> check_enough(
        std::size_t actual, std::size_t required
    ) noexcept
    {
        if (actual >= required)
        {
            return {};
        }
        return std::unexpected(InterpolateError::insufficient_points(required, actual));
    }

    /// @brief Checks that finite coordinates increase strictly (`DuplicatePoints` / `NotSorted`).
    template <Scalar T>
    [[nodiscard]] std::expected<void, InterpolateError> check_strictly_increasing(
        std::span<const T> coordinates
    ) noexcept
    {
        const std::size_t n = coordinates.size();
        if (n < 2U)
        {
            return {};
        }
        std::size_t start = 0U;
        while (start + 1U < n)
        {
            const std::size_t end = std::min(start + kValidateRun, n - 1U);
            bool all_inc = true;
            for (std::size_t i = start; i < end; ++i)
            {
                all_inc = all_inc && (coordinates[i] < coordinates[i + 1U]);
            }
            if (!all_inc)
            {
                break;
            }
            start = end;
        }
        for (std::size_t i = start; i + 1U < n; ++i)
        {
            if (coordinates[i] < coordinates[i + 1U])
            {
                continue;
            }
            if (coordinates[i + 1U] < coordinates[i])
            {
                return std::unexpected(InterpolateError::not_sorted(i + 1U));
            }
            return std::unexpected(InterpolateError::duplicate_points(i, i + 1U));
        }
        return {};
    }

    /// @brief Validates 1D coordinates and values in fixed order: length -> count -> finiteness -> order.
    template <Scalar T, typename V>
        requires Value<V, T>
    [[nodiscard]] std::expected<void, InterpolateError> check_coordinates_and_values(
        std::span<const T> coordinates,
        std::span<const V> values,
        std::size_t expected_values,
        std::size_t required_coords
    ) noexcept
    {
        if (auto ok = check_length(values.size(), expected_values); !ok)
        {
            return ok;
        }
        if (auto ok = check_enough(coordinates.size(), required_coords); !ok)
        {
            return ok;
        }
        if (const auto bad = first_failing(coordinates, [](T c) noexcept { return std::isfinite(c); }))
        {
            return std::unexpected(InterpolateError::non_finite(*bad));
        }
        if (const auto bad = first_failing(values, [](const V& v) noexcept { return ValueOps<V, T>::all_finite(v); }))
        {
            return std::unexpected(InterpolateError::non_finite(*bad));
        }
        return check_strictly_increasing(coordinates);
    }

}  // namespace cxxinterp::detail
