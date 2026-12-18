// SPDX-License-Identifier: Apache-2.0
/// @file extrapolate.hpp
/// @brief Extrapolation behavior outside the domain of 1D interpolators.

#pragma once

#include <cstdint>

namespace cxxinterp
{

    /// @brief Behavior of a 1D interpolator or piecewise polynomial outside its domain.
    enum class Extrapolate : std::uint8_t
    {
        /// @brief Returns `std::nullopt` outside the domain.
        Forbid,
        /// @brief Clamps queries outside the domain to the left or right endpoint value.
        Clamp,
        /// @brief Extends the first or last polynomial piece past the domain endpoints.
        Extend,
        /// @brief Wraps the query periodically into `[lo, hi)` (right endpoint wraps to `lo`).
        Periodic,
    };

    namespace detail
    {

        /// @brief Extrapolation mode inherited by a derivative of order >= 1.
        [[nodiscard]] constexpr Extrapolate extrapolate_of_derivative(Extrapolate mode) noexcept
        {
            return (mode == Extrapolate::Clamp) ? Extrapolate::Forbid : mode;
        }

        /// @brief Extrapolation mode inherited by an antiderivative of order >= 1.
        [[nodiscard]] constexpr Extrapolate extrapolate_of_antiderivative(Extrapolate mode) noexcept
        {
            return (mode == Extrapolate::Extend) ? Extrapolate::Extend : Extrapolate::Forbid;
        }

    }  // namespace detail

}  // namespace cxxinterp
