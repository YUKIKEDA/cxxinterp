// SPDX-License-Identifier: Apache-2.0
/// @file scalar.hpp
/// @brief Scalar floating-point concept for cxxinterp.

#pragma once

#include <concepts>

/// @brief Top-level namespace for the cxxinterp library.
namespace cxxinterp
{

    /// @brief Floating-point scalar types supported by 1D and N-D interpolators.
    /// @tparam T Candidate scalar type (`float` or `double`).
    template <typename T>
    concept Scalar = std::same_as<T, float> || std::same_as<T, double>;

}  // namespace cxxinterp
