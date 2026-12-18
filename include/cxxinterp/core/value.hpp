// SPDX-License-Identifier: Apache-2.0
/// @file value.hpp
/// @brief Sealed Value concept and linear-combination operations for scalar and fixed-size array outputs.

#pragma once

#include "cxxinterp/core/scalar.hpp"

#include <array>
#include <cmath>
#include <cstddef>

namespace cxxinterp
{

    /// @brief Internal traits sealing the supported Value types (`T` and `std::array<T, M>`).
    namespace detail
    {

        template <typename V, typename T> struct ValueTraits
        {
            static constexpr bool enabled = false;
        };

        template <Scalar T> struct ValueTraits<T, T>
        {
            static constexpr bool enabled = true;
            static constexpr std::size_t columns = 1U;

            [[nodiscard]] static constexpr T zero() noexcept { return T(0); }

            [[nodiscard]] static constexpr T axpy(T self, T k, T x) noexcept { return self + k * x; }

            [[nodiscard]] static bool all_finite(T v) noexcept { return std::isfinite(v); }
        };

        template <Scalar T, std::size_t M> struct ValueTraits<std::array<T, M>, T>
        {
            static constexpr bool enabled = true;
            static constexpr std::size_t columns = M;

            [[nodiscard]] static constexpr std::array<T, M> zero() noexcept
            {
                std::array<T, M> out{};
                out.fill(T(0));
                return out;
            }

            [[nodiscard]] static constexpr std::array<T, M> axpy(
                std::array<T, M> self, T k, const std::array<T, M>& x
            ) noexcept
            {
                for (std::size_t i = 0; i < M; ++i)
                {
                    self[i] = self[i] + k * x[i];
                }
                return self;
            }

            [[nodiscard]] static bool all_finite(const std::array<T, M>& v) noexcept
            {
                bool ok = true;
                for (std::size_t i = 0; i < M; ++i)
                {
                    ok = ok && std::isfinite(v[i]);
                }
                return ok;
            }
        };

    }  // namespace detail

    /// @brief Concept restricting output value types to a scalar `T` or a fixed-size `std::array<T, M>`.
    /// @tparam V Candidate value type.
    /// @tparam T Underlying floating-point scalar type.
    template <typename V, typename T>
    concept Value = Scalar<T> && detail::ValueTraits<V, T>::enabled;

    /// @brief Uniform operations over sealed `Value<V, T>` types.
    /// @tparam V Value type (`T` or `std::array<T, M>`).
    /// @tparam T Underlying scalar type (`float` or `double`).
    template <typename V, Scalar T>
        requires Value<V, T>
    struct ValueOps
    {
        /// @brief Additive identity (zero in every output column).
        [[nodiscard]] static constexpr V zero() noexcept { return detail::ValueTraits<V, T>::zero(); }

        /// @brief Returns `self + k * x` column-wise.
        [[nodiscard]] static constexpr V axpy(V self, T k, const V& x) noexcept
        {
            return detail::ValueTraits<V, T>::axpy(self, k, x);
        }

        /// @brief Returns `true` when every column is finite.
        [[nodiscard]] static bool all_finite(const V& v) noexcept { return detail::ValueTraits<V, T>::all_finite(v); }
    };

}  // namespace cxxinterp
