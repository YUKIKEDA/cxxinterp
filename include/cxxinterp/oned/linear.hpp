// SPDX-License-Identifier: Apache-2.0
/// @file linear.hpp
/// @brief 1D piecewise linear interpolation (Linear1D) matching numpy.interp / interpx semantics.

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/extrapolate.hpp"
#include "cxxinterp/core/interpolator.hpp"
#include "cxxinterp/core/scalar.hpp"
#include "cxxinterp/core/search.hpp"
#include "cxxinterp/core/validate.hpp"
#include "cxxinterp/core/value.hpp"
#include "cxxinterp/oned/ppoly.hpp"

#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace cxxinterp
{

    /// @brief Piecewise linear interpolator in one variable.
    /// @details Defaults to `Extrapolate::Clamp` (matching `numpy.interp`). Reproduces `y[i]` exactly
    /// at every knot including the right endpoint.
    /// @tparam T Coordinate scalar type (`float` or `double`).
    /// @tparam V Output value type (`T` or `std::array<T, M>`).
    template <Scalar T, typename V = T>
        requires Value<V, T>
    class Linear1D : public InterpolatorBase<Linear1D<T, V>, T, V>
    {
    public:
        /// @brief Builds a `Linear1D` interpolator from sorted strictly increasing `x` and values `y`.
        [[nodiscard]] static std::expected<Linear1D, InterpolateError> create(
            std::span<const T> x, std::span<const V> y
        )
        {
            if (auto ok = detail::check_coordinates_and_values<T, V>(x, y, x.size(), 2U); !ok)
            {
                return std::unexpected(ok.error());
            }
            const std::size_t intervals = x.size() - 1U;
            std::vector<V> coefficients(2U * intervals);
            for (std::size_t i = 0U; i < intervals; ++i)
            {
                const V rise = ValueOps<V, T>::axpy(y[i + 1U], T(-1), y[i]);
                const T inv_dx = T(1) / (x[i + 1U] - x[i]);
                coefficients[2U * i] = ValueOps<V, T>::axpy(ValueOps<V, T>::zero(), inv_dx, rise);
                coefficients[2U * i + 1U] = y[i];
            }
            if (const auto bad = detail::first_failing(std::span<const V>(coefficients), [](const V& c) noexcept {
                return ValueOps<V, T>::all_finite(c);
            }))
            {
                return std::unexpected(InterpolateError::non_finite(*bad / 2U + 1U));
            }
            std::vector<T> bp(x.begin(), x.end());
            auto poly = PPoly<T, V>::from_checked(std::move(bp), std::move(coefficients), 1U, Extrapolate::Clamp);
            return Linear1D(std::move(poly), y.back());
        }

        /// @brief Returns a copy with updated extrapolation mode.
        [[nodiscard]] Linear1D with_extrapolate(Extrapolate extrapolate) const&
        {
            Linear1D copy(*this);
            copy.poly_ = std::move(copy.poly_).with_extrapolate(extrapolate);
            return copy;
        }

        /// @brief Updates extrapolation mode on an rvalue `Linear1D`.
        [[nodiscard]] Linear1D with_extrapolate(Extrapolate extrapolate) && noexcept
        {
            poly_ = std::move(poly_).with_extrapolate(extrapolate);
            return std::move(*this);
        }

        /// @brief Returns the active extrapolation mode.
        [[nodiscard]] Extrapolate extrapolate() const noexcept { return poly_.extrapolate(); }

        /// @brief Returns `(x_min, x_max)` of the interpolation domain.
        [[nodiscard]] std::pair<T, T> domain() const noexcept
        {
            const auto bp = poly_.breakpoints();
            return {bp.front(), bp.back()};
        }

        /// @brief Returns the underlying degree-1 `PPoly` representation for derivatives and integration.
        [[nodiscard]] const PPoly<T, V>& as_ppoly() const noexcept { return poly_; }

        /// @brief Evaluates the linear interpolant at `x`.
        [[nodiscard]] std::optional<V> eval(const T& x) const noexcept
        {
            const auto bp = poly_.breakpoints();
            const T hi = bp.back();
            return detail::search_eval<T, V>(
                bp, poly_.evenly_spaced(), poly_.inv_span(), poly_.extrapolate(), x,
                [this, bp, hi](std::size_t i, T q) noexcept { return segment(bp, hi, i, q); }
            );
        }

        /// @brief Evaluates at `x`, probing `hint` and its neighbors first.
        [[nodiscard]] std::optional<V> eval_hinted(T x, Hint& hint) const noexcept
        {
            const auto bp = poly_.breakpoints();
            const T hi = bp.back();
            return detail::search_eval_hinted<T, V>(
                bp, poly_.evenly_spaced(), poly_.inv_span(), poly_.extrapolate(), x, hint,
                [this, bp, hi](std::size_t i, T q) noexcept { return segment(bp, hi, i, q); }
            );
        }

        /// @brief Evaluates every point in `points` into `out` with zero heap allocations.
        [[nodiscard]] std::expected<void, InterpolateError> eval_batch_into(
            std::span<const T> points, std::span<V> out, const V& fill
        ) const noexcept
        {
            const auto bp = poly_.breakpoints();
            const T hi = bp.back();
            return detail::search_eval_batch_into<T, V>(
                bp, poly_.evenly_spaced(), poly_.inv_span(), poly_.extrapolate(), points, out, fill,
                [this, bp, hi](std::size_t i, T q) noexcept { return segment(bp, hi, i, q); }
            );
        }

    private:
        Linear1D(PPoly<T, V> poly, V last) noexcept : poly_(std::move(poly)), last_(last) {}

        [[nodiscard]] V segment(std::span<const T> bp, T hi, std::size_t i, T x) const noexcept
        {
            if (x == hi)
            {
                return last_;
            }
            const auto coeffs = poly_.coefficients();
            return ValueOps<V, T>::axpy(coeffs[2U * i + 1U], x - bp[i], coeffs[2U * i]);
        }

        PPoly<T, V> poly_;
        V last_{};
    };

}  // namespace cxxinterp
