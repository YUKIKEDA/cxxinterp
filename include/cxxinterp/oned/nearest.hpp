// SPDX-License-Identifier: Apache-2.0
/// @file nearest.hpp
/// @brief 1D nearest, nearest-up, previous, and next neighbor interpolation (Nearest1D).

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/extrapolate.hpp"
#include "cxxinterp/core/interpolator.hpp"
#include "cxxinterp/core/scalar.hpp"
#include "cxxinterp/core/search.hpp"
#include "cxxinterp/core/validate.hpp"
#include "cxxinterp/core/value.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace cxxinterp
{

    /// @brief Tie-breaking / neighbor selection rule for `Nearest1D`.
    enum class NearestKind : std::uint8_t
    {
        /// @brief Nearest coordinate; ties pick the left point (`x <= midpoint`).
        Nearest,
        /// @brief Nearest coordinate; ties pick the right point (`x < midpoint`).
        NearestUp,
        /// @brief Last data point at or before `x`.
        Previous,
        /// @brief First data point at or after `x`.
        Next,
    };

    /// @brief 1D piecewise-constant interpolator selecting nearest, previous, or next values.
    /// @details Defaults to `Extrapolate::Forbid` (matching SciPy `interp1d(kind=...)`).
    /// @tparam T Coordinate scalar type (`float` or `double`).
    /// @tparam V Output value type (`T` or `std::array<T, M>`).
    template <Scalar T, typename V = T>
        requires Value<V, T>
    class Nearest1D : public InterpolatorBase<Nearest1D<T, V>, T, V>
    {
    public:
        /// @brief Builds a `Nearest1D` interpolator by copying `x` and `y`.
        [[nodiscard]] static std::expected<Nearest1D, InterpolateError> create(
            std::span<const T> x, std::span<const V> y, NearestKind kind = NearestKind::Nearest
        )
        {
            if (auto ok = detail::check_coordinates_and_values<T, V>(x, y, x.size(), 2U); !ok)
            {
                return std::unexpected(ok.error());
            }
            return from_checked(std::vector<T>(x.begin(), x.end()), std::vector<V>(y.begin(), y.end()), kind);
        }

        /// @brief Builds a `Nearest1D` interpolator by taking ownership of `x` and `y`.
        [[nodiscard]] static std::expected<Nearest1D, InterpolateError> from_owned(
            std::vector<T> x, std::vector<V> y, NearestKind kind = NearestKind::Nearest
        )
        {
            if (auto ok = detail::check_coordinates_and_values<T, V>(x, y, x.size(), 2U); !ok)
            {
                return std::unexpected(ok.error());
            }
            return from_checked(std::move(x), std::move(y), kind);
        }

        /// @brief Returns a copy with updated extrapolation mode.
        [[nodiscard]] Nearest1D with_extrapolate(Extrapolate extrapolate) const&
        {
            Nearest1D copy(*this);
            copy.extrapolate_ = extrapolate;
            return copy;
        }

        /// @brief Updates extrapolation mode on an rvalue `Nearest1D`.
        [[nodiscard]] Nearest1D with_extrapolate(Extrapolate extrapolate) && noexcept
        {
            extrapolate_ = extrapolate;
            return std::move(*this);
        }

        /// @brief Returns the active extrapolation mode.
        [[nodiscard]] Extrapolate extrapolate() const noexcept { return extrapolate_; }

        /// @brief Returns the neighbor selection rule.
        [[nodiscard]] NearestKind kind() const noexcept { return kind_; }

        /// @brief Returns `(x_min, x_max)` of the interpolation domain.
        [[nodiscard]] std::pair<T, T> domain() const noexcept { return {x_.front(), x_.back()}; }

        /// @brief Evaluates the nearest/step value at `x`.
        [[nodiscard]] std::optional<V> eval(const T& x) const noexcept
        {
            return detail::search_eval<T, V>(
                x_, even_, inv_span_, extrapolate_, x, [this](std::size_t i, T q) noexcept { return pick(i, q); }
            );
        }

        /// @brief Evaluates at `x`, probing `hint` and its neighbors first.
        [[nodiscard]] std::optional<V> eval_hinted(T x, Hint& hint) const noexcept
        {
            return detail::search_eval_hinted<T, V>(
                x_, even_, inv_span_, extrapolate_, x, hint, [this](std::size_t i, T q) noexcept { return pick(i, q); }
            );
        }

        /// @brief Evaluates every point in `points` into `out` with zero heap allocations.
        [[nodiscard]] std::expected<void, InterpolateError> eval_batch_into(
            std::span<const T> points, std::span<V> out, const V& fill
        ) const noexcept
        {
            return detail::search_eval_batch_into<T, V>(
                x_, even_, inv_span_, extrapolate_, points, out, fill,
                [this](std::size_t i, T q) noexcept { return pick(i, q); }
            );
        }

    private:
        Nearest1D(std::vector<T> x, std::vector<V> y, NearestKind kind, bool even, T inv_span) noexcept :
            x_(std::move(x)),
            y_(std::move(y)),
            kind_(kind),
            even_(even),
            inv_span_(inv_span)
        {
        }

        [[nodiscard]] static Nearest1D from_checked(std::vector<T> x, std::vector<V> y, NearestKind kind) noexcept
        {
            const std::span<const T> x_span(x);
            const bool even = detail::is_evenly_spaced(x_span);
            const T inv_span = detail::compute_inv_span(x_span, even);
            return Nearest1D(std::move(x), std::move(y), kind, even, inv_span);
        }

        [[nodiscard]] static constexpr T midpoint(T left, T right) noexcept { return left * T(0.5) + right * T(0.5); }

        [[nodiscard]] V pick(std::size_t i, T x) const noexcept
        {
            const T left = x_[i];
            const T right = x_[i + 1U];
            bool takes_left = false;
            switch (kind_)
            {
                case NearestKind::Nearest:
                    takes_left = (x <= midpoint(left, right));
                    break;
                case NearestKind::NearestUp:
                    takes_left = (x < midpoint(left, right));
                    break;
                case NearestKind::Previous:
                    takes_left = (x < right);
                    break;
                case NearestKind::Next:
                    takes_left = (x <= left);
                    break;
            }
            return y_[takes_left ? i : (i + 1U)];
        }

        std::vector<T> x_;
        std::vector<V> y_;
        NearestKind kind_ = NearestKind::Nearest;
        Extrapolate extrapolate_ = Extrapolate::Forbid;
        bool even_ = false;
        T inv_span_ = T(0);
    };

}  // namespace cxxinterp
