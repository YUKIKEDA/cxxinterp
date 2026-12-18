// SPDX-License-Identifier: Apache-2.0
/// @file ppoly.hpp
/// @brief Piecewise polynomial in one variable with evaluation, differentiation, and integration.

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/extrapolate.hpp"
#include "cxxinterp/core/interpolator.hpp"
#include "cxxinterp/core/scalar.hpp"
#include "cxxinterp/core/search.hpp"
#include "cxxinterp/core/validate.hpp"
#include "cxxinterp/core/value.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <expected>
#include <limits>
#include <optional>
#include <span>
#include <utility>
#include <vector>

namespace cxxinterp
{

    namespace detail
    {

        /// @brief Computes falling factorial `start * (start - 1) * ... * (start - count + 1)`.
        template <Scalar T> [[nodiscard]] constexpr T falling_factorial(T start, std::size_t count) noexcept
        {
            T prod = T(1);
            T cur = start;
            for (std::size_t i = 0U; i < count; ++i)
            {
                prod = prod * cur;
                cur = cur - T(1);
            }
            return prod;
        }

    }  // namespace detail

    /// @brief A piecewise polynomial in one variable.
    /// @details Between breakpoints `x[i]` and `x[i + 1]`, the polynomial is
    /// `c[i][0] * (x - x[i])^k + c[i][1] * (x - x[i])^(k - 1) + ... + c[i][k]`.
    /// @tparam T Coordinate scalar type (`float` or `double`).
    /// @tparam V Output value type (`T` or `std::array<T, M>`).
    template <Scalar T, typename V = T>
        requires Value<V, T>
    class PPoly : public InterpolatorBase<PPoly<T, V>, T, V>
    {
    public:
        /// @brief Builds a piecewise polynomial by copying breakpoints and coefficients.
        [[nodiscard]] static std::expected<PPoly, InterpolateError> create(
            std::span<const T> breakpoints, std::span<const V> coefficients, std::size_t degree
        )
        {
            auto order_res = check_inputs(breakpoints, coefficients, degree);
            if (!order_res)
            {
                return std::unexpected(order_res.error());
            }
            std::vector<T> bp(breakpoints.begin(), breakpoints.end());
            std::vector<V> cf(coefficients.begin(), coefficients.end());
            return from_checked(std::move(bp), std::move(cf), degree, Extrapolate::Extend);
        }

        /// @brief Builds a piecewise polynomial by taking ownership of `breakpoints` and `coefficients`.
        [[nodiscard]] static std::expected<PPoly, InterpolateError> from_owned(
            std::vector<T> breakpoints, std::vector<V> coefficients, std::size_t degree
        )
        {
            auto order_res = check_inputs(breakpoints, coefficients, degree);
            if (!order_res)
            {
                return std::unexpected(order_res.error());
            }
            return from_checked(std::move(breakpoints), std::move(coefficients), degree, Extrapolate::Extend);
        }

        /// @brief Internal fast factory when inputs have already passed validation.
        [[nodiscard]] static PPoly from_checked(
            std::vector<T> breakpoints, std::vector<V> coefficients, std::size_t degree, Extrapolate extrapolate
        ) noexcept
        {
            const std::span<const T> bp_span(breakpoints);
            const bool even = detail::is_evenly_spaced(bp_span);
            const T inv = detail::compute_inv_span(bp_span, even);
            return PPoly(std::move(breakpoints), std::move(coefficients), degree + 1U, extrapolate, even, inv);
        }

        /// @brief Returns a copy with updated extrapolation mode.
        [[nodiscard]] PPoly with_extrapolate(Extrapolate extrapolate) const&
        {
            PPoly copy(*this);
            copy.extrapolate_ = extrapolate;
            return copy;
        }

        /// @brief Updates extrapolation mode on an rvalue `PPoly`.
        [[nodiscard]] PPoly with_extrapolate(Extrapolate extrapolate) && noexcept
        {
            extrapolate_ = extrapolate;
            return std::move(*this);
        }

        /// @brief Returns the strictly increasing breakpoints.
        [[nodiscard]] std::span<const T> breakpoints() const noexcept { return breakpoints_; }

        /// @brief Returns the interval-major coefficients (`degree + 1` entries per interval, highest power first).
        [[nodiscard]] std::span<const V> coefficients() const noexcept { return coefficients_; }

        /// @brief Returns the polynomial degree `k`.
        [[nodiscard]] std::size_t degree() const noexcept { return order_ - 1U; }

        /// @brief Returns the current extrapolation mode.
        [[nodiscard]] Extrapolate extrapolate() const noexcept { return extrapolate_; }

        /// @brief Returns `true` when breakpoints are evenly spaced within 1/16 of the mean step.
        [[nodiscard]] bool evenly_spaced() const noexcept { return even_; }

        /// @brief Returns precomputed `(breakpoints.size() - 1) / (hi - lo)` when `evenly_spaced()` holds, else `0`.
        [[nodiscard]] T inv_span() const noexcept { return inv_span_; }

        /// @brief Evaluates the polynomial at `x`, returning `std::nullopt` for NaN or `Extrapolate::Forbid` outside.
        [[nodiscard]] std::optional<V> eval(const T& x) const noexcept
        {
            return detail::search_eval<T, V>(
                breakpoints_, even_, inv_span_, extrapolate_, x,
                [this](std::size_t i, T q) noexcept { return horner(i, q); }
            );
        }

        /// @brief Evaluates at `x`, probing `hint` and its immediate neighbors first.
        [[nodiscard]] std::optional<V> eval_hinted(T x, Hint& hint) const noexcept
        {
            return detail::search_eval_hinted<T, V>(
                breakpoints_, even_, inv_span_, extrapolate_, x, hint,
                [this](std::size_t i, T q) noexcept { return horner(i, q); }
            );
        }

        /// @brief Evaluates every point in `points` into `out` with zero heap allocations.
        [[nodiscard]] std::expected<void, InterpolateError> eval_batch_into(
            std::span<const T> points, std::span<V> out, const V& fill
        ) const noexcept
        {
            return detail::search_eval_batch_into<T, V>(
                breakpoints_, even_, inv_span_, extrapolate_, points, out, fill,
                [this](std::size_t i, T q) noexcept { return horner(i, q); }
            );
        }

        /// @brief Returns the `nu`-th derivative as a `PPoly`.
        [[nodiscard]] std::expected<PPoly, InterpolateError> derivative(std::size_t nu = 1U) const
        {
            if (nu == 0U)
            {
                return *this;
            }
            const Extrapolate deriv_extrap = detail::extrapolate_of_derivative(extrapolate_);
            const std::size_t deg = degree();
            if (nu > deg)
            {
                std::vector<V> zeros(breakpoints_.size() - 1U, ValueOps<V, T>::zero());
                return PPoly(breakpoints_, std::move(zeros), 1U, deriv_extrap, even_, inv_span_);
            }
            const std::size_t kept = order_ - nu;
            const std::size_t intervals = breakpoints_.size() - 1U;
            std::vector<V> coeffs;
            coeffs.reserve(intervals * kept);
            for (std::size_t iv = 0U; iv < intervals; ++iv)
            {
                const std::size_t base = iv * order_;
                T power = static_cast<T>(deg);
                for (std::size_t c_idx = 0U; c_idx < kept; ++c_idx)
                {
                    coeffs.push_back(
                        ValueOps<V, T>::axpy(
                            ValueOps<V, T>::zero(), detail::falling_factorial(power, nu), coefficients_[base + c_idx]
                        )
                    );
                    power = power - T(1);
                }
            }
            if (const auto bad = detail::first_failing(std::span<const V>(coeffs), [](const V& v) noexcept {
                return ValueOps<V, T>::all_finite(v);
            }))
            {
                return std::unexpected(InterpolateError::non_finite(*bad));
            }
            return PPoly(breakpoints_, std::move(coeffs), kept, deriv_extrap, even_, inv_span_);
        }

        /// @brief Returns the `nu`-th antiderivative (continuous, zeroed at `breakpoints().front()`) as a `PPoly`.
        [[nodiscard]] std::expected<PPoly, InterpolateError> antiderivative(std::size_t nu = 1U) const
        {
            if (nu == 0U)
            {
                return *this;
            }
            const std::size_t intervals = breakpoints_.size() - 1U;
            const std::size_t max_order =
                static_cast<std::size_t>(std::numeric_limits<std::ptrdiff_t>::max()) / sizeof(V) / intervals;
            if (nu > max_order || order_ > max_order - nu)
            {
                return std::unexpected(InterpolateError::invalid_parameter_too_large("nu", max_order - order_));
            }
            const std::size_t new_order = order_ + nu;
            std::vector<V> coeffs(intervals * new_order, ValueOps<V, T>::zero());
            for (std::size_t iv = 0U; iv < intervals; ++iv)
            {
                const std::size_t old_base = iv * order_;
                const std::size_t new_base = iv * new_order;
                for (std::size_t j = 0U; j < order_; ++j)
                {
                    coeffs[new_base + j] = coefficients_[old_base + j];
                }
            }
            T top = static_cast<T>(order_);
            for (std::size_t step = 0U; step < nu; ++step)
            {
                const std::size_t filled = order_ + step;
                V constant = ValueOps<V, T>::zero();
                for (std::size_t iv = 0U; iv < intervals; ++iv)
                {
                    const std::size_t base = iv * new_order;
                    T power = top;
                    for (std::size_t j = 0U; j < filled; ++j)
                    {
                        coeffs[base + j] = ValueOps<V, T>::axpy(ValueOps<V, T>::zero(), T(1) / power, coeffs[base + j]);
                        power = power - T(1);
                    }
                    coeffs[base + filled] = constant;
                    const T width = breakpoints_[iv + 1U] - breakpoints_[iv];
                    V acc = coeffs[base];
                    for (std::size_t j = 1U; j <= filled; ++j)
                    {
                        acc = ValueOps<V, T>::axpy(coeffs[base + j], width, acc);
                    }
                    constant = acc;
                }
                top = top + T(1);
            }
            if (const auto bad = detail::first_failing(std::span<const V>(coeffs), [](const V& v) noexcept {
                return ValueOps<V, T>::all_finite(v);
            }))
            {
                return std::unexpected(InterpolateError::non_finite(*bad));
            }
            const Extrapolate anti_extrap = detail::extrapolate_of_antiderivative(extrapolate_);
            return PPoly(breakpoints_, std::move(coeffs), new_order, anti_extrap, even_, inv_span_);
        }

        /// @brief Evaluates the `nu`-th derivative directly at `x` without allocating.
        [[nodiscard]] std::optional<V> eval_derivative(T x, std::size_t nu = 1U) const noexcept
        {
            if (nu == 0U)
            {
                return eval(x);
            }
            return detail::search_eval_derivative<T, V>(
                breakpoints_, even_, inv_span_, extrapolate_, x, ValueOps<V, T>::zero(),
                [this, nu](std::size_t i, T q) noexcept { return horner_derivative(i, q, nu); }
            );
        }

        /// @brief Computes the definite integral from `a` to `b`, honoring the extrapolation mode.
        [[nodiscard]] std::optional<V> integrate(T a, T b) const noexcept
        {
            if (!std::isfinite(a) || !std::isfinite(b))
            {
                return std::nullopt;
            }
            const bool reversed = a > b;
            if (reversed)
            {
                std::swap(a, b);
            }
            const std::size_t last = detail::last_interval<T>(breakpoints_);
            const T lo = breakpoints_[0U];
            const T hi = breakpoints_[last + 1U];
            const bool inside = (lo <= a) && (b <= hi);
            auto locate = [this](T q) noexcept
            {
                return (even_ && inv_span_ > T(0)) ? detail::locate_guessing<T>(breakpoints_, inv_span_, q)
                                                   : detail::locate_interval<T>(breakpoints_, q);
            };
            auto pieces = [this, &locate](T p, T q) noexcept
            {
                return integral_between(locate(p), p, locate(q), q);
            };

            V total = ValueOps<V, T>::zero();
            if (inside || extrapolate_ == Extrapolate::Extend)
            {
                total = pieces(a, b);
            }
            else if (extrapolate_ == Extrapolate::Forbid)
            {
                return std::nullopt;
            }
            else if (extrapolate_ == Extrapolate::Clamp)
            {
                if (a < lo)
                {
                    total = ValueOps<V, T>::axpy(total, std::min(b, lo) - a, horner(0U, lo));
                }
                if (b > hi)
                {
                    total = ValueOps<V, T>::axpy(total, b - std::max(a, hi), horner(last, hi));
                }
                const T p = std::max(a, lo);
                const T q = std::min(b, hi);
                if (p < q)
                {
                    total = ValueOps<V, T>::axpy(total, T(1), pieces(p, q));
                }
            }
            else
            {
                const T period = hi - lo;
                const T periods = std::floor((b - a) / period);
                const T rest = std::max(T(0), (b - a) - periods * period);
                if (periods > T(0))
                {
                    total = ValueOps<V, T>::axpy(total, periods, integral_between(0U, lo, last, hi));
                }
                T offset = std::fmod(a - lo, period);
                if (offset < T(0))
                {
                    offset = offset + period;
                }
                const T start = std::min(lo + offset, hi);
                const T end = start + rest;
                if (end <= hi)
                {
                    total = ValueOps<V, T>::axpy(total, T(1), pieces(start, end));
                }
                else
                {
                    total = ValueOps<V, T>::axpy(total, T(1), integral_between(locate(start), start, last, hi));
                    total = ValueOps<V, T>::axpy(
                        total, T(1), integral_between(0U, lo, locate(lo + (end - hi)), lo + (end - hi))
                    );
                }
            }
            return reversed ? ValueOps<V, T>::axpy(ValueOps<V, T>::zero(), T(-1), total) : total;
        }

    private:
        PPoly(
            std::vector<T> breakpoints,
            std::vector<V> coefficients,
            std::size_t order,
            Extrapolate extrapolate,
            bool even,
            T inv
        ) noexcept :
            breakpoints_(std::move(breakpoints)),
            coefficients_(std::move(coefficients)),
            order_(order),
            extrapolate_(extrapolate),
            even_(even),
            inv_span_(inv)
        {
        }

        [[nodiscard]] static std::expected<std::size_t, InterpolateError> check_inputs(
            std::span<const T> breakpoints, std::span<const V> coefficients, std::size_t degree
        ) noexcept
        {
            const std::size_t intervals = (breakpoints.size() > 0U) ? (breakpoints.size() - 1U) : 0U;
            if (degree == std::numeric_limits<std::size_t>::max())
            {
                return std::unexpected(
                    InterpolateError::length_mismatch(std::numeric_limits<std::size_t>::max(), coefficients.size())
                );
            }
            const std::size_t order = degree + 1U;
            if (intervals > 0U && order > std::numeric_limits<std::size_t>::max() / intervals)
            {
                return std::unexpected(
                    InterpolateError::length_mismatch(std::numeric_limits<std::size_t>::max(), coefficients.size())
                );
            }
            const std::size_t expected = intervals * order;
            if (auto ok = detail::check_coordinates_and_values<T, V>(breakpoints, coefficients, expected, 2U); !ok)
            {
                return std::unexpected(ok.error());
            }
            return order;
        }

        [[nodiscard]] V horner(std::size_t i, T x) const noexcept
        {
            const T dx = x - breakpoints_[i];
            const std::size_t base = i * order_;
            if (order_ == 2U)
            {
                return ValueOps<V, T>::axpy(coefficients_[base + 1U], dx, coefficients_[base]);
            }
            if (order_ == 4U)
            {
                V acc = ValueOps<V, T>::axpy(coefficients_[base + 1U], dx, coefficients_[base]);
                acc = ValueOps<V, T>::axpy(coefficients_[base + 2U], dx, acc);
                return ValueOps<V, T>::axpy(coefficients_[base + 3U], dx, acc);
            }
            V acc = coefficients_[base];
            for (std::size_t j = 1U; j < order_; ++j)
            {
                acc = ValueOps<V, T>::axpy(coefficients_[base + j], dx, acc);
            }
            return acc;
        }

        [[nodiscard]] V horner_derivative(std::size_t i, T x, std::size_t nu) const noexcept
        {
            if (nu >= order_)
            {
                return ValueOps<V, T>::zero();
            }
            const std::size_t kept = order_ - nu;
            const T dx = x - breakpoints_[i];
            const std::size_t base = i * order_;
            T power = static_cast<T>(order_ - 1U);
            V acc =
                ValueOps<V, T>::axpy(ValueOps<V, T>::zero(), detail::falling_factorial(power, nu), coefficients_[base]);
            for (std::size_t j = 1U; j < kept; ++j)
            {
                power = power - T(1);
                const V scaled = ValueOps<V, T>::axpy(
                    ValueOps<V, T>::zero(), detail::falling_factorial(power, nu), coefficients_[base + j]
                );
                acc = ValueOps<V, T>::axpy(scaled, dx, acc);
            }
            return acc;
        }

        [[nodiscard]] V primitive(std::size_t i, T x) const noexcept
        {
            const T dx = x - breakpoints_[i];
            const std::size_t base = i * order_;
            T power = static_cast<T>(order_);
            V acc = ValueOps<V, T>::axpy(ValueOps<V, T>::zero(), T(1) / power, coefficients_[base]);
            for (std::size_t j = 1U; j < order_; ++j)
            {
                power = power - T(1);
                const V term = ValueOps<V, T>::axpy(ValueOps<V, T>::zero(), T(1) / power, coefficients_[base + j]);
                acc = ValueOps<V, T>::axpy(term, dx, acc);
            }
            return ValueOps<V, T>::axpy(ValueOps<V, T>::zero(), dx, acc);
        }

        [[nodiscard]] V primitive_with_inv_powers(std::size_t i, T x, std::span<const T> inv_powers) const noexcept
        {
            const T dx = x - breakpoints_[i];
            const std::size_t base = i * order_;
            V acc = ValueOps<V, T>::axpy(ValueOps<V, T>::zero(), inv_powers[0U], coefficients_[base]);
            for (std::size_t j = 1U; j < order_; ++j)
            {
                const V term = ValueOps<V, T>::axpy(ValueOps<V, T>::zero(), inv_powers[j], coefficients_[base + j]);
                acc = ValueOps<V, T>::axpy(term, dx, acc);
            }
            return ValueOps<V, T>::axpy(ValueOps<V, T>::zero(), dx, acc);
        }

        [[nodiscard]] V integral_between(std::size_t i, T a, std::size_t j, T b) const noexcept
        {
            static constexpr std::size_t kStackInvPowers = 16U;
            if (order_ <= kStackInvPowers)
            {
                std::array<T, kStackInvPowers> inv_powers{};
                T power = static_cast<T>(order_);
                for (std::size_t k = 0U; k < order_; ++k)
                {
                    inv_powers[k] = T(1) / power;
                    power = power - T(1);
                }
                const std::span<const T> inv_slice(inv_powers.data(), order_);
                V sum = ValueOps<V, T>::axpy(
                    primitive_with_inv_powers(j, b, inv_slice), T(-1), primitive_with_inv_powers(i, a, inv_slice)
                );
                for (std::size_t whole = i; whole < j; ++whole)
                {
                    sum = ValueOps<V, T>::axpy(
                        sum, T(1), primitive_with_inv_powers(whole, breakpoints_[whole + 1U], inv_slice)
                    );
                }
                return sum;
            }
            V sum = ValueOps<V, T>::axpy(primitive(j, b), T(-1), primitive(i, a));
            for (std::size_t whole = i; whole < j; ++whole)
            {
                sum = ValueOps<V, T>::axpy(sum, T(1), primitive(whole, breakpoints_[whole + 1U]));
            }
            return sum;
        }

        std::vector<T> breakpoints_;
        std::vector<V> coefficients_;
        std::size_t order_ = 1U;
        Extrapolate extrapolate_ = Extrapolate::Extend;
        bool even_ = false;
        T inv_span_ = T(0);
    };

}  // namespace cxxinterp
