// SPDX-License-Identifier: Apache-2.0
/// @file search.hpp
/// @brief Branchless interval location, even-grid O(1) guess, hinted search, and batch evaluation.

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/extrapolate.hpp"
#include "cxxinterp/core/scalar.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <expected>
#include <optional>
#include <span>

namespace cxxinterp
{

    /// @brief Caller-held cursor remembering the last interval visited during sequential queries.
    struct Hint
    {
        /// @brief Index of the interval used by the previous evaluation.
        std::size_t interval = 0U;

        /// @brief Equality comparison for testing and state inspection.
        [[nodiscard]] constexpr bool operator==(const Hint& other) const noexcept = default;
    };

    namespace detail
    {

        inline constexpr std::size_t kBatchRun = 64U;
        inline constexpr std::size_t kMinHintRun = 16U;

        /// @brief Returns the index of the last interval (`grid.size() - 2`).
        template <Scalar T> [[nodiscard]] constexpr std::size_t last_interval(std::span<const T> grid) noexcept
        {
            return grid.size() - 2U;
        }

        /// @brief Returns `true` when interval `i` contains `x` (`[grid[i], grid[i+1])`, closed at right end for
        /// `last`).
        template <Scalar T>
        [[nodiscard]] constexpr bool interval_contains(std::span<const T> grid, std::size_t i, T x) noexcept
        {
            const T left = grid[i];
            const T right = grid[i + 1U];
            return left <= x && (x < right || (i == last_interval(grid) && x <= right));
        }

        /// @brief Branchless binary search finding the interval containing `x` inside `[grid.front(), grid.back()]`.
        template <Scalar T> [[nodiscard]] std::size_t locate_interval(std::span<const T> grid, T x) noexcept
        {
            std::size_t low = 0U;
            std::size_t size = grid.size();
            while (size > 1U)
            {
                const std::size_t half = size / 2U;
                const std::size_t middle = low + half;
                low = (grid[middle] <= x) ? middle : low;
                size -= half;
            }
            return std::min(low, last_interval(grid));
        }

        /// @brief Checks whether `grid` spacings are within 1/16 of the mean spacing for O(1) initial guessing.
        template <Scalar T> [[nodiscard]] bool is_evenly_spaced(std::span<const T> grid) noexcept
        {
            if (grid.size() <= 2U)
            {
                return false;
            }
            const std::size_t intervals = grid.size() - 1U;
            const T count = static_cast<T>(intervals);
            const T step = (grid[intervals] - grid[0U]) / count;
            if (!(step > T(0)) || !std::isfinite(step))
            {
                return false;
            }
            const T slack = step / T(16);
            bool all_near = true;
            for (std::size_t i = 0U; i < intervals; ++i)
            {
                const T diff = (grid[i + 1U] - grid[i]) - step;
                all_near = all_near && (std::abs(diff) <= slack);
            }
            return all_near;
        }

        /// @brief Precomputes inverse grid span `(grid.size() - 1) / (hi - lo)` when `even` holds.
        template <Scalar T> [[nodiscard]] T compute_inv_span(std::span<const T> grid, bool even) noexcept
        {
            if (!even || grid.size() < 2U)
            {
                return T(0);
            }
            const T span = grid.back() - grid.front();
            const T inv = static_cast<T>(grid.size() - 1U) / span;
            return std::isfinite(inv) ? inv : T(0);
        }

        /// @brief O(1) guess followed by immediate neighbor check and branchless binary-search fallback.
        template <Scalar T> [[nodiscard]] std::size_t locate_guessing(std::span<const T> grid, T inv_span, T x) noexcept
        {
            const std::size_t last = last_interval(grid);
            const T scaled = (x - grid.front()) * inv_span;
            std::size_t guess = 0U;
            if (scaled >= T(0) && scaled < static_cast<T>(last + 1U))
            {
                guess = std::min(last, static_cast<std::size_t>(scaled));
            }
            else if (scaled >= static_cast<T>(last + 1U))
            {
                guess = last;
            }
            const T g_left = grid[guess];
            if (x >= g_left)
            {
                const T g_right = grid[guess + 1U];
                if (x < g_right || (guess == last && x <= g_right))
                {
                    return guess;
                }
                if (guess < last && interval_contains(grid, guess + 1U, x))
                {
                    return guess + 1U;
                }
            }
            else if (guess > 0U && interval_contains(grid, guess - 1U, x))
            {
                return guess - 1U;
            }
            return locate_interval(grid, x);
        }

        /// @brief Checks `start` and its two immediate neighbors before falling back to O(1) guessing or binary search.
        template <Scalar T>
        [[nodiscard]] std::size_t locate_near(
            std::span<const T> grid, bool even, T inv_span, T x, std::size_t start
        ) noexcept
        {
            const std::size_t last = last_interval(grid);
            const std::size_t i = std::min(start, last);
            if (interval_contains(grid, i, x))
            {
                return i;
            }
            if (i < last && interval_contains(grid, i + 1U, x))
            {
                return i + 1U;
            }
            if (i > 0U && interval_contains(grid, i - 1U, x))
            {
                return i - 1U;
            }
            return (even && inv_span > T(0)) ? locate_guessing(grid, inv_span, x) : locate_interval(grid, x);
        }

        /// @brief Checks `start` and its two immediate neighbors before falling back to binary search.
        template <Scalar T>
        [[nodiscard]] std::size_t locate_near(std::span<const T> grid, T x, std::size_t start) noexcept
        {
            return locate_near(grid, false, T(0), x, start);
        }

        /// @brief Returns `true` when a run of queries is monotonic and crosses no more intervals than its length.
        template <Scalar T>
        [[nodiscard]] bool hint_pays(std::span<const T> grid, bool even, T inv_span, std::span<const T> points) noexcept
        {
            if (points.empty())
            {
                return false;
            }
            bool ascending = true;
            bool descending = true;
            for (std::size_t i = 0U; i + 1U < points.size(); ++i)
            {
                ascending = ascending && (points[i] <= points[i + 1U]);
                descending = descending && (points[i] >= points[i + 1U]);
            }
            if (!ascending && !descending)
            {
                return false;
            }
            const T first = points.front();
            const T last = points.back();
            const T low = ascending ? first : last;
            const T high = ascending ? last : first;
            if (even && inv_span > T(0))
            {
                const T clamped_lo = std::clamp(low, grid.front(), grid.back());
                const T clamped_hi = std::clamp(high, grid.front(), grid.back());
                const T est = (clamped_hi - clamped_lo) * inv_span;
                if (est >= T(0) && est <= static_cast<T>(points.size()))
                {
                    return true;
                }
                if (est > static_cast<T>(points.size() * 2U))
                {
                    return false;
                }
            }
            const auto hi_it = std::upper_bound(grid.begin(), grid.end(), high);
            const auto lo_it = std::upper_bound(grid.begin(), grid.end(), low);
            const auto crossed = static_cast<std::size_t>(hi_it - lo_it);
            return crossed <= points.size();
        }

        template <Scalar T, typename LocateFn>
        [[nodiscard]] std::optional<std::pair<std::size_t, T>> resolve_at_or_past_end(
            std::span<const T> grid, Extrapolate extrapolate, T x, LocateFn&& locate
        ) noexcept
        {
            if (std::isnan(x))
            {
                return std::nullopt;
            }
            const std::size_t last = last_interval(grid);
            const T lo = grid[0U];
            const T hi = grid[last + 1U];
            if (lo <= x && x <= hi && extrapolate != Extrapolate::Periodic)
            {
                return std::pair<std::size_t, T>{last, x};
            }
            switch (extrapolate)
            {
                case Extrapolate::Forbid:
                    return std::nullopt;
                case Extrapolate::Clamp:
                    return (x < lo) ? std::pair<std::size_t, T>{0U, lo} : std::pair<std::size_t, T>{last, hi};
                case Extrapolate::Extend:
                    return std::pair<std::size_t, T>{(x < lo) ? 0U : last, x};
                case Extrapolate::Periodic:
                {
                    const T period = hi - lo;
                    T offset = std::fmod(x - lo, period);
                    if (offset < T(0))
                    {
                        offset = offset + period;
                    }
                    if (!std::isfinite(offset))
                    {
                        return std::nullopt;
                    }
                    const T wrapped = std::min(lo + offset, hi);
                    return std::pair<std::size_t, T>{locate(wrapped), wrapped};
                }
            }
            return std::nullopt;
        }

        template <Scalar T, typename LocateFn>
        [[nodiscard]] std::optional<std::pair<std::size_t, T>> resolve_query(
            std::span<const T> grid, Extrapolate extrapolate, T x, LocateFn&& locate
        ) noexcept
        {
            if (grid.front() <= x && x < grid.back())
            {
                return std::pair<std::size_t, T>{locate(x), x};
            }
            return resolve_at_or_past_end(grid, extrapolate, x, std::forward<LocateFn>(locate));
        }

        template <Scalar T, typename V, typename EvalAtFn>
        [[nodiscard]] std::optional<V> search_eval(
            std::span<const T> grid, bool even, T inv_span, Extrapolate extrapolate, T x, EvalAtFn&& at
        ) noexcept
        {
            auto locate = [&](T q) noexcept -> std::size_t
            {
                return (even && inv_span > T(0)) ? locate_guessing(grid, inv_span, q) : locate_interval(grid, q);
            };
            const auto resolved = resolve_query(grid, extrapolate, x, locate);
            if (!resolved.has_value())
            {
                return std::nullopt;
            }
            return at(resolved->first, resolved->second);
        }

        template <Scalar T, typename V, typename EvalAtFn>
        [[nodiscard]] std::optional<V> search_eval_derivative(
            std::span<const T> grid, bool even, T inv_span, Extrapolate extrapolate, T x, const V& zero, EvalAtFn&& at
        ) noexcept
        {
            if (extrapolate == Extrapolate::Clamp && (x < grid.front() || x > grid.back()))
            {
                return zero;
            }
            return search_eval<T, V>(grid, even, inv_span, extrapolate, x, std::forward<EvalAtFn>(at));
        }

        template <Scalar T, typename V, typename EvalAtFn>
        [[nodiscard]] std::optional<V> search_eval_hinted(
            std::span<const T> grid, bool even, T inv_span, Extrapolate extrapolate, T x, Hint& hint, EvalAtFn&& at
        ) noexcept
        {
            const std::size_t start = hint.interval;
            auto locate = [&](T q) noexcept -> std::size_t
            {
                return locate_near(grid, even, inv_span, q, start);
            };
            const auto resolved = resolve_query(grid, extrapolate, x, locate);
            if (!resolved.has_value())
            {
                return std::nullopt;
            }
            hint.interval = resolved->first;
            return at(resolved->first, resolved->second);
        }

        template <Scalar T, typename V, typename EvalAtFn>
        [[nodiscard]] std::optional<V> search_eval_hinted(
            std::span<const T> grid, Extrapolate extrapolate, T x, Hint& hint, EvalAtFn&& at
        ) noexcept
        {
            return search_eval_hinted<T, V>(grid, false, T(0), extrapolate, x, hint, std::forward<EvalAtFn>(at));
        }

        template <Scalar T, typename V, typename EvalAtFn>
        [[nodiscard]] std::expected<void, InterpolateError> search_eval_batch_into(
            std::span<const T> grid,
            bool even,
            T inv_span,
            Extrapolate extrapolate,
            std::span<const T> points,
            std::span<V> out,
            const V& fill,
            EvalAtFn&& at
        ) noexcept
        {
            if (points.size() != out.size())
            {
                return std::unexpected(InterpolateError::length_mismatch(points.size(), out.size()));
            }
            Hint hint{};
            const std::size_t last_iv = last_interval(grid);
            const T dom_lo = grid[0U];
            const T dom_hi = grid[last_iv + 1U];
            const bool use_guess = even && (inv_span > T(0));
            const std::size_t total = points.size();

            for (std::size_t start = 0U; start < total; start += kBatchRun)
            {
                const std::size_t count = std::min(kBatchRun, total - start);
                const auto xs = points.subspan(start, count);
                auto slots = out.subspan(start, count);
                if (count >= kMinHintRun && hint_pays(grid, even, inv_span, xs))
                {
                    std::size_t cur = std::min(hint.interval, last_iv);
                    T left = grid[cur];
                    T right = grid[cur + 1U];
                    for (std::size_t k = 0U; k < count; ++k)
                    {
                        const T x = xs[k];
                        if (left <= x && x < right)
                        {
                            slots[k] = at(cur, x);
                            continue;
                        }
                        if (cur < last_iv && right <= x && x < grid[cur + 2U])
                        {
                            ++cur;
                            left = right;
                            right = grid[cur + 1U];
                            slots[k] = at(cur, x);
                            continue;
                        }
                        hint.interval = cur;
                        const auto val = search_eval_hinted<T, V>(grid, even, inv_span, extrapolate, x, hint, at);
                        cur = std::min(hint.interval, last_iv);
                        left = grid[cur];
                        right = grid[cur + 1U];
                        slots[k] = val.has_value() ? *val : fill;
                    }
                    hint.interval = cur;
                }
                else if (use_guess)
                {
                    for (std::size_t k = 0U; k < count; ++k)
                    {
                        const T x = xs[k];
                        if (dom_lo <= x && x < dom_hi)
                        {
                            slots[k] = at(locate_guessing(grid, inv_span, x), x);
                        }
                        else
                        {
                            const auto val = search_eval<T, V>(grid, true, inv_span, extrapolate, x, at);
                            slots[k] = val.has_value() ? *val : fill;
                        }
                    }
                }
                else
                {
                    for (std::size_t k = 0U; k < count; ++k)
                    {
                        const T x = xs[k];
                        if (dom_lo <= x && x < dom_hi)
                        {
                            slots[k] = at(locate_interval(grid, x), x);
                        }
                        else
                        {
                            const auto val = search_eval<T, V>(grid, false, T(0), extrapolate, x, at);
                            slots[k] = val.has_value() ? *val : fill;
                        }
                    }
                }
            }
            return {};
        }

    }  // namespace detail

}  // namespace cxxinterp
