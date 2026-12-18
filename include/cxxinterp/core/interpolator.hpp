// SPDX-License-Identifier: Apache-2.0
/// @file interpolator.hpp
/// @brief InterpolatorConcept, CRTP InterpolatorBase, and adaptive OpenMP parallel batch helpers.

#pragma once

#include "cxxinterp/core/error.hpp"

#include <concepts>
#include <cstddef>
#include <expected>
#include <optional>
#include <span>
#include <vector>

namespace cxxinterp
{

    /// @brief Concept satisfied by any interpolator defining `Point`, `Output`, and `eval(const Point&)`.
    template <typename I>
    concept InterpolatorConcept = requires(const I& interp, const typename I::Point& pt) {
        typename I::Point;
        typename I::Output;
        { interp.eval(pt) } -> std::same_as<std::optional<typename I::Output>>;
    };

    namespace detail
    {

        /// @brief Type-erased range callback evaluated by the adaptive parallel runner.
        using ChunkEvalFn = void (*)(const void* ctx, std::size_t begin, std::size_t end);

        /// @brief Evaluates `[0, total_points)` by timing leading points serially and dispatching remaining
        /// chunks to OpenMP only when estimated remaining work exceeds the thread wake-up threshold.
        void execute_adaptive_parallel_batch(std::size_t total_points, const void* ctx, ChunkEvalFn eval_serial_range);

        template <typename Interp>
        void default_eval_batch_into_range(
            const Interp& interp,
            std::span<const typename Interp::Point> points,
            std::span<typename Interp::Output> out,
            const typename Interp::Output& fill
        )
        {
            for (std::size_t i = 0U; i < points.size(); ++i)
            {
                const auto val = interp.eval(points[i]);
                out[i] = val.has_value() ? *val : fill;
            }
        }

    }  // namespace detail

    /// @brief Evaluates `interp` at every point in parallel when beneficial, returning
    /// `std::vector<std::optional<Output>>`.
    template <InterpolatorConcept I>
    [[nodiscard]] std::vector<std::optional<typename I::Output>> eval_batch_par(
        const I& interp, std::span<const typename I::Point> points
    )
    {
        using Output = typename I::Output;
        std::vector<std::optional<Output>> out(points.size());

        struct Context
        {
            const I* interp;
            const typename I::Point* points;
            std::optional<Output>* out;
        };

        const Context ctx{&interp, points.data(), out.data()};
        detail::execute_adaptive_parallel_batch(
            points.size(), &ctx, [](const void* raw_ctx, std::size_t begin, std::size_t end)
        {
            const auto* c = static_cast<const Context*>(raw_ctx);
            for (std::size_t i = begin; i < end; ++i)
            {
                c->out[i] = c->interp->eval(c->points[i]);
            }
        }
        );
        return out;
    }

    /// @brief Evaluates `interp` into caller-owned `out`, using adaptive OpenMP chunking and delegating each chunk
    /// to `interp.eval_batch_into(...)` when available so hinted/batch optimizations are preserved bit-for-bit.
    template <InterpolatorConcept I>
    [[nodiscard]] std::expected<void, InterpolateError> eval_batch_into_par(
        const I& interp,
        std::span<const typename I::Point> points,
        std::span<typename I::Output> out,
        const typename I::Output& fill
    )
    {
        if (points.size() != out.size())
        {
            return std::unexpected(InterpolateError::length_mismatch(points.size(), out.size()));
        }
        using Point = typename I::Point;
        using Output = typename I::Output;

        struct Context
        {
            const I* interp;
            const Point* points;
            Output* out;
            const Output* fill;
        };

        const Context ctx{&interp, points.data(), out.data(), &fill};
        detail::execute_adaptive_parallel_batch(
            points.size(), &ctx, [](const void* raw_ctx, std::size_t begin, std::size_t end)
        {
            const auto* c = static_cast<const Context*>(raw_ctx);
            const std::size_t count = end - begin;
            const std::span<const Point> sub_pts(c->points + begin, count);
            const std::span<Output> sub_out(c->out + begin, count);
            if constexpr (requires { c->interp->eval_batch_into(sub_pts, sub_out, *c->fill); })
            {
                (void)c->interp->eval_batch_into(sub_pts, sub_out, *c->fill);
            }
            else
            {
                detail::default_eval_batch_into_range(*c->interp, sub_pts, sub_out, *c->fill);
            }
        }
        );
        return {};
    }

    /// @brief CRTP mixin providing `eval_or`, `eval_batch`, `eval_batch_into`, `eval_batch_par`,
    /// and `eval_batch_into_par` for every concrete interpolator.
    template <typename Derived, typename PointT, typename OutputT> class InterpolatorBase
    {
    public:
        using Point = PointT;
        using Output = OutputT;

        /// @brief Evaluates at `point` or returns `fill` when `eval(point)` yields `std::nullopt`.
        [[nodiscard]] OutputT eval_or(const PointT& point, const OutputT& fill) const noexcept
        {
            const auto val = derived().eval(point);
            return val.has_value() ? *val : fill;
        }

        /// @brief Evaluates at every point and returns a newly allocated vector of optional outputs.
        [[nodiscard]] std::vector<std::optional<OutputT>> eval_batch(std::span<const PointT> points) const
        {
            std::vector<std::optional<OutputT>> out;
            out.reserve(points.size());
            for (const auto& pt : points)
            {
                out.push_back(derived().eval(pt));
            }
            return out;
        }

        /// @brief Evaluates at every point into `out`, filling missing values with `fill` and allocating nothing.
        [[nodiscard]] std::expected<void, InterpolateError> eval_batch_into(
            std::span<const PointT> points, std::span<OutputT> out, const OutputT& fill
        ) const noexcept
        {
            if (points.size() != out.size())
            {
                return std::unexpected(InterpolateError::length_mismatch(points.size(), out.size()));
            }
            detail::default_eval_batch_into_range(derived(), points, out, fill);
            return {};
        }

        /// @brief Evaluates at every point using adaptive OpenMP chunking.
        [[nodiscard]] std::vector<std::optional<OutputT>> eval_batch_par(std::span<const PointT> points) const
        {
            return ::cxxinterp::eval_batch_par(derived(), points);
        }

        /// @brief Evaluates at every point into `out` using adaptive OpenMP chunking.
        [[nodiscard]] std::expected<void, InterpolateError> eval_batch_into_par(
            std::span<const PointT> points, std::span<OutputT> out, const OutputT& fill
        ) const
        {
            return ::cxxinterp::eval_batch_into_par(derived(), points, out, fill);
        }

    protected:
        InterpolatorBase() = default;
        ~InterpolatorBase() = default;
        InterpolatorBase(const InterpolatorBase&) = default;
        InterpolatorBase& operator=(const InterpolatorBase&) = default;
        InterpolatorBase(InterpolatorBase&&) noexcept = default;
        InterpolatorBase& operator=(InterpolatorBase&&) noexcept = default;

    private:
        [[nodiscard]] const Derived& derived() const noexcept { return static_cast<const Derived&>(*this); }
    };

}  // namespace cxxinterp
