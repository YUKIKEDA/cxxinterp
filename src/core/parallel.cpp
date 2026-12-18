// SPDX-License-Identifier: Apache-2.0
/// @file parallel.cpp
/// @brief Adaptive OpenMP parallel batch execution with cold-cache chunk floor capping.

#include "cxxinterp/core/interpolator.hpp"

#ifdef _OPENMP
#    include <omp.h>
#endif

#include <algorithm>
#include <chrono>
#include <cstddef>

namespace cxxinterp::detail
{

    namespace
    {

        constexpr std::size_t k_first_timed = 16U;

#ifdef _OPENMP
        constexpr std::size_t k_grow_factor = 16U;
        constexpr std::size_t k_shortest_chunk = 16U;
        constexpr std::size_t k_max_chunks_per_thread = 8U;
        constexpr double k_trusted_sec = 2.0e-6;
        constexpr double k_worth_sec = 100.0e-6;
        constexpr double k_chunk_target_sec = 10.0e-6;

        struct LeadDecision
        {
            std::size_t from = 0U;
            std::size_t chunk = 0U;
        };

        [[nodiscard]] LeadDecision lead_timing(
            std::size_t n, std::size_t max_threads, const void* ctx, ChunkEvalFn eval_serial_range
        )
        {
            using Clock = std::chrono::steady_clock;
            std::size_t from = 0U;
            std::size_t timed = k_first_timed;
            for (;;)
            {
                const std::size_t to = std::min(n, from + timed);
                const auto t0 = Clock::now();
                eval_serial_range(ctx, from, to);
                const auto t1 = Clock::now();
                const std::size_t points = to - from;
                from = to;
                const double took = std::chrono::duration<double>(t1 - t0).count();
                if (took >= k_trusted_sec)
                {
                    const double per_point = took / static_cast<double>(points);
                    const std::size_t rem = n - from;
                    const double ahead = per_point * static_cast<double>(rem);
                    if (ahead >= k_worth_sec)
                    {
                        const auto fitting = static_cast<std::size_t>(k_chunk_target_sec / per_point);
                        const std::size_t max_tasks = std::max<std::size_t>(1U, max_threads * k_max_chunks_per_thread);
                        const std::size_t min_for_cap = rem / max_tasks;
                        const std::size_t target_fitting = std::max(fitting, min_for_cap);
                        const std::size_t chunk =
                            std::max<std::size_t>(1U, target_fitting / k_shortest_chunk) * k_shortest_chunk;
                        return LeadDecision{.from = from, .chunk = chunk};
                    }
                    return LeadDecision{.from = from, .chunk = 0U};
                }
                timed *= k_grow_factor;
                if (n - from <= timed)
                {
                    return LeadDecision{.from = from, .chunk = 0U};
                }
            }
        }
#endif

    }  // namespace

    void execute_adaptive_parallel_batch(std::size_t total_points, const void* ctx, ChunkEvalFn eval_serial_range)
    {
        if (total_points <= k_first_timed)
        {
            eval_serial_range(ctx, 0U, total_points);
            return;
        }
#ifdef _OPENMP
        const int raw_threads = omp_get_max_threads();
        if (omp_in_parallel() != 0 || raw_threads <= 1)
        {
            eval_serial_range(ctx, 0U, total_points);
            return;
        }
        const auto max_threads = static_cast<std::size_t>(raw_threads);
        const LeadDecision decision = lead_timing(total_points, max_threads, ctx, eval_serial_range);
        if (decision.from >= total_points)
        {
            return;
        }
        if (decision.chunk == 0U)
        {
            eval_serial_range(ctx, decision.from, total_points);
            return;
        }
        const std::size_t rem = total_points - decision.from;
        const std::size_t n_chunks = ((rem + decision.chunk) - 1U) / decision.chunk;
        const auto signed_chunks = static_cast<std::ptrdiff_t>(n_chunks);
#    pragma omp parallel for schedule(dynamic, 1)
        for (std::ptrdiff_t c = 0; c < signed_chunks; ++c)
        {
            const std::size_t begin = decision.from + (static_cast<std::size_t>(c) * decision.chunk);
            const std::size_t end = std::min(total_points, begin + decision.chunk);
            eval_serial_range(ctx, begin, end);
        }
#else
        eval_serial_range(ctx, 0U, total_points);
#endif
    }

}  // namespace cxxinterp::detail
