// SPDX-License-Identifier: Apache-2.0
/// @file interp_bench.cpp
/// @brief Google Benchmark suite measuring construction, serial batch, and parallel batch throughput.

#include "cxxinterp/cxxinterp.hpp"

#include <benchmark/benchmark.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace
{

    using cxxinterp::Linear1D;
    using cxxinterp::LinearNDInterpolator;
    using cxxinterp::Nearest1D;
    using cxxinterp::NearestKind;
    using cxxinterp::NearestNDInterpolator;

    [[nodiscard]] double next_unit(std::uint64_t& state) noexcept
    {
        state = (state * 6364136223846793005ULL) + 1442695040888963407ULL;
        return static_cast<double>(state >> 11U) / static_cast<double>(1ULL << 53U);
    }

    void bm_linear1d_construct(benchmark::State& state)
    {
        const auto n = static_cast<std::size_t>(state.range(0));
        std::vector<double> x(n);
        std::vector<double> y(n);
        for (std::size_t i = 0U; i < n; ++i)
        {
            x[i] = static_cast<double>(i) * 0.01;
            y[i] = std::sin(x[i]);
        }
        for ([[maybe_unused]] auto _ : state)
        {
            auto lin = Linear1D<double>::create(x, y);
            benchmark::DoNotOptimize(lin);
        }
        state.SetItemsProcessed(static_cast<std::int64_t>(state.iterations()) * static_cast<std::int64_t>(n));
    }

    void bm_linear1d_eval_batch(benchmark::State& state)
    {
        const auto n = static_cast<std::size_t>(state.range(0));
        const auto m = static_cast<std::size_t>(state.range(1));
        const bool sorted = (state.range(2) != 0);
        std::vector<double> x(n);
        std::vector<double> y(n);
        for (std::size_t i = 0U; i < n; ++i)
        {
            x[i] = static_cast<double>(i) / static_cast<double>(n - 1U);
            y[i] = std::sin(6.0 * x[i]);
        }
        const auto lin = Linear1D<double>::create(x, y).value();
        std::vector<double> queries(m);
        std::uint64_t rng = 17ULL;
        for (std::size_t k = 0U; k < m; ++k)
        {
            queries[k] = sorted ? static_cast<double>(k) / static_cast<double>(m - 1U) : next_unit(rng);
        }
        std::vector<double> out(m);
        for ([[maybe_unused]] auto _ : state)
        {
            auto res = lin.eval_batch_into(queries, out, 0.0);
            benchmark::DoNotOptimize(res);
            benchmark::DoNotOptimize(out.data());
            benchmark::ClobberMemory();
        }
        state.SetItemsProcessed(static_cast<std::int64_t>(state.iterations()) * static_cast<std::int64_t>(m));
    }

    void bm_nearest1d_eval_batch(benchmark::State& state)
    {
        const auto n = static_cast<std::size_t>(state.range(0));
        const auto m = static_cast<std::size_t>(state.range(1));
        std::vector<double> x(n);
        std::vector<double> y(n);
        for (std::size_t i = 0U; i < n; ++i)
        {
            x[i] = static_cast<double>(i) / static_cast<double>(n - 1U);
            y[i] = std::cos(4.0 * x[i]);
        }
        const auto nr = Nearest1D<double>::create(x, y, NearestKind::Nearest).value();
        std::vector<double> queries(m);
        std::uint64_t rng = 31ULL;
        for (std::size_t k = 0U; k < m; ++k)
        {
            queries[k] = next_unit(rng);
        }
        std::vector<double> out(m);
        for ([[maybe_unused]] auto _ : state)
        {
            auto res = nr.eval_batch_into(queries, out, 0.0);
            benchmark::DoNotOptimize(res);
            benchmark::DoNotOptimize(out.data());
            benchmark::ClobberMemory();
        }
        state.SetItemsProcessed(static_cast<std::int64_t>(state.iterations()) * static_cast<std::int64_t>(m));
    }

    template <std::size_t D> void bm_nearest_nd_construct(benchmark::State& state)
    {
        const auto n = static_cast<std::size_t>(state.range(0));
        std::uint64_t rng = 101ULL;
        std::vector<std::array<double, D>> pts(n);
        std::vector<double> vals(n);
        for (std::size_t i = 0U; i < n; ++i)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                pts[i][d] = next_unit(rng);
            }
            vals[i] = static_cast<double>(i);
        }
        for ([[maybe_unused]] auto _ : state)
        {
            auto nn = NearestNDInterpolator<D>::create(pts, vals);
            benchmark::DoNotOptimize(nn);
        }
        state.SetItemsProcessed(static_cast<std::int64_t>(state.iterations()) * static_cast<std::int64_t>(n));
    }

    template <std::size_t D> void bm_nearest_nd_eval(benchmark::State& state)
    {
        const auto n = static_cast<std::size_t>(state.range(0));
        const auto m = static_cast<std::size_t>(state.range(1));
        const bool par = (state.range(2) != 0);
        std::uint64_t rng = 202ULL;
        std::vector<std::array<double, D>> pts(n);
        std::vector<double> vals(n);
        for (std::size_t i = 0U; i < n; ++i)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                pts[i][d] = next_unit(rng);
            }
            vals[i] = static_cast<double>(i);
        }
        const auto nn = NearestNDInterpolator<D>::create(pts, vals).value();
        std::vector<std::array<double, D>> queries(m);
        for (std::size_t k = 0U; k < m; ++k)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                queries[k][d] = next_unit(rng);
            }
        }
        std::vector<double> out(m);
        for ([[maybe_unused]] auto _ : state)
        {
            auto res = par ? nn.eval_batch_into_par(queries, out, 0.0) : nn.eval_batch_into(queries, out, 0.0);
            benchmark::DoNotOptimize(res);
            benchmark::DoNotOptimize(out.data());
            benchmark::ClobberMemory();
        }
        state.SetItemsProcessed(static_cast<std::int64_t>(state.iterations()) * static_cast<std::int64_t>(m));
    }

    template <std::size_t D> void bm_linear_nd_construct(benchmark::State& state)
    {
        const auto n = static_cast<std::size_t>(state.range(0));
        std::uint64_t rng = 303ULL;
        std::vector<std::array<double, D>> pts(n);
        std::vector<double> vals(n);
        for (std::size_t i = 0U; i < n; ++i)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                pts[i][d] = next_unit(rng);
            }
            vals[i] = pts[i][0U] + pts[i][1U];
        }
        for ([[maybe_unused]] auto _ : state)
        {
            auto lin = LinearNDInterpolator<D>::create(pts, vals);
            benchmark::DoNotOptimize(lin);
        }
        state.SetItemsProcessed(static_cast<std::int64_t>(state.iterations()) * static_cast<std::int64_t>(n));
    }

    template <std::size_t D> void bm_linear_nd_eval(benchmark::State& state)
    {
        const auto n = static_cast<std::size_t>(state.range(0));
        const auto m = static_cast<std::size_t>(state.range(1));
        const bool par = (state.range(2) != 0);
        std::uint64_t rng = 404ULL;
        std::vector<std::array<double, D>> pts(n);
        std::vector<double> vals(n);
        for (std::size_t i = 0U; i < n; ++i)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                pts[i][d] = next_unit(rng);
            }
            vals[i] = std::sin(pts[i][0U]) + std::cos(pts[i][1U]);
        }
        const auto lin = LinearNDInterpolator<D>::create(pts, vals).value();
        std::vector<std::array<double, D>> queries(m);
        for (std::size_t k = 0U; k < m; ++k)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                queries[k][d] = next_unit(rng);
            }
        }
        std::vector<double> out(m);
        for ([[maybe_unused]] auto _ : state)
        {
            auto res = par ? lin.eval_batch_into_par(queries, out, 0.0) : lin.eval_batch_into(queries, out, 0.0);
            benchmark::DoNotOptimize(res);
            benchmark::DoNotOptimize(out.data());
            benchmark::ClobberMemory();
        }
        state.SetItemsProcessed(static_cast<std::int64_t>(state.iterations()) * static_cast<std::int64_t>(m));
    }

    BENCHMARK(bm_linear1d_construct)->Arg(1000)->Arg(10000);
    BENCHMARK(bm_linear1d_eval_batch)->Args({10000, 100000, 0})->Args({10000, 100000, 1});
    BENCHMARK(bm_nearest1d_eval_batch)->Args({10000, 100000});
    BENCHMARK(bm_nearest_nd_construct<2>)->Arg(10000)->Arg(100000);
    BENCHMARK(bm_nearest_nd_construct<3>)->Arg(10000)->Arg(100000);
    BENCHMARK(bm_nearest_nd_eval<2>)->Args({100000, 100000, 0})->Args({100000, 100000, 1});
    BENCHMARK(bm_nearest_nd_eval<3>)->Args({100000, 100000, 0})->Args({100000, 100000, 1});
    BENCHMARK(bm_linear_nd_construct<2>)->Arg(1000)->Arg(10000);
    BENCHMARK(bm_linear_nd_construct<3>)->Arg(1000)->Arg(10000);
    BENCHMARK(bm_linear_nd_eval<2>)->Args({10000, 100000, 0})->Args({10000, 100000, 1});
    BENCHMARK(bm_linear_nd_eval<3>)->Args({10000, 100000, 0})->Args({10000, 100000, 1});

}  // namespace

BENCHMARK_MAIN();
