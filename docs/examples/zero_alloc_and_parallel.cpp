// SPDX-License-Identifier: Apache-2.0
/// @file zero_alloc_and_parallel.cpp
/// @brief How-to example demonstrating generic InterpolatorConcept, zero-allocation batching, hints, and PPoly.

#include <array>
#include <cmath>
#include <cstdio>
#include <cxxinterp/cxxinterp.hpp>
#include <exception>
#include <iostream>
#include <span>
#include <vector>

namespace
{

    // [generic_concept]
    template <cxxinterp::InterpolatorConcept I>
    [[nodiscard]] I::Output eval_with_fallback(
        const I& interp, const typename I::Point& query, const typename I::Output& fallback
    ) noexcept
    {
        return interp.eval_or(query, fallback);
    }

    // [end]

}  // namespace

namespace
{

    int run_example()
    {
        using cxxinterp::Extrapolate;
        using cxxinterp::Hint;
        using cxxinterp::Linear1D;
        using cxxinterp::PPoly;
        using cxxinterp::Scalar;
        using cxxinterp::Value;
        using cxxinterp::ValueOps;

        static_assert(Scalar<float> && Scalar<double>);
        static_assert(Value<double, double> && Value<std::array<double, 3>, double>);

        // [batch_and_hint]
        std::vector<double> grid(101U);
        std::vector<double> values(101U);
        for (std::size_t i = 0U; i < grid.size(); ++i)
        {
            grid[i] = static_cast<double>(i) * 0.01;
            values[i] = std::sin(grid[i]);
        }
        const auto interp = Linear1D<double>::create(grid, values).value();

        std::vector<double> queries(1000U);
        for (std::size_t k = 0U; k < queries.size(); ++k)
        {
            queries[k] = static_cast<double>(k) / 999.0;
        }

        // Pre-allocate caller-owned buffers once; subsequent calls perform zero heap allocations.
        std::vector<double> serial_out(queries.size(), 0.0);
        std::vector<double> parallel_out(queries.size(), 0.0);
        if (!interp.eval_batch_into(queries, serial_out, -1.0)
            || !interp.eval_batch_into_par(queries, parallel_out, -1.0))
        {
            return 1;
        }

        Hint hint{};
        double stream_sum = 0.0;
        for (const double q : queries)
        {
            stream_sum += interp.eval_hinted(q, hint).value_or(0.0);
        }
        // [end]

        // [ppoly_direct]
        // Construct a quadratic piecewise polynomial p(x) = 2*(x - x_i)^2 + 3*(x - x_i) + 1 on [0, 1] and [1, 2].
        const std::array<double, 3> bp{0.0, 1.0, 2.0};
        const std::array<double, 6> coeffs{
            2.0,
            3.0,
            1.0,
            2.0,
            7.0,
            6.0,
        };
        const auto quad = PPoly<double>::create(bp, coeffs, 2U).value();
        const auto quad_owned = PPoly<double>::from_owned(
            std::vector<double>(bp.begin(), bp.end()), std::vector<double>(coeffs.begin(), coeffs.end()), 2U
        )
                                    .value();
        const auto quad_fast = PPoly<double>::from_checked(
            std::vector<double>(bp.begin(), bp.end()), std::vector<double>(coeffs.begin(), coeffs.end()), 2U,
            Extrapolate::Extend
        );
        // [end]

        // [value_ops]
        using Vec2 = std::array<double, 2>;
        const Vec2 z = ValueOps<Vec2, double>::zero();
        const Vec2 comb = ValueOps<Vec2, double>::axpy(z, 0.5, Vec2{4.0, -8.0});
        const bool finite_ok = ValueOps<Vec2, double>::all_finite(comb);
        // [end]

        const auto opt_batch = interp.eval_batch(std::span<const double>(queries).subspan(0U, 8U));
        const auto opt_par = interp.eval_batch_par(std::span<const double>(queries).subspan(0U, 8U));

        std::cout << "evenly_spaced = " << quad.evenly_spaced() << ", degree = " << quad.degree()
                  << ", inv_span = " << quad.inv_span() << '\n';
        std::cout << "hint.interval = " << hint.interval << ", stream_sum = " << stream_sum << '\n';

        if (serial_out != parallel_out || opt_batch != opt_par)
        {
            return 2;
        }
        if (quad.breakpoints().size() != 3U || quad.coefficients().size() != 6U || quad.degree() != 2U)
        {
            return 3;
        }
        if (std::abs(eval_with_fallback(quad_owned, 0.5, -1.0) - quad_fast.eval_or(0.5, -2.0)) > 1.0e-12)
        {
            return 4;
        }
        if (!finite_ok || std::abs(comb[0] - 2.0) > 1.0e-12 || std::abs(comb[1] + 4.0) > 1.0e-12)
        {
            return 5;
        }
        return 0;
    }

}  // namespace

int main()
{
    try
    {
        return run_example();
    }
    catch (const std::exception& e)
    {
        (void)std::fputs(e.what(), stderr);
        (void)std::fputc('\n', stderr);
        return 99;
    }
    catch (...)
    {
        return 99;
    }
}
