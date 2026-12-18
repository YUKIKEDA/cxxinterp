// SPDX-License-Identifier: Apache-2.0
/// @file oned_test.cpp
/// @brief Unit, property, and negative tests for PPoly, Linear1D, and Nearest1D.

#include "cxxinterp/oned/linear.hpp"
#include "cxxinterp/oned/nearest.hpp"
#include "cxxinterp/oned/ppoly.hpp"

#include <gtest/gtest.h>

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace
{

    using cxxinterp::ErrorCode;
    using cxxinterp::Extrapolate;
    using cxxinterp::Hint;
    using cxxinterp::Linear1D;
    using cxxinterp::Nearest1D;
    using cxxinterp::NearestKind;
    using cxxinterp::PPoly;

    constexpr double k_nan = std::numeric_limits<double>::quiet_NaN();

    TEST(PPolyTest, EvaluatesDerivativesAndIntegrals)
    {
        // x^3 on [0, 2].
        const std::vector<double> bp{0.0, 2.0};
        const std::vector<double> cf{1.0, 0.0, 0.0, 0.0};
        auto p = PPoly<double>::create(bp, cf, 3U);
        ASSERT_TRUE(p.has_value());
        EXPECT_DOUBLE_EQ(p->eval(1.5).value_or(k_nan), 3.375);
        EXPECT_DOUBLE_EQ(p->eval_derivative(2.0, 1U).value_or(k_nan), 12.0);
        EXPECT_DOUBLE_EQ(p->integrate(0.0, 2.0).value_or(k_nan), 4.0);
        EXPECT_DOUBLE_EQ(p->integrate(2.0, 0.0).value_or(k_nan), -4.0);

        auto dp = p->derivative(1U);
        ASSERT_TRUE(dp.has_value());
        EXPECT_EQ(dp->degree(), 2U);
        EXPECT_DOUBLE_EQ(dp->eval(2.0).value_or(k_nan), 12.0);

        auto ap = dp->antiderivative(1U);
        ASSERT_TRUE(ap.has_value());
        EXPECT_EQ(ap->degree(), 3U);
        EXPECT_DOUBLE_EQ(ap->eval(2.0).value_or(k_nan), 8.0);

        // Degree-5 general Horner and multi-interval integration preserving even_ and inv_span_.
        const std::vector<double> bp_even{0.0, 1.0, 2.0, 3.0};
        const std::vector<double> cf_deg5{
            1.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            1.0,
            0.0,
            0.0,
            0.0,
            0.0,
            2.0,
            1.0,
            0.0,
            0.0,
            0.0,
            0.0,
            3.0,
        };
        auto p5 = PPoly<double>::create(bp_even, cf_deg5, 5U);
        ASSERT_TRUE(p5.has_value());
        EXPECT_TRUE(p5->evenly_spaced());
        EXPECT_DOUBLE_EQ(p5->inv_span(), 1.0);
        EXPECT_DOUBLE_EQ(p5->eval(1.5).value_or(k_nan), 2.0 + std::pow(0.5, 5));
        EXPECT_NEAR(p5->integrate(0.0, 3.0).value_or(k_nan), 6.5, 1.0e-13);

        auto dp5 = p5->derivative(2U);
        ASSERT_TRUE(dp5.has_value());
        EXPECT_TRUE(dp5->evenly_spaced());
        EXPECT_DOUBLE_EQ(dp5->inv_span(), 1.0);
        EXPECT_DOUBLE_EQ(dp5->eval(1.5).value_or(k_nan), 20.0 * std::pow(0.5, 3));
    }

    TEST(Linear1DTest, ExactKnotsExtrapolationMultiOutputAndParallel)
    {
        const std::vector<double> x{0.0, 1.0, 3.0};
        const std::vector<double> y{0.0, 10.0, 30.0};
        auto lin_res = Linear1D<double>::create(x, y);
        ASSERT_TRUE(lin_res.has_value());
        const auto& lin = *lin_res;
        EXPECT_EQ(lin.extrapolate(), Extrapolate::Clamp);
        EXPECT_EQ(lin.domain(), (std::pair<double, double>{0.0, 3.0}));
        EXPECT_DOUBLE_EQ(lin.eval(0.5).value_or(k_nan), 5.0);
        EXPECT_EQ(std::bit_cast<std::uint64_t>(lin.eval(3.0).value_or(k_nan)), std::bit_cast<std::uint64_t>(30.0));
        EXPECT_DOUBLE_EQ(lin.eval(-2.0).value_or(k_nan), 0.0);
        EXPECT_DOUBLE_EQ(lin.eval(9.0).value_or(k_nan), 30.0);
        EXPECT_FALSE(lin.eval(k_nan).has_value());

        const auto extended = lin.with_extrapolate(Extrapolate::Extend);
        EXPECT_DOUBLE_EQ(extended.eval(4.0).value_or(k_nan), 40.0);

        const auto periodic = lin.with_extrapolate(Extrapolate::Periodic);
        EXPECT_DOUBLE_EQ(periodic.eval(4.0).value_or(k_nan), 10.0);

        const auto forbid = lin.with_extrapolate(Extrapolate::Forbid);
        EXPECT_FALSE(forbid.eval(4.0).has_value());
        EXPECT_DOUBLE_EQ(forbid.eval_or(4.0, -7.0), -7.0);

        // Multi-output and float32 support.
        const std::vector<float> xf{0.0F, 2.0F};
        const std::vector<std::array<float, 2>> yf{
            {0.0F, 1.0F},
            {4.0F, 5.0F}
        };
        auto multi = Linear1D<float, std::array<float, 2>>::create(xf, yf);
        ASSERT_TRUE(multi.has_value());
        const auto m_val = multi->eval(0.5F);
        if (!m_val.has_value())
        {
            ADD_FAILURE() << "Expected multi-output evaluation";
            return;
        }
        EXPECT_EQ(*m_val, (std::array<float, 2>{1.0F, 2.0F}));

        // Nearly-even grid (within 1/16 slack) exercising locate_guessing ±1 neighbor and sorted/descending batches.
        std::vector<double> x_near(129U);
        std::vector<double> y_near(129U);
        for (std::size_t i = 0U; i < x_near.size(); ++i)
        {
            const double jitter = (i > 0U && i + 1U < x_near.size()) ? (0.02 * std::sin(static_cast<double>(i))) : 0.0;
            x_near[i] = static_cast<double>(i) + jitter;
            y_near[i] = std::cos(0.1 * x_near[i]);
        }
        auto near_lin = Linear1D<double>::create(x_near, y_near);
        ASSERT_TRUE(near_lin.has_value());
        EXPECT_TRUE(near_lin->as_ppoly().evenly_spaced());

        std::vector<double> desc_q(512U);
        for (std::size_t k = 0U; k < desc_q.size(); ++k)
        {
            desc_q[k] = 128.0 - (128.0 * static_cast<double>(k) / static_cast<double>(desc_q.size() - 1U));
        }
        std::vector<double> desc_out(desc_q.size());
        ASSERT_TRUE(near_lin->eval_batch_into(desc_q, desc_out, k_nan).has_value());
        for (std::size_t k = 0U; k < desc_q.size(); ++k)
        {
            EXPECT_EQ(
                std::bit_cast<std::uint64_t>(near_lin->eval(desc_q[k]).value_or(k_nan)),
                std::bit_cast<std::uint64_t>(desc_out[k])
            );
        }

        // Hinted and parallel batch bit-identical.
        std::vector<double> queries(10000U);
        for (std::size_t i = 0U; i < queries.size(); ++i)
        {
            queries[i] = -0.5 + ((4.0 * static_cast<double>(i)) / static_cast<double>(queries.size()));
        }
        std::vector<double> serial(queries.size());
        std::vector<double> parallel(queries.size());
        ASSERT_TRUE(forbid.eval_batch_into(queries, serial, -99.0).has_value());
        ASSERT_TRUE(forbid.eval_batch_into_par(queries, parallel, -99.0).has_value());
        Hint hint{};
        for (std::size_t i = 0U; i < queries.size(); ++i)
        {
            EXPECT_EQ(std::bit_cast<std::uint64_t>(serial[i]), std::bit_cast<std::uint64_t>(parallel[i]));
            EXPECT_EQ(
                std::bit_cast<std::uint64_t>(forbid.eval_hinted(queries[i], hint).value_or(-99.0)),
                std::bit_cast<std::uint64_t>(serial[i])
            );
        }

        // Slope overflow error.
        const std::vector<double> ox{0.0, 1.0e-300};
        const std::vector<double> oy{0.0, 1.0e10};
        const auto bad = Linear1D<double>::create(ox, oy);
        ASSERT_FALSE(bad.has_value());
        EXPECT_EQ(bad.error().code(), ErrorCode::NonFinite);
        EXPECT_EQ(bad.error().index(), 1U);
    }

    TEST(Nearest1DTest, AllFourKindsAndExtrapolation)
    {
        const std::vector<double> x{0.0, 1.0, 3.0};
        const std::vector<double> y{0.0, 10.0, 30.0};

        auto n_left = Nearest1D<double>::create(x, y, NearestKind::Nearest);
        auto n_right = Nearest1D<double>::create(x, y, NearestKind::NearestUp);
        auto n_prev = Nearest1D<double>::create(x, y, NearestKind::Previous);
        auto n_next = Nearest1D<double>::create(x, y, NearestKind::Next);
        ASSERT_TRUE(n_left && n_right && n_prev && n_next);

        EXPECT_DOUBLE_EQ(n_left->eval(2.0).value_or(k_nan), 10.0);
        EXPECT_DOUBLE_EQ(n_right->eval(2.0).value_or(k_nan), 30.0);
        EXPECT_DOUBLE_EQ(n_prev->eval(1.5).value_or(k_nan), 10.0);
        EXPECT_DOUBLE_EQ(n_next->eval(1.5).value_or(k_nan), 30.0);
        EXPECT_FALSE(n_left->eval(4.0).has_value());
        EXPECT_DOUBLE_EQ(n_left->with_extrapolate(Extrapolate::Clamp).eval(4.0).value_or(k_nan), 30.0);
        EXPECT_DOUBLE_EQ(n_next->with_extrapolate(Extrapolate::Periodic).eval(3.5).value_or(k_nan), 10.0);
    }

}  // namespace
