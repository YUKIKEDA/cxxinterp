// SPDX-License-Identifier: Apache-2.0
/// @file core_test.cpp
/// @brief Unit and negative tests for error diagnostics, value ops, validation order, and interval search.

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/extrapolate.hpp"
#include "cxxinterp/core/interpolator.hpp"
#include "cxxinterp/core/scalar.hpp"
#include "cxxinterp/core/search.hpp"
#include "cxxinterp/core/validate.hpp"
#include "cxxinterp/core/value.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <vector>

namespace
{

    using cxxinterp::ErrorCode;
    using cxxinterp::InterpolateError;
    using cxxinterp::ParamReasonKind;
    using cxxinterp::ValueOps;

    TEST(ErrorTest, FormatsAllVariantsAndAccessors)
    {
        const auto insufficient = InterpolateError::insufficient_points(4U, 2U);
        EXPECT_EQ(insufficient.code(), ErrorCode::InsufficientPoints);
        EXPECT_EQ(insufficient.required(), 4U);
        EXPECT_EQ(insufficient.actual(), 2U);
        EXPECT_EQ(insufficient.message(), "insufficient points: required 4, got 2");

        const auto mismatch = InterpolateError::length_mismatch(3U, 5U);
        EXPECT_EQ(mismatch.expected(), 3U);
        EXPECT_EQ(mismatch.actual(), 5U);
        EXPECT_EQ(mismatch.message(), "length mismatch: expected 3, got 5");

        const auto non_finite = InterpolateError::non_finite(7U);
        EXPECT_EQ(non_finite.index(), 7U);
        EXPECT_EQ(non_finite.message(), "non-finite value at index 7");

        const auto not_sorted = InterpolateError::not_sorted(2U);
        EXPECT_EQ(not_sorted.index(), 2U);
        EXPECT_EQ(not_sorted.message(), "coordinates are not strictly increasing at index 2");

        const auto dup = InterpolateError::duplicate_points(1U, 2U);
        EXPECT_EQ(dup.first(), 1U);
        EXPECT_EQ(dup.second(), 2U);
        EXPECT_EQ(dup.message(), "duplicate points at indices 1 and 2");

        const auto too_large = InterpolateError::invalid_parameter_too_large("nu", 15U);
        EXPECT_EQ(too_large.param_name(), "nu");
        EXPECT_EQ(too_large.param_reason(), ParamReasonKind::TooLarge);
        EXPECT_EQ(too_large.param_bound(), 15U);
        EXPECT_EQ(too_large.message(), "invalid parameter `nu`: larger than 15");

        const auto lower = InterpolateError::lower_dimensional(1U);
        EXPECT_EQ(lower.affine_dim(), 1U);
        EXPECT_EQ(
            lower.message(), "the points cannot be triangulated: the points lie in an affine subspace of dimension 1"
        );
    }

    TEST(ValueTest, ScalarAndArrayOperations)
    {
        EXPECT_DOUBLE_EQ((ValueOps<double, double>::axpy(2.0, 3.0, 4.0)), 14.0);
        const std::array<double, 3> a{1.0, 2.0, 3.0};
        const std::array<double, 3> b{10.0, 20.0, 30.0};
        const auto res = ValueOps<std::array<double, 3>, double>::axpy(a, 2.0, b);
        EXPECT_EQ(res, (std::array<double, 3>{21.0, 42.0, 63.0}));
        EXPECT_FALSE(
            (ValueOps<std::array<double, 2>, double>::all_finite({1.0, std::numeric_limits<double>::infinity()}))
        );
    }

    TEST(ValidateTest, EnforcesStrictValidationOrder)
    {
        const std::vector<double> x{0.0, std::numeric_limits<double>::quiet_NaN(), 2.0};
        const std::vector<double> y_short{1.0, 2.0};
        const auto err1 = cxxinterp::detail::check_coordinates_and_values<double, double>(x, y_short, x.size(), 2U);
        ASSERT_FALSE(err1.has_value());
        EXPECT_EQ(err1.error().code(), ErrorCode::LengthMismatch);

        const std::vector<double> x1{std::numeric_limits<double>::quiet_NaN()};
        const std::vector<double> y1{1.0};
        const auto err2 = cxxinterp::detail::check_coordinates_and_values<double, double>(x1, y1, 1U, 2U);
        ASSERT_FALSE(err2.has_value());
        EXPECT_EQ(err2.error().code(), ErrorCode::InsufficientPoints);

        const std::vector<double> x3{0.0, 1.0, std::numeric_limits<double>::quiet_NaN()};
        const std::vector<double> y3{std::numeric_limits<double>::quiet_NaN(), 1.0, 1.0};
        const auto err3 = cxxinterp::detail::check_coordinates_and_values<double, double>(x3, y3, 3U, 2U);
        ASSERT_FALSE(err3.has_value());
        EXPECT_EQ(err3.error(), InterpolateError::non_finite(2U));

        const std::vector<double> x4{0.0, 0.0, -1.0};
        const std::vector<double> y4{1.0, 1.0, 1.0};
        const auto err4 = cxxinterp::detail::check_coordinates_and_values<double, double>(x4, y4, 3U, 2U);
        ASSERT_FALSE(err4.has_value());
        EXPECT_EQ(err4.error(), InterpolateError::duplicate_points(0U, 1U));
    }

    TEST(SearchTest, GuessingMatchesBinarySearchAcrossEvenAndUnevenGrids)
    {
        std::vector<double> even(97U);
        for (std::size_t i = 0U; i < even.size(); ++i)
        {
            even[i] = (0.1 * static_cast<double>(i)) - 3.0;
        }
        EXPECT_TRUE(cxxinterp::detail::is_evenly_spaced<double>(even));
        const auto inv_span = cxxinterp::detail::compute_inv_span<double>(even, true);
        for (std::size_t i = 0U; i + 1U < even.size(); ++i)
        {
            const double mid = 0.5 * (even[i] + even[i + 1U]);
            EXPECT_EQ(
                cxxinterp::detail::locate_guessing<double>(even, inv_span, mid),
                cxxinterp::detail::locate_interval<double>(even, mid)
            );
            EXPECT_EQ(
                cxxinterp::detail::locate_guessing<double>(even, inv_span, even[i]),
                cxxinterp::detail::locate_interval<double>(even, even[i])
            );
        }

        std::vector<double> growing(60U);
        for (std::size_t i = 0U; i < growing.size(); ++i)
        {
            growing[i] = std::pow(1.07, static_cast<double>(i));
        }
        EXPECT_FALSE(cxxinterp::detail::is_evenly_spaced<double>(growing));
    }

    struct CustomRamp : cxxinterp::InterpolatorBase<CustomRamp, double, double>
    {
        [[nodiscard]] std::optional<double> eval(const double& x) const noexcept
        {
            if (x >= 0.0 && x <= 1.0)
            {
                return 2.0 * x;
            }
            return std::nullopt;
        }
    };

    TEST(ParallelTest, CustomInterpolatorMatchesSerialAndParallelBitForBit)
    {
        const CustomRamp ramp;
        std::vector<double> queries(5000U);
        for (std::size_t i = 0U; i < queries.size(); ++i)
        {
            queries[i] = static_cast<double>(i) / 4000.0;
        }
        std::vector<double> serial(queries.size());
        std::vector<double> parallel(queries.size());
        ASSERT_TRUE(ramp.eval_batch_into(queries, serial, -1.0).has_value());
        ASSERT_TRUE(ramp.eval_batch_into_par(queries, parallel, -1.0).has_value());
        EXPECT_EQ(serial, parallel);

        const auto opt_par = ramp.eval_batch_par(queries);
        ASSERT_EQ(opt_par.size(), queries.size());
        for (std::size_t i = 0U; i < queries.size(); ++i)
        {
            const auto& opt_val = opt_par[i];
            if (opt_val.has_value())
            {
                EXPECT_DOUBLE_EQ(*opt_val, serial[i]);
            }
            else
            {
                EXPECT_DOUBLE_EQ(serial[i], -1.0);
            }
        }
    }

}  // namespace
