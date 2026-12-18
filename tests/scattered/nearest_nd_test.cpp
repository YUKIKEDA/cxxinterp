// SPDX-License-Identifier: Apache-2.0
/// @file nearest_nd_test.cpp
/// @brief Unit, property, and negative tests for NearestNDInterpolator and FlatKdTree.

#include "cxxinterp/scattered/nearest_nd.hpp"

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
    using cxxinterp::NearestNDInterpolator;

    constexpr double k_nan = std::numeric_limits<double>::quiet_NaN();

    [[nodiscard]] double next_rand(std::uint64_t& state) noexcept
    {
        state = (state * 6364136223846793005ULL) + 1442695040888963407ULL;
        return static_cast<double>(state >> 11U) / static_cast<double>(1ULL << 53U);
    }

    TEST(NearestNDTest, BruteForceOracleAgreementAcrossDimensions)
    {
        std::uint64_t rng = 42ULL;
        std::vector<std::array<double, 3>> pts(300U);
        std::vector<double> vals(300U);
        for (std::size_t i = 0U; i < pts.size(); ++i)
        {
            pts[i] = {next_rand(rng) * 10.0, (next_rand(rng) * 2.0) - 1.0, next_rand(rng) * 5.0};
            vals[i] = (static_cast<double>(i) * 0.5) + 1.0;
        }
        auto nn = NearestNDInterpolator<3>::create(pts, vals);
        ASSERT_TRUE(nn.has_value());

        const auto bounded = nn->with_distance_bound(1.75);

        for (std::size_t q = 0U; q < 200U; ++q)
        {
            const std::array<double, 3> query{
                (next_rand(rng) * 12.0) - 1.0, (next_rand(rng) * 3.0) - 1.5, next_rand(rng) * 6.0
            };
            double best_d2 = std::numeric_limits<double>::infinity();
            std::size_t best_idx = 0U;
            for (std::size_t i = 0U; i < pts.size(); ++i)
            {
                double d2 = 0.0;
                for (std::size_t d = 0U; d < 3U; ++d)
                {
                    const double diff = pts[i][d] - query[d];
                    d2 += diff * diff;
                }
                if (d2 < best_d2)
                {
                    best_d2 = d2;
                    best_idx = i;
                }
            }
            const auto got = nn->eval(query);
            if (!got.has_value())
            {
                ADD_FAILURE() << "Expected nearest value";
                return;
            }
            EXPECT_EQ(std::bit_cast<std::uint64_t>(*got), std::bit_cast<std::uint64_t>(vals[best_idx]));

            const auto bgot = bounded.eval(query);
            if (std::sqrt(best_d2) < 1.75)
            {
                if (!bgot.has_value())
                {
                    ADD_FAILURE() << "Expected bounded nearest value";
                    return;
                }
                EXPECT_EQ(std::bit_cast<std::uint64_t>(*bgot), std::bit_cast<std::uint64_t>(vals[best_idx]));
            }
            else
            {
                EXPECT_FALSE(bgot.has_value());
            }
        }
    }

    TEST(NearestNDTest, DuplicatesRescaledBoundsAndZeroDim)
    {
        // Large duplicate table stress test (-0.0 equals +0.0, first occurrence wins).
        std::vector<std::array<double, 2>> dup_pts;
        std::vector<double> dup_vals;
        dup_pts.reserve(600U);
        dup_vals.reserve(600U);
        dup_pts.push_back({-0.0, 1.0});
        dup_vals.push_back(7.0);
        dup_pts.push_back({0.0, 1.0});
        dup_vals.push_back(8.0);
        for (std::size_t i = 0U; i < 250U; ++i)
        {
            const auto c = static_cast<double>(i + 2U);
            dup_pts.push_back({c, c * 0.5});
            dup_vals.push_back(100.0 + c);
            dup_pts.push_back({c, c * 0.5});
            dup_vals.push_back(9000.0 + c);
        }
        auto dup_nn = NearestNDInterpolator<2>::create(dup_pts, dup_vals);
        ASSERT_TRUE(dup_nn.has_value());
        EXPECT_DOUBLE_EQ(dup_nn->eval({0.0, 1.0}).value_or(k_nan), 7.0);
        EXPECT_DOUBLE_EQ(dup_nn->eval({42.0, 21.0}).value_or(k_nan), 142.0);

        // Rescaling balances disparate axis units, including subnormal axis ranges.
        const std::vector<std::array<double, 2>> scale_pts{
            {0.0,    0.0},
            {1.0,    0.0},
            {0.0, 1000.0}
        };
        const std::vector<double> scale_vals{1.0, 2.0, 3.0};
        auto plain = NearestNDInterpolator<2>::create(scale_pts, scale_vals);
        auto rescaled = NearestNDInterpolator<2>::rescaled(scale_pts, scale_vals);
        ASSERT_TRUE(plain && rescaled);
        const std::array<double, 2> query{0.9, 600.0};
        EXPECT_DOUBLE_EQ(plain->eval(query).value_or(k_nan), 3.0);
        EXPECT_DOUBLE_EQ(rescaled->eval(query).value_or(k_nan), 2.0);

        const std::vector<std::array<double, 2>> sub_pts{
            {     0.0, 0.0},
            {1.0e-310, 1.0}
        };
        const std::vector<double> sub_vals{5.0, 6.0};
        auto sub_rescaled = NearestNDInterpolator<2>::rescaled(sub_pts, sub_vals);
        ASSERT_TRUE(sub_rescaled.has_value());
        EXPECT_DOUBLE_EQ(sub_rescaled->eval({1.0e-310, 0.9}).value_or(k_nan), 6.0);

        // Distance bounds: exact boundary, 1-ULP inside, subnormal bound, overflow bound, and invalid bounds.
        auto bounded = plain->with_distance_bound(0.5);
        EXPECT_FALSE(bounded.eval({0.5, 0.0}).has_value());
        EXPECT_DOUBLE_EQ(bounded.eval({std::nextafter(0.5, 0.0), 0.0}).value_or(k_nan), 1.0);
        EXPECT_DOUBLE_EQ(plain->with_distance_bound(1.0e-200).eval({0.0, 0.0}).value_or(k_nan), 1.0);
        EXPECT_FALSE(plain->with_distance_bound(1.0e-200).eval({1.0e-100, 0.0}).has_value());
        EXPECT_DOUBLE_EQ(plain->with_distance_bound(1.0e200).eval({0.4, 0.0}).value_or(k_nan), 1.0);
        EXPECT_FALSE(plain->with_distance_bound(0.0).eval({0.0, 0.0}).has_value());
        EXPECT_FALSE(plain->with_distance_bound(-1.0).eval({0.0, 0.0}).has_value());
        EXPECT_FALSE(plain->with_distance_bound(k_nan).eval({0.0, 0.0}).has_value());
        EXPECT_FALSE(plain->with_distance_bound(std::numeric_limits<double>::infinity()).distance_bound().has_value());

        // Strict `< bound` ULP boundary check in 2D: `std::sqrt(dist_sq) == bound` must always return `std::nullopt`.
        {
            const std::vector<std::array<double, 2>> origin_pt{
                {0.0, 0.0}
            };
            const std::vector<double> origin_val{42.0};
            auto origin_nn = NearestNDInterpolator<2>::create(origin_pt, origin_val);
            ASSERT_TRUE(origin_nn.has_value());
            std::uint64_t ulp_rng = 20261218ULL;
            auto mask26 = [](double v) noexcept -> double
            {
                return std::bit_cast<double>(std::bit_cast<std::uint64_t>(v) & ~0x07FF'FFFFULL);
            };
            for (std::size_t trial = 0U; trial < 512U; ++trial)
            {
                // 26-bit mantissas make qx^2 and qy^2 exact so d2 is FMA-invariant across Debug/Release/compilers.
                const double qx = mask26(1.0 + next_rand(ulp_rng));
                const double qy = mask26(0.25 + (0.25 * next_rand(ulp_rng)));
                const double d2 = (qx * qx) + (qy * qy);
                const double exact_d = std::sqrt(d2);
                EXPECT_FALSE(origin_nn->with_distance_bound(exact_d).eval({qx, qy}).has_value());
                const double wider_d = std::nextafter(exact_d, std::numeric_limits<double>::infinity());
                EXPECT_DOUBLE_EQ(origin_nn->with_distance_bound(wider_d).eval({qx, qy}).value_or(k_nan), 42.0);
            }
        }

        // 0-D case.
        const std::vector<std::array<double, 0>> pts0(3U);
        const std::vector<double> vals0{11.0, 22.0, 33.0};
        auto nn0 = NearestNDInterpolator<0>::create(pts0, vals0);
        ASSERT_TRUE(nn0.has_value());
        EXPECT_DOUBLE_EQ(nn0->eval({}).value_or(k_nan), 11.0);

        // Empty input rejected.
        const auto empty_res = NearestNDInterpolator<2>::create({}, {});
        ASSERT_FALSE(empty_res.has_value());
        EXPECT_EQ(empty_res.error().code(), ErrorCode::InsufficientPoints);
    }

}  // namespace
