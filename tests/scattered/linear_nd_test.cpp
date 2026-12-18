// SPDX-License-Identifier: Apache-2.0
/// @file linear_nd_test.cpp
/// @brief Unit, property, and negative tests for LinearNDInterpolator and Qhull Delaunay backend.

#include "cxxinterp/scattered/linear_nd.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace
{

    using cxxinterp::DegeneracyKind;
    using cxxinterp::ErrorCode;
    using cxxinterp::LinearNDInterpolator;
    using cxxinterp::SimplexHint;

    constexpr double k_nan = std::numeric_limits<double>::quiet_NaN();

    TEST(LinearNDTest, ReproducesAffineFunctionsAcrossDimensions)
    {
        // 1D scattered.
        {
            const std::vector<std::array<double, 1>> pts{{2.0}, {0.0}, {1.0}, {0.0}};
            const std::vector<double> vals{11.0, 3.0, 7.0, 99.0};
            auto lin = LinearNDInterpolator<1>::create(pts, vals);
            ASSERT_TRUE(lin.has_value());
            EXPECT_NEAR(lin->eval({0.5}).value_or(k_nan), 5.0, 1e-13);
            EXPECT_DOUBLE_EQ(lin->eval({0.0}).value_or(k_nan), 3.0);
            EXPECT_FALSE(lin->eval({2.5}).has_value());
        }

        // 2D multi-output.
        {
            const std::vector<std::array<double, 2>> pts{
                {0.0, 0.0},
                {1.0, 0.0},
                {0.0, 1.0},
                {1.0, 1.0}
            };
            const std::vector<std::array<double, 2>> vals{
                {1.0, 10.0},
                {3.0, 10.0},
                {4.0, 20.0},
                {6.0, 20.0}
            };
            auto lin = LinearNDInterpolator<2, std::array<double, 2>>::create(pts, vals);
            ASSERT_TRUE(lin.has_value());
            const auto res = lin->eval({0.25, 0.5});
            if (!res.has_value())
            {
                ADD_FAILURE() << "Expected 2D multi-output value";
                return;
            }
            EXPECT_NEAR((*res)[0U], 3.0, 1e-12);
            EXPECT_NEAR((*res)[1U], 15.0, 1e-12);
            EXPECT_FALSE(lin->eval({1.5, 0.5}).has_value());
        }

        // 3D affine reproduction + SimplexHint walk.
        {
            const std::vector<std::array<double, 3>> pts{
                {0.0, 0.0, 0.0},
                {1.0, 0.0, 0.0},
                {0.0, 1.0, 0.0},
                {0.0, 0.0, 1.0},
                {1.0, 1.0, 1.0}
            };
            std::vector<double> vals;
            vals.reserve(pts.size());
            for (const auto& p : pts)
            {
                vals.push_back((2.0 + (3.0 * p[0U])) - (1.5 * p[1U]) + (4.0 * p[2U]));
            }
            auto lin = LinearNDInterpolator<3>::create(pts, vals);
            ASSERT_TRUE(lin.has_value());
            const std::array<double, 3> q{0.3, 0.4, 0.2};
            const double expected = (2.0 + (3.0 * q[0U])) - (1.5 * q[1U]) + (4.0 * q[2U]);
            EXPECT_NEAR(lin->eval(q).value_or(k_nan), expected, 1e-12);

            SimplexHint sh{};
            EXPECT_NEAR(lin->eval_hinted(q, sh).value_or(k_nan), expected, 1e-12);
            EXPECT_LT(sh.simplex, lin->simplex_count());
            EXPECT_NEAR(lin->eval_hinted({0.35, 0.35, 0.25}, sh).value_or(k_nan), 3.525, 1e-12);
        }

        // 4D affine reproduction (exercises general pivoted-LU explicit inverse path).
        {
            const std::vector<std::array<double, 4>> pts{
                {0.0, 0.0, 0.0, 0.0},
                {1.0, 0.0, 0.0, 0.0},
                {0.0, 1.0, 0.0, 0.0},
                {0.0, 0.0, 1.0, 0.0},
                {0.0, 0.0, 0.0, 1.0},
                {1.0, 1.0, 1.0, 1.0},
                {0.5, 0.2, 0.7, 0.3},
                {0.2, 0.8, 0.1, 0.6}
            };
            std::vector<double> vals;
            vals.reserve(pts.size());
            for (const auto& p : pts)
            {
                vals.push_back(1.0 + (2.0 * p[0U]) - p[1U] + (0.5 * p[2U]) + (3.0 * p[3U]));
            }
            auto lin4 = LinearNDInterpolator<4>::create(pts, vals);
            ASSERT_TRUE(lin4.has_value());
            const std::array<double, 4> q4{0.2, 0.3, 0.4, 0.1};
            const double exp4 = 1.0 + (2.0 * q4[0U]) - q4[1U] + (0.5 * q4[2U]) + (3.0 * q4[3U]);
            EXPECT_NEAR(lin4->eval(q4).value_or(k_nan), exp4, 1e-12);
        }

        // Unrescaled 2D/3D extreme coordinate scales (guards closed-form det against underflow/overflow).
        for (const double scale : {1.0e-120, 1.0e120})
        {
            const std::vector<std::array<double, 3>> pts3{
                {  0.0,   0.0,   0.0},
                {scale,   0.0,   0.0},
                {  0.0, scale,   0.0},
                {  0.0,   0.0, scale}
            };
            const std::vector<double> vals3{1.0, 2.0, 3.0, 4.0};
            auto lin3 = LinearNDInterpolator<3>::create(pts3, vals3);
            ASSERT_TRUE(lin3.has_value());
            EXPECT_NEAR(lin3->eval({0.25 * scale, 0.25 * scale, 0.25 * scale}).value_or(k_nan), 2.5, 1.0e-12);
        }
        {
            constexpr double k_tiny2d = 1.0e-150;
            const std::vector<std::array<double, 2>> pts2{
                {     0.0,      0.0},
                {k_tiny2d,      0.0},
                {     0.0, k_tiny2d}
            };
            const std::vector<double> vals2{1.0, 2.0, 3.0};
            auto lin2 = LinearNDInterpolator<2>::create(pts2, vals2);
            ASSERT_TRUE(lin2.has_value());
            EXPECT_NEAR(lin2->eval({0.25 * k_tiny2d, 0.25 * k_tiny2d}).value_or(k_nan), 1.75, 1.0e-12);
        }
    }

    TEST(LinearNDTest, DetectsLowerDimensionalAndHandlesTolerance)
    {
        // Collinear points in 2D -> LowerDimensional(1).
        const std::vector<std::array<double, 2>> col{
            {0.0, 0.0},
            {1.0, 1.0},
            {2.0, 2.0},
            {3.0, 3.0}
        };
        const std::vector<double> vals{0.0, 1.0, 2.0, 3.0};
        const auto err = LinearNDInterpolator<2>::create(col, vals);
        ASSERT_FALSE(err.has_value());
        EXPECT_EQ(err.error().code(), ErrorCode::DegenerateGeometry);
        EXPECT_EQ(err.error().degeneracy(), DegeneracyKind::LowerDimensional);
        EXPECT_EQ(err.error().affine_dim(), 1U);

        // Duplicates reduce distinct point count.
        const std::vector<std::array<double, 2>> dups{
            {0.0, 0.0},
            {1.0, 0.0},
            {0.0, 0.0}
        };
        const std::vector<double> dup_vals{1.0, 2.0, 3.0};
        const auto err_dup = LinearNDInterpolator<2>::create(dups, dup_vals);
        ASSERT_FALSE(err_dup.has_value());
        EXPECT_EQ(err_dup.error().code(), ErrorCode::InsufficientPoints);
        EXPECT_EQ(err_dup.error().actual(), 2U);

        // Simplex tolerance widens boundary inclusion.
        const std::vector<std::array<double, 2>> tri{
            {0.0, 0.0},
            {1.0, 0.0},
            {0.0, 1.0}
        };
        const std::vector<double> tri_vals{0.0, 0.0, 0.0};
        auto lin = LinearNDInterpolator<2>::create(tri, tri_vals);
        ASSERT_TRUE(lin.has_value());
        const std::array<double, 2> near_edge{-1.0e-13, 0.5};
        EXPECT_FALSE(lin->eval(near_edge).has_value());
        auto wide = lin->with_simplex_tolerance(1000.0);
        ASSERT_TRUE(wide.has_value());
        EXPECT_TRUE(wide->eval(near_edge).has_value());
        EXPECT_FALSE(wide->with_simplex_tolerance(0.0).has_value());

        // 0-D.
        const std::vector<std::array<double, 0>> pts0(2U);
        const std::vector<double> vals0{42.0, 99.0};
        auto lin0 = LinearNDInterpolator<0>::create(pts0, vals0);
        ASSERT_TRUE(lin0.has_value());
        EXPECT_DOUBLE_EQ(lin0->eval({}).value_or(k_nan), 42.0);
        EXPECT_EQ(lin0->simplex_count(), 0U);
    }

    TEST(LinearNDTest, ParallelBatchMatchesSerialBitForBit)
    {
        std::vector<std::array<double, 2>> pts;
        std::vector<double> vals;
        pts.reserve(144U);
        vals.reserve(144U);
        for (int i = 0; i < 12; ++i)
        {
            for (int j = 0; j < 12; ++j)
            {
                const double x = static_cast<double>(i) / 11.0;
                const double y = static_cast<double>(j) / 11.0;
                pts.push_back({x, y});
                vals.push_back(std::sin(3.0 * x) + std::cos(2.0 * y));
            }
        }
        auto lin = LinearNDInterpolator<2>::create(pts, vals);
        ASSERT_TRUE(lin.has_value());

        std::vector<std::array<double, 2>> queries(4096U);
        for (std::size_t k = 0U; k < queries.size(); ++k)
        {
            const std::size_t col_idx = k % 64U;
            const std::size_t row_idx = k / 64U;
            queries[k] = {
                (static_cast<double>(col_idx) / 60.0) - 0.05,
                (static_cast<double>(row_idx) / 60.0) - 0.05,
            };
        }
        std::vector<double> serial(queries.size());
        std::vector<double> parallel(queries.size());
        ASSERT_TRUE(lin->eval_batch_into(queries, serial, -999.0).has_value());
        ASSERT_TRUE(lin->eval_batch_into_par(queries, parallel, -999.0).has_value());
        EXPECT_EQ(serial, parallel);

        SimplexHint sh{};
        for (std::size_t k = 0U; k < queries.size(); ++k)
        {
            const double hinted = lin->eval_hinted(queries[k], sh).value_or(-999.0);
            EXPECT_NEAR(hinted, serial[k], 1.0e-12);
        }
    }

}  // namespace
