// SPDX-License-Identifier: Apache-2.0
/// @file allocation_test.cpp
/// @brief Zero-heap-allocation hot-path audit for all 5 interpolators and PPoly.

#include "cxxinterp/cxxinterp.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cstddef>
#include <limits>
#include <vector>

#include "allocation_audit.hpp"

namespace
{

    using cxxinterp::Extrapolate;
    using cxxinterp::Hint;
    using cxxinterp::Linear1D;
    using cxxinterp::LinearNDInterpolator;
    using cxxinterp::Nearest1D;
    using cxxinterp::NearestKind;
    using cxxinterp::NearestNDInterpolator;
    using cxxinterp::PPoly;
    using cxxinterp::SimplexHint;
    using cxxinterp::SubspaceHint;
    using cxxinterp::SubspaceLinearNDInterpolator;
    using cxxinterp::test_support::AuditExpectation;
    using cxxinterp::test_support::AuditMode;
    using cxxinterp::test_support::NoAllocationScope;
    using cxxinterp::test_support::touch_for_test;

    TEST(AllocationAuditTest, HotPathsAllocateZeroHeapMemory)
    {
        const std::vector<double> x1d{0.0, 1.0, 2.0, 3.0, 4.0};
        const std::vector<double> y1d{0.0, 2.0, 1.0, 4.0, 3.0};
        const auto lin1d = Linear1D<double>::create(x1d, y1d).value();
        const auto nr1d = Nearest1D<double>::create(x1d, y1d, NearestKind::Nearest).value();
        const auto& ppoly = lin1d.as_ppoly();

        const std::vector<double> q1d(256U, 1.5);
        std::vector<double> out1d(256U, 0.0);

        const std::vector<std::array<double, 2>> pts2d{
            {0.0, 0.0},
            {1.0, 0.0},
            {0.0, 1.0},
            {1.0, 1.0},
            {0.5, 0.5}
        };
        const std::vector<double> vals2d{1.0, 2.0, 3.0, 4.0, 2.5};
        const auto lin2d = LinearNDInterpolator<2>::create(pts2d, vals2d).value();
        const auto nr2d = NearestNDInterpolator<2>::create(pts2d, vals2d).value();
        const auto nr2d_bounded = nr2d.with_distance_bound(0.4);

        const std::vector<std::array<double, 2>> q2d(256U, std::array<double, 2>{0.3, 0.7});
        std::vector<double> out2d(256U, 0.0);

        const std::vector<std::array<double, 3>> pts3d_plane{
            {0.0, 0.0, 1.0},
            {1.0, 0.0, 1.0},
            {0.0, 1.0, 1.0},
            {1.0, 1.0, 1.0},
        };
        const std::vector<double> vals3d_plane{1.0, 2.0, 3.0, 4.0};
        const auto sub3d = SubspaceLinearNDInterpolator<3>::create(pts3d_plane, vals3d_plane).value();
        const std::vector<std::array<double, 3>> q3d(256U, std::array<double, 3>{0.3, 0.7, 1.0});
        std::vector<double> out3d(256U, 0.0);

        // Warm up OpenMP thread pool once before auditing parallel batch evaluation.
        ASSERT_TRUE(lin2d.eval_batch_into_par(q2d, out2d, 0.0).has_value());

        {
            const NoAllocationScope scope(AuditMode::CppOnly, AuditExpectation::AssertZeroOnExit);
            Hint h{};
            SimplexHint sh{};
            const auto v1 = lin1d.eval(1.25);
            const auto v2 = lin1d.eval_hinted(1.5, h);
            const double v3 = lin1d.eval_or(9.0, -1.0);
            ASSERT_TRUE(lin1d.eval_batch_into(q1d, out1d, 0.0).has_value());
            ASSERT_TRUE(lin1d.eval_batch_into_par(q1d, out1d, 0.0).has_value());

            const auto v4 = nr1d.eval(1.25);
            const auto v5 = nr1d.eval_hinted(1.5, h);
            ASSERT_TRUE(nr1d.eval_batch_into(q1d, out1d, 0.0).has_value());
            ASSERT_TRUE(nr1d.eval_batch_into_par(q1d, out1d, 0.0).has_value());

            const auto v6 = ppoly.eval_derivative(1.5, 1U);
            const auto v7 = ppoly.integrate(0.5, 3.5);
            ASSERT_TRUE(ppoly.eval_batch_into(q1d, out1d, 0.0).has_value());

            const auto v8 = lin2d.eval({0.25, 0.4});
            const auto v8_hinted = lin2d.eval_hinted({0.3, 0.45}, sh);
            const double v9 = lin2d.eval_or({5.0, 5.0}, -1.0);
            ASSERT_TRUE(lin2d.eval_batch_into(q2d, out2d, 0.0).has_value());
            ASSERT_TRUE(lin2d.eval_batch_into_par(q2d, out2d, 0.0).has_value());

            const auto v10 = nr2d.eval({0.25, 0.4});
            const double v11 = nr2d.eval_or({0.25, 0.4}, -1.0);
            const auto v12 = nr2d_bounded.eval({0.25, 0.4});
            ASSERT_TRUE(nr2d.eval_batch_into(q2d, out2d, 0.0).has_value());
            ASSERT_TRUE(nr2d.eval_batch_into_par(q2d, out2d, 0.0).has_value());
            ASSERT_TRUE(nr2d_bounded.eval_batch_into(q2d, out2d, 0.0).has_value());

            SubspaceHint sub_h{};
            const auto v13 = sub3d.eval({0.25, 0.4, 1.0});
            const auto v14 = sub3d.eval_hinted({0.3, 0.45, 1.0}, sub_h);
            ASSERT_TRUE(sub3d.eval_batch_into(q3d, out3d, 0.0).has_value());
            ASSERT_TRUE(sub3d.eval_batch_into_par(q3d, out3d, 0.0).has_value());

            touch_for_test(&v1);
            touch_for_test(&v13);
            touch_for_test(&v14);
            touch_for_test(out3d.data());
            touch_for_test(&v2);
            touch_for_test(&v3);
            touch_for_test(&v4);
            touch_for_test(&v5);
            touch_for_test(&v6);
            touch_for_test(&v7);
            touch_for_test(&v8);
            touch_for_test(&v8_hinted);
            touch_for_test(&v9);
            touch_for_test(&v10);
            touch_for_test(&v11);
            touch_for_test(&v12);
            touch_for_test(out1d.data());
            touch_for_test(out2d.data());
        }
    }

}  // namespace
