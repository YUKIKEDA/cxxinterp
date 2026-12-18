// SPDX-License-Identifier: Apache-2.0
/// @file subspace_linear_nd_test.cpp
/// @brief Unit, property, zero-allocation, and negative tests for SubspaceLinearNDInterpolator.

#include "cxxinterp/scattered/subspace_linear_nd.hpp"

#include <gtest/gtest.h>

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

#include "allocation_audit.hpp"

namespace
{

    using cxxinterp::ErrorCode;
    using cxxinterp::LinearNDInterpolator;
    using cxxinterp::ParamReasonKind;
    using cxxinterp::SubspaceHint;
    using cxxinterp::SubspaceLinearNDInterpolator;
    using cxxinterp::test_support::AuditExpectation;
    using cxxinterp::test_support::AuditMode;
    using cxxinterp::test_support::NoAllocationScope;
    using cxxinterp::test_support::touch_for_test;

    constexpr double k_nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double k_inf = std::numeric_limits<double>::infinity();

    [[nodiscard]] double eval_affine_3d(const std::array<double, 3>& p) noexcept
    {
        return 1.5 + (2.25 * p[0U]) - (0.75 * p[1U]) + (3.5 * p[2U]);
    }

    template <std::size_t D> void expect_orthonormal_frame(const std::array<std::array<double, D>, D>& frame)
    {
        for (std::size_t i = 0U; i < D; ++i)
        {
            for (std::size_t j = 0U; j < D; ++j)
            {
                double dot = 0.0;
                for (std::size_t d = 0U; d < D; ++d)
                {
                    dot += frame[i][d] * frame[j][d];
                }
                const double want = (i == j) ? 1.0 : 0.0;
                EXPECT_NEAR(dot, want, 1.0e-13);
            }
        }
    }

    TEST(SubspaceLinearNDTest, Coplanar3DProjectsTo2DWithNormalGateAndExtrusion)
    {
        // Orthonormal tangent vectors e1 = (3/5, 4/5, 0), e2 = (-4/13, 3/13, 12/13) -> wait:
        // Use exact orthonormal basis: e1 = (0.6, 0.8, 0.0), e2 = (-0.48, 0.36, 0.8), n = (0.64, -0.48, 0.6).
        const std::array<double, 3> p0{2.0, -1.0, 3.0};
        const std::array<double, 3> e1{0.6, 0.8, 0.0};
        const std::array<double, 3> e2{-0.48, 0.36, 0.8};
        const std::array<double, 3> normal{0.64, -0.48, 0.6};

        auto make_pt = [&](double u, double v, double w = 0.0) noexcept
        {
            return std::array<double, 3>{
                p0[0U] + (u * e1[0U]) + (v * e2[0U]) + (w * normal[0U]),
                p0[1U] + (u * e1[1U]) + (v * e2[1U]) + (w * normal[1U]),
                p0[2U] + (u * e1[2U]) + (v * e2[2U]) + (w * normal[2U]),
            };
        };

        std::vector<std::array<double, 3>> pts;
        std::vector<double> vals;
        for (int iu = 0; iu <= 4; ++iu)
        {
            for (int iv = 0; iv <= 4; ++iv)
            {
                const auto pt = make_pt(0.25 * static_cast<double>(iu), 0.25 * static_cast<double>(iv));
                pts.push_back(pt);
                vals.push_back(eval_affine_3d(pt));
            }
        }

        // Standard LinearNDInterpolator<3> rejects coplanar points, while SubspaceLinearNDInterpolator<3> succeeds.
        EXPECT_FALSE(LinearNDInterpolator<3>::create(pts, vals).has_value());

        auto interp_res = SubspaceLinearNDInterpolator<3>::create(pts, vals);
        if (!interp_res.has_value())
        {
            ADD_FAILURE() << "Expected SubspaceLinearNDInterpolator<3> to succeed on coplanar points";
            return;
        }
        const auto& interp = *interp_res;
        EXPECT_EQ(interp.affine_dim(), 2U);
        EXPECT_EQ(interp.size(), pts.size());
        EXPECT_GT(interp.simplex_count(), 0U);
        expect_orthonormal_frame<3>(interp.frame());

        // Every input knot and interior coplanar query reproduces the affine function.
        for (std::size_t i = 0U; i < pts.size(); ++i)
        {
            EXPECT_NEAR(interp.eval(pts[i]).value_or(k_nan), vals[i], 1.0e-12);
        }
        const auto q_in = make_pt(0.37, 0.62);
        EXPECT_NEAR(interp.eval(q_in).value_or(k_nan), eval_affine_3d(q_in), 1.0e-12);

        // Outside the 2D convex hull on the same plane -> nullopt.
        EXPECT_FALSE(interp.eval(make_pt(1.25, 0.5)).has_value());

        // Off-plane query fails default slice gate, passes widened finite gate, and extrudes under +infinity.
        const auto q_off_small = make_pt(0.37, 0.62, 5.0e-4);
        const auto q_off_far = make_pt(0.37, 0.62, 25.0);
        EXPECT_FALSE(interp.eval(q_off_small).has_value());

        auto slab_res = interp.with_normal_tolerance(1.0e-3);
        if (!slab_res.has_value())
        {
            ADD_FAILURE() << "Expected with_normal_tolerance(1e-3) to succeed";
            return;
        }
        EXPECT_NEAR(slab_res->eval(q_off_small).value_or(k_nan), eval_affine_3d(q_in), 1.0e-12);
        EXPECT_FALSE(slab_res->eval(make_pt(0.37, 0.62, 2.0e-3)).has_value());

        auto extruded_res = interp.with_normal_tolerance(k_inf);
        if (!extruded_res.has_value())
        {
            ADD_FAILURE() << "Expected with_normal_tolerance(+inf) to succeed";
            return;
        }
        EXPECT_NEAR(extruded_res->eval(q_off_far).value_or(k_nan), eval_affine_3d(q_in), 1.0e-12);
        EXPECT_FALSE(extruded_res->eval(make_pt(1.5, 0.5, 25.0)).has_value());

        // Multi-output support on an oblique plane (x == y).
        const std::vector<std::array<double, 3>> m_pts{
            {0.0, 0.0, 0.0},
            {1.0, 1.0, 0.0},
            {0.0, 0.0, 1.0},
            {1.0, 1.0, 1.0},
        };
        const std::vector<std::array<double, 2>> m_vals{
            {1.0, 10.0},
            {3.0, 20.0},
            {5.0, 30.0},
            {7.0, 40.0},
        };
        auto multi = SubspaceLinearNDInterpolator<3, std::array<double, 2>>::create(m_pts, m_vals);
        if (!multi.has_value())
        {
            ADD_FAILURE() << "Expected multi-output coplanar interpolator";
            return;
        }
        EXPECT_EQ(multi->affine_dim(), 2U);
        const auto mv = multi->eval({0.25, 0.25, 0.5});
        if (!mv.has_value())
        {
            ADD_FAILURE() << "Expected multi-output coplanar value";
            return;
        }
        EXPECT_NEAR((*mv)[0U], 3.5, 1.0e-12);
        EXPECT_NEAR((*mv)[1U], 22.5, 1.0e-12);
    }

    TEST(SubspaceLinearNDTest, CollinearAndCoincident3DFallBackTo1DAnd0D)
    {
        // Collinear 3D points (including out-of-order input and duplicate keeping first value).
        const std::array<double, 3> origin{-1.0, 2.0, 0.5};
        const std::array<double, 3> dir{2.0, -1.0, 4.0};
        auto line_pt = [&](double t) noexcept
        {
            return std::array<double, 3>{
                origin[0U] + (t * dir[0U]),
                origin[1U] + (t * dir[1U]),
                origin[2U] + (t * dir[2U]),
            };
        };

        const std::vector<std::array<double, 3>> line_pts{
            line_pt(1.0),
            line_pt(0.0),
            line_pt(0.4),
            line_pt(0.0),  // duplicate -> first occurrence value (10.0) must win over 999.0
        };
        const std::vector<double> line_vals{30.0, 10.0, 18.0, 999.0};

        auto col_res = SubspaceLinearNDInterpolator<3>::create(line_pts, line_vals);
        if (!col_res.has_value())
        {
            ADD_FAILURE() << "Expected collinear 3D interpolator to succeed";
            return;
        }
        const auto& col = *col_res;
        EXPECT_EQ(col.affine_dim(), 1U);
        EXPECT_EQ(col.simplex_count(), 2U);
        expect_orthonormal_frame<3>(col.frame());

        EXPECT_NEAR(col.eval(line_pt(0.0)).value_or(k_nan), 10.0, 1.0e-12);
        EXPECT_NEAR(col.eval(line_pt(0.2)).value_or(k_nan), 14.0, 1.0e-12);
        EXPECT_NEAR(col.eval(line_pt(0.7)).value_or(k_nan), 24.0, 1.0e-12);
        EXPECT_NEAR(col.eval(line_pt(1.0)).value_or(k_nan), 30.0, 1.0e-12);
        EXPECT_FALSE(col.eval(line_pt(1.1)).has_value());
        EXPECT_FALSE(col.eval({origin[0U] + 0.1, origin[1U], origin[2U]}).has_value());

        // Minimal 2-point segment in 3D (where standard LinearND<3> fails with InsufficientPoints).
        const std::vector<std::array<double, 3>> two_pts{line_pt(0.0), line_pt(2.0)};
        const std::vector<double> two_vals{5.0, 25.0};
        auto seg2 = SubspaceLinearNDInterpolator<3>::create(two_pts, two_vals);
        if (!seg2.has_value())
        {
            ADD_FAILURE() << "Expected 2-point 3D segment interpolator to succeed";
            return;
        }
        EXPECT_EQ(seg2->affine_dim(), 1U);
        EXPECT_NEAR(seg2->eval(line_pt(0.5)).value_or(k_nan), 10.0, 1.0e-12);

        // Coincident 3D points -> affine_dim == 0, first value wins.
        const std::vector<std::array<double, 3>> same_pts{
            {-0.0, 4.0, -2.0},
            { 0.0, 4.0, -2.0},
            { 0.0, 4.0, -2.0},
        };
        const std::vector<double> same_vals{42.0, 77.0, 88.0};
        auto pt0 = SubspaceLinearNDInterpolator<3>::create(same_pts, same_vals);
        if (!pt0.has_value())
        {
            ADD_FAILURE() << "Expected 0-D coincident interpolator to succeed";
            return;
        }
        EXPECT_EQ(pt0->affine_dim(), 0U);
        EXPECT_EQ(pt0->simplex_count(), 0U);
        EXPECT_DOUBLE_EQ(pt0->eval({0.0, 4.0, -2.0}).value_or(k_nan), 42.0);
        EXPECT_FALSE(pt0->eval({0.0, 4.1, -2.0}).has_value());
        auto pt0_ext = pt0->with_normal_tolerance(k_inf);
        if (!pt0_ext.has_value())
        {
            ADD_FAILURE() << "Expected 0-D extrusion to succeed";
            return;
        }
        EXPECT_DOUBLE_EQ(pt0_ext->eval({100.0, -50.0, 9.0}).value_or(k_nan), 42.0);
    }

    TEST(SubspaceLinearNDTest, FullRankExtremeScalesHigherDimAndRescaled)
    {
        // Non-degenerate 3D matches LinearNDInterpolator<3> bit-for-bit.
        const std::vector<std::array<double, 3>> pts3{
            {0.0, 0.0, 0.0},
            {1.0, 0.0, 0.0},
            {0.0, 1.0, 0.0},
            {0.0, 0.0, 1.0},
            {1.0, 1.0, 1.0},
        };
        std::vector<double> vals3;
        vals3.reserve(pts3.size());
        for (const auto& p : pts3)
        {
            vals3.push_back(eval_affine_3d(p));
        }
        const auto ref3 = LinearNDInterpolator<3>::create(pts3, vals3).value();
        const auto sub3 = SubspaceLinearNDInterpolator<3>::create(pts3, vals3).value();
        EXPECT_EQ(sub3.affine_dim(), 3U);
        const std::array<double, 3> q3{0.25, 0.35, 0.15};
        EXPECT_EQ(
            std::bit_cast<std::uint64_t>(sub3.eval(q3).value_or(k_nan)),
            std::bit_cast<std::uint64_t>(ref3.eval(q3).value_or(k_nan))
        );

        // Extreme sub-scale (1e-180) coplanar points in 3D without overflow/underflow.
        constexpr double k_tiny = 1.0e-180;
        const std::vector<std::array<double, 3>> tiny_pts{
            {   0.0,    0.0, k_tiny},
            {k_tiny,    0.0, k_tiny},
            {   0.0, k_tiny, k_tiny},
            {k_tiny, k_tiny, k_tiny},
        };
        const std::vector<double> tiny_vals{1.0, 2.0, 3.0, 4.0};
        auto tiny_sub = SubspaceLinearNDInterpolator<3>::create(tiny_pts, tiny_vals);
        if (!tiny_sub.has_value())
        {
            ADD_FAILURE() << "Expected extreme 1e-180 coplanar interpolator to succeed";
            return;
        }
        EXPECT_EQ(tiny_sub->affine_dim(), 2U);
        EXPECT_NEAR(tiny_sub->eval({0.5 * k_tiny, 0.5 * k_tiny, k_tiny}).value_or(k_nan), 2.5, 1.0e-12);
        auto tiny_slab = tiny_sub->with_normal_tolerance(1.0);
        ASSERT_TRUE(tiny_slab.has_value());
        EXPECT_NEAR(tiny_slab->eval({0.5 * k_tiny, 0.5 * k_tiny, 0.5}).value_or(k_nan), 2.5, 1.0e-12);
        EXPECT_FALSE(tiny_slab->eval({0.5 * k_tiny, 0.5 * k_tiny, 2.0}).has_value());

        // Cross-scale normal offsets (`z = 1e+150` on a `1e-180` plane) under `+infinity` extrusion and wide finite
        // slab.
        auto tiny_extruded = tiny_sub->with_normal_tolerance(std::numeric_limits<double>::infinity());
        ASSERT_TRUE(tiny_extruded.has_value());
        EXPECT_NEAR(tiny_extruded->eval({0.5 * k_tiny, 0.5 * k_tiny, 1.0e150}).value_or(k_nan), 2.5, 1.0e-12);

        auto tiny_wide_slab = tiny_sub->with_normal_tolerance(1.0e160);
        ASSERT_TRUE(tiny_wide_slab.has_value());
        EXPECT_NEAR(tiny_wide_slab->eval({0.5 * k_tiny, 0.5 * k_tiny, 1.0e150}).value_or(k_nan), 2.5, 1.0e-12);
        EXPECT_FALSE(tiny_wide_slab->eval({0.5 * k_tiny, 0.5 * k_tiny, 1.0e170}).has_value());

        // Extreme super-scale (1e+180) coplanar points preserve finite normal_tolerance and reject off-plane queries.
        constexpr double k_huge = 1.0e+180;
        const std::vector<std::array<double, 3>> huge_pts{
            {   0.0,    0.0, k_huge},
            {k_huge,    0.0, k_huge},
            {   0.0, k_huge, k_huge},
            {k_huge, k_huge, k_huge},
        };
        auto huge_sub = SubspaceLinearNDInterpolator<3>::create(huge_pts, tiny_vals);
        ASSERT_TRUE(huge_sub.has_value());
        EXPECT_EQ(huge_sub->affine_dim(), 2U);
        EXPECT_TRUE(std::isfinite(huge_sub->normal_tolerance()));
        EXPECT_NEAR(huge_sub->eval({0.5 * k_huge, 0.5 * k_huge, k_huge}).value_or(k_nan), 2.5, 1.0e-12);
        EXPECT_FALSE(huge_sub->eval({0.5 * k_huge, 0.5 * k_huge, 2.0 * k_huge}).has_value());

        // Asymmetric near-DBL_MAX (`[-1e308, +1e308]`) collinear and coplanar point sets avoid `pt - origin` overflow.
        {
            constexpr double k_near_max = 1.0e308;
            std::vector<std::array<double, 3>> asym_pts;
            std::vector<double> asym_vals;
            asym_pts.push_back({-k_near_max, 0.0, 0.0});
            asym_vals.push_back(0.0);
            for (int idx = 1; idx <= 20; ++idx)
            {
                const double coord = k_near_max * (0.9 + (0.005 * static_cast<double>(idx)));
                asym_pts.push_back({coord, 0.0, 0.0});
                asym_vals.push_back(coord / k_near_max);
            }
            auto asym_line = SubspaceLinearNDInterpolator<3>::create(asym_pts, asym_vals);
            ASSERT_TRUE(asym_line.has_value());
            EXPECT_EQ(asym_line->affine_dim(), 1U);
            EXPECT_TRUE(std::isfinite(asym_line->normal_tolerance()));
            EXPECT_TRUE(asym_line->eval({0.0, 0.0, 0.0}).has_value());
            EXPECT_FALSE(asym_line->eval({0.0, k_near_max, 0.0}).has_value());

            const std::vector<std::array<double, 3>> top_plane_pts{
                {0.0, 0.0, k_near_max},
                {1.0, 0.0, k_near_max},
                {0.0, 1.0, k_near_max},
                {1.0, 1.0, k_near_max},
            };
            auto top_plane = SubspaceLinearNDInterpolator<3>::create(top_plane_pts, tiny_vals);
            ASSERT_TRUE(top_plane.has_value());
            EXPECT_EQ(top_plane->affine_dim(), 2U);
            EXPECT_TRUE(std::isfinite(top_plane->normal_tolerance()));
            auto top_extruded = top_plane->with_normal_tolerance(std::numeric_limits<double>::infinity());
            ASSERT_TRUE(top_extruded.has_value());
            EXPECT_NEAR(top_extruded->eval({0.5, 0.5, -k_near_max}).value_or(k_nan), 2.5, 1.0e-12);
        }

        // Large-scale (1e+80, 1e+90, 1e+180) and large-offset (origin = 1e+15) full-rank 3D tetrahedra stay 3D.
        for (const double s : {1.0e80, 1.0e90, 1.0e180})
        {
            const std::vector<std::array<double, 3>> scaled_tet{
                {0.0, 0.0, 0.0},
                {  s, 0.0, 0.0},
                {0.0,   s, 0.0},
                {0.0, 0.0,   s},
            };
            auto tet_sub = SubspaceLinearNDInterpolator<3>::create(scaled_tet, tiny_vals);
            ASSERT_TRUE(tet_sub.has_value());
            EXPECT_EQ(tet_sub->affine_dim(), 3U);
            EXPECT_NEAR(tet_sub->eval({0.25 * s, 0.25 * s, 0.25 * s}).value_or(k_nan), 2.5, 1.0e-12);
        }
        {
            constexpr double k_off = 1.0e15;
            const std::vector<std::array<double, 3>> offset_tet{
                {k_off + 0.0, k_off + 0.0, k_off + 0.0},
                {k_off + 1.0, k_off + 0.0, k_off + 0.0},
                {k_off + 0.0, k_off + 1.0, k_off + 0.0},
                {k_off + 0.0, k_off + 0.0, k_off + 1.0},
            };
            auto off_sub = SubspaceLinearNDInterpolator<3>::create(offset_tet, tiny_vals);
            ASSERT_TRUE(off_sub.has_value());
            EXPECT_EQ(off_sub->affine_dim(), 3U);
            EXPECT_NEAR(off_sub->eval({k_off + 0.25, k_off + 0.25, k_off + 0.25}).value_or(k_nan), 2.5, 1.0e-11);
        }

        // Subnormal/huge finite with_normal_tolerance bounds and tiny 1D segment out-of-domain rejection.
        {
            const std::vector<std::array<double, 3>> seg_tiny_pts{
                {    0.0, 0.0, 0.0},
                {1.0e-15, 0.0, 0.0},
            };
            const std::vector<double> seg_tiny_vals{10.0, 20.0};
            auto seg_tiny = SubspaceLinearNDInterpolator<3>::create(seg_tiny_pts, seg_tiny_vals);
            ASSERT_TRUE(seg_tiny.has_value());
            EXPECT_EQ(seg_tiny->affine_dim(), 1U);
            EXPECT_NEAR(seg_tiny->eval({0.5e-15, 0.0, 0.0}).value_or(k_nan), 15.0, 1.0e-12);
            EXPECT_FALSE(seg_tiny->eval({10.0e-15, 0.0, 0.0}).has_value());

            auto seg_subnorm_tol = seg_tiny->with_normal_tolerance(1.0e-200);
            ASSERT_TRUE(seg_subnorm_tol.has_value());
            EXPECT_NEAR(seg_subnorm_tol->eval({0.5e-15, 0.5e-200, 0.0}).value_or(k_nan), 15.0, 1.0e-12);
            EXPECT_FALSE(seg_subnorm_tol->eval({0.5e-15, 2.0e-200, 0.0}).has_value());

            auto seg_huge_tol = seg_tiny->with_normal_tolerance(1.0e200);
            ASSERT_TRUE(seg_huge_tol.has_value());
            EXPECT_NEAR(seg_huge_tol->eval({0.5e-15, 0.5e200, 0.0}).value_or(k_nan), 15.0, 1.0e-12);
            EXPECT_FALSE(seg_huge_tol->eval({0.5e-15, 2.0e200, 0.0}).has_value());
        }

        // Rescaled anisotropic tilted plane (km in x,y vs mm in z: z = 1e-6 * x + 2e-6 * y).
        const std::vector<std::array<double, 3>> aniso_pts{
            {   0.0,    0.0, 0.000},
            {1000.0,    0.0, 0.001},
            {   0.0, 1000.0, 0.002},
            {1000.0, 1000.0, 0.003},
        };
        const std::vector<double> aniso_vals{10.0, 20.0, 30.0, 40.0};
        auto aniso = SubspaceLinearNDInterpolator<3>::rescaled(aniso_pts, aniso_vals);
        if (!aniso.has_value())
        {
            ADD_FAILURE() << "Expected rescaled anisotropic plane to succeed";
            return;
        }
        EXPECT_EQ(aniso->affine_dim(), 2U);
        EXPECT_NEAR(aniso->eval({250.0, 500.0, 0.00125}).value_or(k_nan), 22.5, 1.0e-11);

        // 4D point cloud lying on a 2D plane -> affine_dim == 2.
        const std::vector<std::array<double, 4>> pts4{
            {0.0, 0.0, 0.0, 0.0},
            {1.0, 2.0, 0.0, 0.0},
            {0.0, 0.0, 1.0, 3.0},
            {1.0, 2.0, 1.0, 3.0},
        };
        const std::vector<double> vals4{1.0, 4.0, 6.0, 9.0};
        auto sub4 = SubspaceLinearNDInterpolator<4>::create(pts4, vals4);
        if (!sub4.has_value())
        {
            ADD_FAILURE() << "Expected 4D-to-2D subspace projection to succeed";
            return;
        }
        EXPECT_EQ(sub4->affine_dim(), 2U);
        EXPECT_NEAR(sub4->eval({0.5, 1.0, 0.5, 1.5}).value_or(k_nan), 5.0, 1.0e-12);

        // 0-D ambient space.
        const std::vector<std::array<double, 0>> pts0(2U);
        const std::vector<double> vals0{17.0, 99.0};
        auto sub0 = SubspaceLinearNDInterpolator<0>::create(pts0, vals0);
        if (!sub0.has_value())
        {
            ADD_FAILURE() << "Expected 0-D SubspaceLinearNDInterpolator to succeed";
            return;
        }
        EXPECT_DOUBLE_EQ(sub0->eval({}).value_or(k_nan), 17.0);
    }

    TEST(SubspaceLinearNDTest, ZeroHeapAllocationsParallelDeterminismAndValidation)
    {
        std::vector<std::array<double, 3>> plane_pts;
        std::vector<double> plane_vals;
        for (int i = 0; i < 8; ++i)
        {
            for (int j = 0; j < 8; ++j)
            {
                const double u = static_cast<double>(i) / 7.0;
                const double v = static_cast<double>(j) / 7.0;
                const std::array<double, 3> p{u, v, (0.5 * u) - (0.25 * v) + 1.0};
                plane_pts.push_back(p);
                plane_vals.push_back(std::sin(2.0 * u) + std::cos(3.0 * v));
            }
        }
        const auto plane = SubspaceLinearNDInterpolator<3>::create(plane_pts, plane_vals).value();

        const std::vector<std::array<double, 3>> line_pts{
            {0.0, 0.0, 0.0},
            {1.0, 2.0, 3.0},
            {2.0, 4.0, 6.0},
        };
        const std::vector<double> line_vals{0.0, 10.0, 20.0};
        const auto line = SubspaceLinearNDInterpolator<3>::create(line_pts, line_vals).value();
        constexpr double k_tiny_alloc = 1.0e-180;
        const std::vector<std::array<double, 3>> tiny_alloc_pts{
            {         0.0,          0.0, k_tiny_alloc},
            {k_tiny_alloc,          0.0, k_tiny_alloc},
            {         0.0, k_tiny_alloc, k_tiny_alloc},
            {k_tiny_alloc, k_tiny_alloc, k_tiny_alloc},
        };
        const std::vector<double> tiny_alloc_vals{1.0, 2.0, 3.0, 4.0};
        const auto tiny_extruded_alloc = SubspaceLinearNDInterpolator<3>::create(tiny_alloc_pts, tiny_alloc_vals)
                                             .value()
                                             .with_normal_tolerance(std::numeric_limits<double>::infinity())
                                             .value();

        std::vector<std::array<double, 3>> queries(1024U);
        for (std::size_t k = 0U; k < queries.size(); ++k)
        {
            const std::size_t col_idx = k % 32U;
            const std::size_t row_idx = k / 32U;
            const double u = static_cast<double>(col_idx) / 31.0;
            const double v = static_cast<double>(row_idx) / 31.0;
            queries[k] = {u, v, (0.5 * u) - (0.25 * v) + 1.0};
        }
        std::vector<double> serial(queries.size(), 0.0);
        std::vector<double> parallel(queries.size(), 0.0);

        // Warm up OpenMP thread pool before allocation audit.
        ASSERT_TRUE(plane.eval_batch_into_par(queries, parallel, -1.0).has_value());

        {
            const NoAllocationScope scope(AuditMode::CppOnly, AuditExpectation::AssertZeroOnExit);
            SubspaceHint h_plane{};
            SubspaceHint h_line{};
            const auto v1 = plane.eval(queries[10U]);
            const auto v2 = plane.eval_hinted(queries[11U], h_plane);
            const double v3 = plane.eval_or({9.0, 9.0, 9.0}, -5.0);
            const auto v4 = line.eval({0.5, 1.0, 1.5});
            const auto v5 = line.eval_hinted({1.5, 3.0, 4.5}, h_line);
            const auto v6 = tiny_extruded_alloc.eval({0.5 * k_tiny_alloc, 0.5 * k_tiny_alloc, 1.0e150});
            touch_for_test(&v6);
            ASSERT_TRUE(plane.eval_batch_into(queries, serial, -1.0).has_value());
            ASSERT_TRUE(plane.eval_batch_into_par(queries, parallel, -1.0).has_value());

            touch_for_test(&v1);
            touch_for_test(&v2);
            touch_for_test(&v3);
            touch_for_test(&v4);
            touch_for_test(&v5);
            touch_for_test(serial.data());
            touch_for_test(parallel.data());
        }
        EXPECT_EQ(serial, parallel);

        // Validation and parameter error checks.
        const auto empty_err = SubspaceLinearNDInterpolator<3>::create({}, {});
        ASSERT_FALSE(empty_err.has_value());
        EXPECT_EQ(empty_err.error().code(), ErrorCode::InsufficientPoints);

        const auto mismatch_err =
            SubspaceLinearNDInterpolator<3>::create(line_pts, std::span<const double>(line_vals).subspan(0, 2));
        ASSERT_FALSE(mismatch_err.has_value());
        EXPECT_EQ(mismatch_err.error().code(), ErrorCode::LengthMismatch);

        const auto rank_err = SubspaceLinearNDInterpolator<3>::create(line_pts, line_vals, 0.0);
        ASSERT_FALSE(rank_err.has_value());
        EXPECT_EQ(rank_err.error().code(), ErrorCode::InvalidParameter);
        EXPECT_EQ(rank_err.error().param_reason(), ParamReasonKind::NotPositive);

        const auto neg_norm = plane.with_normal_tolerance(-1.0);
        ASSERT_FALSE(neg_norm.has_value());
        EXPECT_EQ(neg_norm.error().param_reason(), ParamReasonKind::Negative);

        const auto nan_norm = plane.with_normal_tolerance(k_nan);
        ASSERT_FALSE(nan_norm.has_value());
        EXPECT_EQ(nan_norm.error().param_reason(), ParamReasonKind::NonFinite);

        const auto bad_simp = line.with_simplex_tolerance(0.0);
        ASSERT_FALSE(bad_simp.has_value());
        EXPECT_EQ(bad_simp.error().param_reason(), ParamReasonKind::NotPositive);
    }

}  // namespace
