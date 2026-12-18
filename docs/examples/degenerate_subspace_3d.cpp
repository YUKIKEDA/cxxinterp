// SPDX-License-Identifier: Apache-2.0
/// @file degenerate_subspace_3d.cpp
/// @brief Tutorial example demonstrating automatic 3D-to-2D/1D/0D projection via SubspaceLinearNDInterpolator.

#include <array>
#include <cmath>
#include <cstdio>
#include <cxxinterp/cxxinterp.hpp>
#include <exception>
#include <iostream>
#include <limits>
#include <vector>

namespace
{

    int run_example()
    {
        using cxxinterp::ErrorCode;
        using cxxinterp::LinearNDInterpolator;
        using cxxinterp::SubspaceHint;
        using cxxinterp::SubspaceLinearNDInterpolator;

        // [coplanar_data]
        // Oblique 2D plane z = 0.5 * x + 0.25 * y + 1.0 embedded in 3D space.
        const std::vector<std::array<double, 3>> plane_pts{
            {0.0, 0.0, 1.00},
            {2.0, 0.0, 2.00},
            {0.0, 4.0, 2.00},
            {2.0, 4.0, 3.00},
        };
        const std::vector<double> plane_vals{10.0, 20.0, 30.0, 40.0};
        // [end]

        // [linear_nd_fails]
        const auto full_3d = LinearNDInterpolator<3>::create(plane_pts, plane_vals);
        if (full_3d.has_value() || full_3d.error().code() != ErrorCode::DegenerateGeometry)
        {
            return 1;
        }
        // [end]

        // [subspace_2d]
        const auto plane_interp = SubspaceLinearNDInterpolator<3>::create(plane_pts, plane_vals).value();
        SubspaceHint hint{};
        const double on_plane = plane_interp.eval_hinted({1.0, 2.0, 2.0}, hint).value_or(-1.0);
        const bool off_plane_rejected = !plane_interp.eval({1.0, 2.0, 2.5}).has_value();

        const auto extruded = plane_interp.with_normal_tolerance(std::numeric_limits<double>::infinity()).value();
        // Offset {1.0, 2.0, 2.0} along the plane normal (-0.5, -0.25, 1.0) by factor 20.
        const double extruded_val = extruded.eval({-9.0, -3.0, 22.0}).value_or(-1.0);
        // [end]

        // [collinear_1d]
        const std::vector<std::array<double, 3>> line_pts{
            {1.0, 2.0, 3.0},
            {2.0, 4.0, 6.0},
            {3.0, 6.0, 9.0},
        };
        const std::vector<double> line_vals{100.0, 200.0, 300.0};
        const auto line_interp = SubspaceLinearNDInterpolator<3>::create(line_pts, line_vals).value();
        const double on_line = line_interp.eval_hinted({1.5, 3.0, 4.5}, hint).value_or(-1.0);
        // [end]

        // [coincident_0d]
        const std::vector<std::array<double, 3>> single_pt{
            {4.0, -1.0, 2.0},
            {4.0, -1.0, 2.0}
        };
        const std::vector<double> single_val{77.0, 99.0};
        const auto point_interp = SubspaceLinearNDInterpolator<3>::create(single_pt, single_val).value();
        const double at_point = point_interp.eval({4.0, -1.0, 2.0}).value_or(-1.0);
        // [end]

        static_assert(SubspaceLinearNDInterpolator<3>::kDimSlots == 3U);
        std::cout << "plane affine_dim = " << plane_interp.affine_dim() << ", val = " << on_plane
                  << ", extruded = " << extruded_val << '\n';
        std::cout << "line  affine_dim = " << line_interp.affine_dim() << ", val = " << on_line << '\n';
        std::cout << "point affine_dim = " << point_interp.affine_dim() << ", val = " << at_point << '\n';

        if (plane_interp.affine_dim() != 2U || !off_plane_rejected || !(plane_interp.normal_tolerance() > 0.0))
        {
            return 2;
        }
        if (std::abs(on_plane - 25.0) > 1.0e-11 || std::abs(extruded_val - 25.0) > 1.0e-11)
        {
            return 3;
        }
        if (line_interp.affine_dim() != 1U || std::abs(on_line - 150.0) > 1.0e-11)
        {
            return 4;
        }
        if (point_interp.affine_dim() != 0U || std::abs(at_point - 77.0) > 1.0e-12)
        {
            return 5;
        }
        if (plane_interp.origin().size() != 3U || plane_interp.frame().size() != 3U)
        {
            return 6;
        }
        if (hint.interval > 2U && hint.simplex == 999999U)
        {
            return 7;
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
