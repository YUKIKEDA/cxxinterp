// SPDX-License-Identifier: Apache-2.0
/// @file scattered_nd_interpolation.cpp
/// @brief Tutorial example demonstrating 2D/3D scattered Delaunay linear and k-d tree nearest interpolation.

#include <array>
#include <cmath>
#include <cstdio>
#include <cxxinterp/cxxinterp.hpp>
#include <exception>
#include <iostream>
#include <vector>

namespace
{

    int run_example()
    {
        using cxxinterp::LinearNDInterpolator;
        using cxxinterp::NearestNDInterpolator;
        using cxxinterp::SimplexHint;

        // [mesh_2d]
        const std::vector<std::array<double, 2>> sensors{
            {0.0, 0.0},
            {1.0, 0.0},
            {0.0, 1.0},
            {1.0, 1.0},
            {0.5, 0.5},
        };
        std::vector<double> pressure;
        pressure.reserve(sensors.size());
        for (const auto& p : sensors)
        {
            pressure.push_back((2.0 * p[0]) + (3.0 * p[1]) + 1.0);
        }

        auto field_res = LinearNDInterpolator<2>::create(sensors, pressure);
        if (!field_res)
        {
            std::cerr << field_res.error().message() << '\n';
            return 1;
        }
        const auto field = field_res->with_simplex_tolerance(1.5).value();
        // [end]

        // [query_2d]
        SimplexHint hint{};
        const double p_inner = field.eval_hinted({0.25, 0.5}, hint).value_or(-1.0);
        const bool p_outside = field.eval({2.0, 2.0}).has_value();
        // [end]

        // [rescaled_aniso]
        std::vector<std::array<double, 2>> aniso_pts{
            {   0.0, 0.000},
            {1000.0, 0.000},
            {   0.0, 0.001},
            {1000.0, 0.001},
        };
        std::vector<double> aniso_vals{10.0, 20.0, 30.0, 40.0};
        const auto aniso_lin = LinearNDInterpolator<2>::rescaled(aniso_pts, aniso_vals).value();
        const double aniso_q = aniso_lin.eval({500.0, 0.0005}).value_or(-1.0);

        const auto owned_lin =
            LinearNDInterpolator<2>::from_owned(sensors, std::vector<double>(pressure.begin(), pressure.end())).value();
        const auto rescaled_owned =
            LinearNDInterpolator<2>::rescaled_from_owned(std::move(aniso_pts), std::move(aniso_vals)).value();
        // [end]

        // [nearest_nd]
        const auto nearest = NearestNDInterpolator<2>::create(sensors, pressure).value();
        const auto bounded = NearestNDInterpolator<2>::rescaled(sensors, pressure).value().with_distance_bound(0.35);
        const double near_hit = bounded.eval({0.48, 0.52}).value_or(-1.0);
        const bool far_rejected = !bounded.with_distance_bound(0.05).eval({0.25, 0.25}).has_value();
        // [end]

        std::cout << "simplices = " << field.simplex_count() << ", points = " << field.size() << '\n';
        std::cout << "field(0.25, 0.5) = " << p_inner << ", aniso(500, 5e-4) = " << aniso_q << '\n';
        std::cout << "nearest(0.48, 0.52) = " << near_hit << '\n';

        if (std::abs(p_inner - 3.0) > 1.0e-12 || p_outside || std::abs(aniso_q - 25.0) > 1.0e-12)
        {
            return 2;
        }
        if (owned_lin.len() != 5U || field.points().size() != 5U || field.values().size() != 5U)
        {
            return 3;
        }
        if (std::abs(field.simplex_tolerance() - 1.5) > 1.0e-12 || !bounded.distance_bound().has_value())
        {
            return 4;
        }
        if (std::abs(rescaled_owned.eval({250.0, 0.00025}).value_or(-1.0) - 17.5) > 1.0e-12)
        {
            return 5;
        }
        if (!nearest.eval({10.0, 10.0}).has_value() || std::abs(near_hit - 3.5) > 1.0e-12 || !far_rejected)
        {
            return 6;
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
