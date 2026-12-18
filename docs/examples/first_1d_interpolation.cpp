// SPDX-License-Identifier: Apache-2.0
/// @file first_1d_interpolation.cpp
/// @brief Tutorial example demonstrating Linear1D, Nearest1D, multi-output arrays, and PPoly calculus.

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
        using cxxinterp::Extrapolate;
        using cxxinterp::Linear1D;
        using cxxinterp::Nearest1D;
        using cxxinterp::NearestKind;

        // [data]
        const std::array<double, 5> time_sec{0.0, 1.0, 2.0, 3.0, 4.0};
        const std::array<double, 5> temp_c{20.0, 24.0, 30.0, 28.0, 26.0};
        // [end]

        // [linear]
        auto linear_res = Linear1D<double>::create(time_sec, temp_c);
        if (!linear_res)
        {
            std::cerr << linear_res.error().message() << '\n';
            return 1;
        }
        const auto& linear = *linear_res;
        const auto domain = linear.domain();
        const double mid_val = linear.eval(1.5).value_or(-1.0);
        const double clamped_hi = linear.eval(5.0).value_or(-1.0);

        const auto strict_linear = linear.with_extrapolate(Extrapolate::Forbid);
        const bool outside_rejected = !strict_linear.eval(5.0).has_value();
        // [end]

        // [nearest]
        const auto step_prev = Nearest1D<double>::create(time_sec, temp_c, NearestKind::Previous)
                                   .value()
                                   .with_extrapolate(Extrapolate::Clamp);
        const auto step_up = Nearest1D<double>::from_owned(
            std::vector<double>(time_sec.begin(), time_sec.end()), std::vector<double>(temp_c.begin(), temp_c.end()),
            NearestKind::NearestUp
        )
                                 .value();
        const auto step_next = Nearest1D<double>::create(time_sec, temp_c, NearestKind::Next).value();
        // [end]

        // [calculus]
        const auto& poly = linear.as_ppoly();
        const double slope_at_1_5 = poly.eval_derivative(1.5, 1U).value_or(0.0);
        const double area_0_to_4 = poly.integrate(0.0, 4.0).value_or(0.0);
        const auto deriv_poly = poly.derivative(1U).value();
        const auto anti_poly = poly.antiderivative(1U).value();
        const double anti_at_4 = anti_poly.eval(4.0).value_or(0.0);
        // [end]

        // [multi_output]
        using Vec2 = std::array<double, 2>;
        const std::array<double, 3> s_knots{0.0, 1.0, 2.0};
        const std::array<Vec2, 3> xy_path{
            Vec2{0.0, 0.0},
            Vec2{2.0, 4.0},
            Vec2{6.0, 2.0}
        };
        const auto curve = Linear1D<double, Vec2>::create(s_knots, xy_path).value();
        const Vec2 pos = curve.eval_or(0.5, Vec2{-1.0, -1.0});
        // [end]

        std::cout << "domain = [" << domain.first << ", " << domain.second << "]\n";
        std::cout << "linear(1.5) = " << mid_val << ", clamp(5.0) = " << clamped_hi << '\n';
        std::cout << "slope(1.5) = " << slope_at_1_5 << ", integral[0,4] = " << area_0_to_4 << '\n';
        std::cout << "curve(0.5) = (" << pos[0] << ", " << pos[1] << ")\n";

        if (std::abs(mid_val - 27.0) > 1.0e-12 || std::abs(clamped_hi - 26.0) > 1.0e-12 || !outside_rejected)
        {
            return 2;
        }
        if (linear.extrapolate() != Extrapolate::Clamp || step_prev.kind() != NearestKind::Previous)
        {
            return 3;
        }
        if (std::abs(step_up.eval(0.5).value_or(-1.0) - 24.0) > 1.0e-12
            || std::abs(step_next.eval(0.2).value_or(-1.0) - 24.0) > 1.0e-12)
        {
            return 4;
        }
        if (std::abs(slope_at_1_5 - 6.0) > 1.0e-12 || std::abs(deriv_poly.eval(1.5).value_or(0.0) - 6.0) > 1.0e-12)
        {
            return 5;
        }
        if (std::abs(area_0_to_4 - 105.0) > 1.0e-12 || std::abs(anti_at_4 - 105.0) > 1.0e-12)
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
