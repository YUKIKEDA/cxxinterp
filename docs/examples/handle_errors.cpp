// SPDX-License-Identifier: Apache-2.0
/// @file handle_errors.cpp
/// @brief How-to example demonstrating non-throwing InterpolateError inspection, factories, and monadic recovery.

#include <array>
#include <cmath>
#include <cstdio>
#include <cxxinterp/cxxinterp.hpp>
#include <exception>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

namespace
{

    // [switch_code]
    [[nodiscard]] constexpr std::string_view error_code_name(cxxinterp::ErrorCode code) noexcept
    {
        using cxxinterp::ErrorCode;
        switch (code)
        {
            case ErrorCode::InsufficientPoints:
                return "InsufficientPoints";
            case ErrorCode::LengthMismatch:
                return "LengthMismatch";
            case ErrorCode::NonFinite:
                return "NonFinite";
            case ErrorCode::NotSorted:
                return "NotSorted";
            case ErrorCode::DuplicatePoints:
                return "DuplicatePoints";
            case ErrorCode::InvalidParameter:
                return "InvalidParameter";
            case ErrorCode::AllocationFailed:
                return "AllocationFailed";
            case ErrorCode::DegenerateGeometry:
                return "DegenerateGeometry";
        }
        return "Unknown";
    }

    // [end]

}  // namespace

namespace
{

    int run_example()
    {
        using cxxinterp::DegeneracyKind;
        using cxxinterp::ErrorCode;
        using cxxinterp::InterpolateError;
        using cxxinterp::Linear1D;
        using cxxinterp::LinearNDInterpolator;
        using cxxinterp::ParamReasonKind;
        using cxxinterp::SubspaceLinearNDInterpolator;

        // [common_errors]
        const std::array<double, 1> short_x{0.0};
        const std::array<double, 1> short_y{1.0};
        const auto e_short = Linear1D<double>::create(short_x, short_y);

        const std::array<double, 3> unsorted_x{0.0, 2.0, 1.0};
        const std::array<double, 3> valid_y{1.0, 2.0, 3.0};
        const auto e_unsorted = Linear1D<double>::create(unsorted_x, valid_y);

        const std::array<double, 3> dup_x{0.0, 1.0, 1.0};
        const auto e_dup = Linear1D<double>::create(dup_x, valid_y);

        const std::array<double, 3> nan_x{0.0, std::numeric_limits<double>::quiet_NaN(), 2.0};
        const auto e_nan = Linear1D<double>::create(nan_x, valid_y);
        // [end]

        // [fallback_coplanar]
        const std::vector<std::array<double, 3>> coplanar_pts{
            {0.0, 0.0, 5.0},
            {1.0, 0.0, 5.0},
            {0.0, 1.0, 5.0},
            {1.0, 1.0, 5.0},
        };
        const std::vector<double> vals{1.0, 2.0, 3.0, 4.0};

        const auto eval_3d_or_subspace = [&](const std::array<double, 3>& q) -> std::expected<double, InterpolateError>
        {
            auto nd = LinearNDInterpolator<3>::create(coplanar_pts, vals);
            if (nd)
            {
                return nd->eval_or(q, -1.0);
            }
            if (nd.error().code() == ErrorCode::DegenerateGeometry
                && nd.error().degeneracy() == DegeneracyKind::LowerDimensional)
            {
                auto sub = SubspaceLinearNDInterpolator<3>::create(coplanar_pts, vals);
                if (!sub)
                {
                    return std::unexpected(sub.error());
                }
                return sub->eval_or(q, -1.0);
            }
            return std::unexpected(nd.error());
        };
        const double recovered_value = eval_3d_or_subspace({0.5, 0.5, 5.0}).value_or(-1.0);
        // [end]

        // [factories]
        const auto f1 = InterpolateError::insufficient_points(2U, 1U);
        const auto f2 = InterpolateError::length_mismatch(4U, 3U);
        const auto f3 = InterpolateError::non_finite(1U);
        const auto f4 = InterpolateError::not_sorted(2U);
        const auto f5 = InterpolateError::duplicate_points(1U, 2U);
        const auto f6 = InterpolateError::invalid_parameter_too_large("nu", 16U);
        const auto f7 = InterpolateError::invalid_parameter_too_small("degree", 1U);
        const auto f8 = InterpolateError::invalid_parameter_non_finite("tolerance");
        const auto f9 = InterpolateError::invalid_parameter_not_positive("rank_tolerance");
        const auto f10 = InterpolateError::invalid_parameter_negative("normal_tolerance");
        const auto f11 = InterpolateError::allocation_failed(4096U);
        const auto f12 = InterpolateError::lower_dimensional(2U);
        const auto f13 = InterpolateError::numerical_limit();
        // [end]

        std::cout << error_code_name(e_short.error().code()) << ": " << e_short.error().message() << '\n';
        std::cout << error_code_name(e_unsorted.error().code()) << " at index "
                  << e_unsorted.error().index().value_or(0U) << '\n';
        std::cout << "recovered coplanar eval = " << recovered_value << '\n';

        if (f1.required() != 2U || f1.actual() != 1U || f2.expected() != 4U || f3.index() != 1U || f4.index() != 2U
            || f5.first() != 1U)
        {
            return 1;
        }
        if (e_dup.error().first() != 1U || e_dup.error().second() != 2U || e_nan.error().index() != 1U)
        {
            return 2;
        }
        if (f6.param_name() != "nu" || f6.param_reason() != ParamReasonKind::TooLarge || f6.param_bound() != 16U)
        {
            return 3;
        }
        if (f7.param_reason() != ParamReasonKind::TooSmall || f8.param_reason() != ParamReasonKind::NonFinite
            || f9.param_reason() != ParamReasonKind::NotPositive || f10.param_reason() != ParamReasonKind::Negative
            || f10.param_reason() == ParamReasonKind::Unsupported)
        {
            return 4;
        }
        if (f11.bytes() != 4096U || f12.affine_dim() != 2U || f13.degeneracy() != DegeneracyKind::NumericalLimit)
        {
            return 5;
        }
        if (std::abs(recovered_value - 2.5) > 1.0e-12)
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
