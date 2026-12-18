// SPDX-License-Identifier: Apache-2.0
/// @file error.hpp
/// @brief Error categories, diagnostic enums, and the trivially copyable InterpolateError value type.

#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>

namespace cxxinterp
{

    /// @brief Top-level error categories returned by cxxinterp constructors and batch writers.
    enum class ErrorCode : std::uint8_t
    {
        /// @brief Fewer data points than required by the interpolator.
        InsufficientPoints,
        /// @brief Two paired inputs (coordinates/values or query/output buffers) differ in length.
        LengthMismatch,
        /// @brief A coordinate, value, or derived slope/coefficient is NaN or infinite.
        NonFinite,
        /// @brief 1D coordinates fail strict ascending order.
        NotSorted,
        /// @brief Two neighboring 1D coordinates are identical.
        DuplicatePoints,
        /// @brief A non-data parameter is outside its supported domain.
        InvalidParameter,
        /// @brief Memory allocation failed or exceeded container limits.
        AllocationFailed,
        /// @brief Scattered points cannot be triangulated into full-dimensional simplices.
        DegenerateGeometry,
    };

    /// @brief Specific reason for an `ErrorCode::InvalidParameter` failure.
    enum class ParamReasonKind : std::uint8_t
    {
        /// @brief Parameter exceeds the maximum supported bound.
        TooLarge,
        /// @brief Parameter is below the minimum supported bound.
        TooSmall,
        /// @brief Parameter is NaN or infinite.
        NonFinite,
        /// @brief Parameter is valid alone but unsupported with the remaining arguments.
        Unsupported,
        /// @brief Parameter is zero or negative when strictly positive is required.
        NotPositive,
        /// @brief Parameter is negative when non-negative is required.
        Negative,
    };

    /// @brief Specific reason for an `ErrorCode::DegenerateGeometry` failure.
    enum class DegeneracyKind : std::uint8_t
    {
        /// @brief Distinct points lie in an affine subspace of dimension `< D`.
        LowerDimensional,
        /// @brief Triangulation exhausted exact arithmetic or encountered a Qhull numerical failure.
        NumericalLimit,
    };

    /// @brief Non-throwing value error returned via `std::expected` across cxxinterp APIs.
    /// @details Trivially copyable and heap-free; human-readable text is formatted on demand by `message()`.
    class InterpolateError
    {
    public:
        /// @brief Constructs an `InsufficientPoints` error.
        [[nodiscard]] static constexpr InterpolateError insufficient_points(
            std::size_t required, std::size_t actual
        ) noexcept
        {
            InterpolateError err(ErrorCode::InsufficientPoints);
            err.primary_ = required;
            err.secondary_ = actual;
            return err;
        }

        /// @brief Constructs a `LengthMismatch` error.
        [[nodiscard]] static constexpr InterpolateError length_mismatch(
            std::size_t expected, std::size_t actual
        ) noexcept
        {
            InterpolateError err(ErrorCode::LengthMismatch);
            err.primary_ = expected;
            err.secondary_ = actual;
            return err;
        }

        /// @brief Constructs a `NonFinite` error recording the offending index.
        [[nodiscard]] static constexpr InterpolateError non_finite(std::size_t index) noexcept
        {
            InterpolateError err(ErrorCode::NonFinite);
            err.primary_ = index;
            return err;
        }

        /// @brief Constructs a `NotSorted` error recording the decreasing coordinate index.
        [[nodiscard]] static constexpr InterpolateError not_sorted(std::size_t index) noexcept
        {
            InterpolateError err(ErrorCode::NotSorted);
            err.primary_ = index;
            return err;
        }

        /// @brief Constructs a `DuplicatePoints` error recording the indices of the equal pair.
        [[nodiscard]] static constexpr InterpolateError duplicate_points(std::size_t first, std::size_t second) noexcept
        {
            InterpolateError err(ErrorCode::DuplicatePoints);
            err.primary_ = first;
            err.secondary_ = second;
            return err;
        }

        /// @brief Constructs an `InvalidParameter` error with `ParamReasonKind::TooLarge`.
        [[nodiscard]] static constexpr InterpolateError invalid_parameter_too_large(
            std::string_view name, std::size_t max
        ) noexcept
        {
            InterpolateError err(ErrorCode::InvalidParameter);
            err.param_name_ = name;
            err.param_reason_ = ParamReasonKind::TooLarge;
            err.primary_ = max;
            return err;
        }

        /// @brief Constructs an `InvalidParameter` error with `ParamReasonKind::TooSmall`.
        [[nodiscard]] static constexpr InterpolateError invalid_parameter_too_small(
            std::string_view name, std::size_t min
        ) noexcept
        {
            InterpolateError err(ErrorCode::InvalidParameter);
            err.param_name_ = name;
            err.param_reason_ = ParamReasonKind::TooSmall;
            err.primary_ = min;
            return err;
        }

        /// @brief Constructs an `InvalidParameter` error with `ParamReasonKind::NonFinite`.
        [[nodiscard]] static constexpr InterpolateError invalid_parameter_non_finite(std::string_view name) noexcept
        {
            InterpolateError err(ErrorCode::InvalidParameter);
            err.param_name_ = name;
            err.param_reason_ = ParamReasonKind::NonFinite;
            return err;
        }

        /// @brief Constructs an `InvalidParameter` error with `ParamReasonKind::NotPositive`.
        [[nodiscard]] static constexpr InterpolateError invalid_parameter_not_positive(std::string_view name) noexcept
        {
            InterpolateError err(ErrorCode::InvalidParameter);
            err.param_name_ = name;
            err.param_reason_ = ParamReasonKind::NotPositive;
            return err;
        }

        /// @brief Constructs an `InvalidParameter` error with `ParamReasonKind::Negative`.
        [[nodiscard]] static constexpr InterpolateError invalid_parameter_negative(std::string_view name) noexcept
        {
            InterpolateError err(ErrorCode::InvalidParameter);
            err.param_name_ = name;
            err.param_reason_ = ParamReasonKind::Negative;
            return err;
        }

        /// @brief Constructs an `AllocationFailed` error recording the requested byte count.
        [[nodiscard]] static constexpr InterpolateError allocation_failed(std::size_t bytes) noexcept
        {
            InterpolateError err(ErrorCode::AllocationFailed);
            err.primary_ = bytes;
            return err;
        }

        /// @brief Constructs a `DegenerateGeometry` error for lower-dimensional point sets.
        [[nodiscard]] static constexpr InterpolateError lower_dimensional(std::size_t affine_dim) noexcept
        {
            InterpolateError err(ErrorCode::DegenerateGeometry);
            err.degeneracy_ = DegeneracyKind::LowerDimensional;
            err.primary_ = affine_dim;
            return err;
        }

        /// @brief Constructs a `DegenerateGeometry` error for numerical triangulation limits.
        [[nodiscard]] static constexpr InterpolateError numerical_limit() noexcept
        {
            InterpolateError err(ErrorCode::DegenerateGeometry);
            err.degeneracy_ = DegeneracyKind::NumericalLimit;
            return err;
        }

        /// @brief Returns the top-level error category.
        [[nodiscard]] constexpr ErrorCode code() const noexcept { return code_; }

        /// @brief Returns the required point count for `InsufficientPoints`.
        [[nodiscard]] constexpr std::optional<std::size_t> required() const noexcept
        {
            return (code_ == ErrorCode::InsufficientPoints) ? std::optional<std::size_t>{primary_} : std::nullopt;
        }

        /// @brief Returns the expected length for `LengthMismatch`.
        [[nodiscard]] constexpr std::optional<std::size_t> expected() const noexcept
        {
            return (code_ == ErrorCode::LengthMismatch) ? std::optional<std::size_t>{primary_} : std::nullopt;
        }

        /// @brief Returns the actual count for `InsufficientPoints` or `LengthMismatch`.
        [[nodiscard]] constexpr std::optional<std::size_t> actual() const noexcept
        {
            return (code_ == ErrorCode::InsufficientPoints || code_ == ErrorCode::LengthMismatch)
                ? std::optional<std::size_t>{secondary_}
                : std::nullopt;
        }

        /// @brief Returns the offending index for `NonFinite` or `NotSorted`.
        [[nodiscard]] constexpr std::optional<std::size_t> index() const noexcept
        {
            return (code_ == ErrorCode::NonFinite || code_ == ErrorCode::NotSorted)
                ? std::optional<std::size_t>{primary_}
                : std::nullopt;
        }

        /// @brief Returns the first duplicate index for `DuplicatePoints`.
        [[nodiscard]] constexpr std::optional<std::size_t> first() const noexcept
        {
            return (code_ == ErrorCode::DuplicatePoints) ? std::optional<std::size_t>{primary_} : std::nullopt;
        }

        /// @brief Returns the second duplicate index for `DuplicatePoints`.
        [[nodiscard]] constexpr std::optional<std::size_t> second() const noexcept
        {
            return (code_ == ErrorCode::DuplicatePoints) ? std::optional<std::size_t>{secondary_} : std::nullopt;
        }

        /// @brief Returns the offending parameter name for `InvalidParameter`.
        [[nodiscard]] constexpr std::optional<std::string_view> param_name() const noexcept
        {
            return (code_ == ErrorCode::InvalidParameter) ? std::optional<std::string_view>{param_name_} : std::nullopt;
        }

        /// @brief Returns the parameter failure reason for `InvalidParameter`.
        [[nodiscard]] constexpr std::optional<ParamReasonKind> param_reason() const noexcept
        {
            return (code_ == ErrorCode::InvalidParameter) ? std::optional<ParamReasonKind>{param_reason_}
                                                          : std::nullopt;
        }

        /// @brief Returns the upper/lower parameter bound for `TooLarge` or `TooSmall`.
        [[nodiscard]] constexpr std::optional<std::size_t> param_bound() const noexcept
        {
            return (code_ == ErrorCode::InvalidParameter
                       && (param_reason_ == ParamReasonKind::TooLarge || param_reason_ == ParamReasonKind::TooSmall))
                ? std::optional<std::size_t>{primary_}
                : std::nullopt;
        }

        /// @brief Returns the requested allocation size for `AllocationFailed`.
        [[nodiscard]] constexpr std::optional<std::size_t> bytes() const noexcept
        {
            return (code_ == ErrorCode::AllocationFailed) ? std::optional<std::size_t>{primary_} : std::nullopt;
        }

        /// @brief Returns the geometry degeneracy kind for `DegenerateGeometry`.
        [[nodiscard]] constexpr std::optional<DegeneracyKind> degeneracy() const noexcept
        {
            return (code_ == ErrorCode::DegenerateGeometry) ? std::optional<DegeneracyKind>{degeneracy_} : std::nullopt;
        }

        /// @brief Returns the affine subspace dimension for `DegeneracyKind::LowerDimensional`.
        [[nodiscard]] constexpr std::optional<std::size_t> affine_dim() const noexcept
        {
            return (code_ == ErrorCode::DegenerateGeometry && degeneracy_ == DegeneracyKind::LowerDimensional)
                ? std::optional<std::size_t>{primary_}
                : std::nullopt;
        }

        /// @brief Formats a human-readable diagnostic message.
        [[nodiscard]] std::string message() const;

        /// @brief Compares two `InterpolateError` values by fields.
        [[nodiscard]] constexpr bool operator==(const InterpolateError& other) const noexcept = default;

    private:
        constexpr explicit InterpolateError(ErrorCode code) noexcept : code_(code) {}

        ErrorCode code_{ErrorCode::InvalidParameter};
        ParamReasonKind param_reason_{ParamReasonKind::Unsupported};
        DegeneracyKind degeneracy_{DegeneracyKind::NumericalLimit};
        std::size_t primary_{0};
        std::size_t secondary_{0};
        std::string_view param_name_{};
    };

}  // namespace cxxinterp
