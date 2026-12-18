// SPDX-License-Identifier: Apache-2.0
/// @file error.cpp
/// @brief Diagnostic message formatting for InterpolateError.

#include "cxxinterp/core/error.hpp"

#include <format>

namespace cxxinterp
{

    std::string InterpolateError::message() const
    {
        switch (code_)
        {
            case ErrorCode::InsufficientPoints:
                return std::format("insufficient points: required {}, got {}", primary_, secondary_);
            case ErrorCode::LengthMismatch:
                return std::format("length mismatch: expected {}, got {}", primary_, secondary_);
            case ErrorCode::NonFinite:
                return std::format("non-finite value at index {}", primary_);
            case ErrorCode::NotSorted:
                return std::format("coordinates are not strictly increasing at index {}", primary_);
            case ErrorCode::DuplicatePoints:
                return std::format("duplicate points at indices {} and {}", primary_, secondary_);
            case ErrorCode::InvalidParameter:
                switch (param_reason_)
                {
                    case ParamReasonKind::TooLarge:
                        return std::format("invalid parameter `{}`: larger than {}", param_name_, primary_);
                    case ParamReasonKind::TooSmall:
                        return std::format("invalid parameter `{}`: smaller than {}", param_name_, primary_);
                    case ParamReasonKind::NonFinite:
                        return std::format("invalid parameter `{}`: not finite", param_name_);
                    case ParamReasonKind::Unsupported:
                        return std::format(
                            "invalid parameter `{}`: not supported with the other arguments", param_name_
                        );
                    case ParamReasonKind::NotPositive:
                        return std::format("invalid parameter `{}`: not above zero", param_name_);
                    case ParamReasonKind::Negative:
                        return std::format("invalid parameter `{}`: negative", param_name_);
                }
                break;
            case ErrorCode::AllocationFailed:
                return std::format("an allocation of {} bytes failed", primary_);
            case ErrorCode::DegenerateGeometry:
                switch (degeneracy_)
                {
                    case DegeneracyKind::LowerDimensional:
                        return std::format(
                            "the points cannot be triangulated: the points lie in an affine subspace of dimension {}",
                            primary_
                        );
                    case DegeneracyKind::NumericalLimit:
                        return "the points cannot be triangulated: the exact arithmetic could not be carried out";
                }
                break;
        }
        return "unknown interpolation error";
    }

}  // namespace cxxinterp
