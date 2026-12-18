// SPDX-License-Identifier: Apache-2.0
/// @file allocation_audit.hpp
/// @brief Thread-local heap allocation audit utility for zero-allocation hot-path tests.

#pragma once

#include <cstddef>
#include <source_location>

namespace cxxinterp::test_support
{

    enum class AuditMode
    {
        CppOnly,
    };

    enum class AuditExpectation
    {
        AssertZeroOnExit,
        Manual,
    };

    [[nodiscard]] std::size_t thread_allocation_count() noexcept;

    void touch_for_test(const void* ptr) noexcept;

    class NoAllocationScope final
    {
    public:
        explicit NoAllocationScope(
            AuditMode mode = AuditMode::CppOnly,
            AuditExpectation expectation = AuditExpectation::AssertZeroOnExit,
            std::source_location loc = std::source_location::current()
        ) noexcept;

        ~NoAllocationScope() noexcept;

        NoAllocationScope(const NoAllocationScope&) = delete;
        NoAllocationScope& operator=(const NoAllocationScope&) = delete;
        NoAllocationScope(NoAllocationScope&&) = delete;
        NoAllocationScope& operator=(NoAllocationScope&&) = delete;

        [[nodiscard]] std::size_t delta_allocations() const noexcept;

    private:
        std::size_t start_count_;
        AuditExpectation expectation_;
        std::source_location loc_;
    };

}  // namespace cxxinterp::test_support
