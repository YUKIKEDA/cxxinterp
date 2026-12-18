// SPDX-License-Identifier: Apache-2.0
/// @file delaunay.hpp
/// @brief Internal Qhull-isolated Delaunay triangulation interface.

#pragma once

#include "cxxinterp/core/error.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <span>
#include <vector>

namespace cxxinterp::detail
{

    /// @brief Sentinel neighbor index indicating a convex-hull boundary face.
    inline constexpr std::uint32_t k_no_neighbor = std::numeric_limits<std::uint32_t>::max();

    /// @brief Flat simplex vertices and opposite-face neighbors (`D + 1` entries per simplex).
    struct DelaunayTriangulation
    {
        std::vector<std::uint32_t> simplices;
        std::vector<std::uint32_t> neighbors;
    };

    /// @brief Computes the Delaunay triangulation of row-major points (`n_points * dim`) via Qhull (`dim >= 2`)
    /// or direct sorting (`dim == 1`), deduplicating identical points to their first index.
    [[nodiscard]] std::expected<DelaunayTriangulation, InterpolateError> triangulate_delaunay(
        std::span<const double> points_row_major, std::size_t n_points, std::size_t dim
    );

}  // namespace cxxinterp::detail
