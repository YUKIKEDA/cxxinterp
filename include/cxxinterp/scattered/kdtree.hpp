// SPDX-License-Identifier: Apache-2.0
/// @file kdtree.hpp
/// @brief Cache-optimal flat bucketed immutable k-d tree with SoA SIMD leaf scanning and zero-allocation queries.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace cxxinterp::detail
{

    /// @brief Result of a single nearest-neighbor query in `FlatKdTree`.
    struct NearestHit
    {
        /// @brief Index of the nearest point in the deduplicated slice passed to `FlatKdTree::build`.
        std::uint32_t item = 0U;
        /// @brief Squared Euclidean distance from the query to the nearest point.
        double dist_sq = 0.0;
    };

    /// @brief Immutable, cache-friendly, SoA-bucketed k-d tree for fast 1-NN queries with zero heap allocations.
    /// @tparam D Spatial dimension (`D >= 1`; `D == 0` compiles safely and returns index 0 with distance 0).
    template <std::size_t D> class FlatKdTree
    {
    public:
        static constexpr std::size_t kBucketSize = 32U;
        static constexpr std::size_t kDimSlots = (D == 0U ? 1U : D);
        static constexpr std::uint32_t kLeafBit = 0x80000000U;

        struct alignas(64) LeafBucket
        {
            std::array<std::array<double, kBucketSize>, kDimSlots> coords{};
            std::array<std::uint32_t, kBucketSize> items{};
            std::uint32_t count = 0U;
        };

        struct InternalNode
        {
            double split_val = 0.0;
            std::uint32_t left = 0U;
            std::uint32_t right = 0U;
            std::uint32_t axis = 0U;
        };

        /// @brief Builds the k-d tree from `points` (non-empty when `D > 0`).
        [[nodiscard]] static FlatKdTree build(std::span<const std::array<double, D>> points)
        {
            FlatKdTree tree;
            if constexpr (D == 0U)
            {
                return tree;
            }
            else
            {
                if (points.empty())
                {
                    return tree;
                }
                std::vector<std::uint32_t> perm(points.size());
                for (std::size_t i = 0U; i < points.size(); ++i)
                {
                    perm[i] = static_cast<std::uint32_t>(i);
                }
                tree.leaves_.reserve((points.size() + kBucketSize - 1U) / (kBucketSize / 2U) + 1U);
                tree.nodes_.reserve(tree.leaves_.capacity());
                tree.root_ = tree.build_range(points, perm, 0U, perm.size());
                return tree;
            }
        }

        /// @brief Finds the nearest point to `query` without allocating heap memory.
        [[nodiscard]] NearestHit nearest_one(const std::array<double, D>& query) const noexcept
        {
            if constexpr (D == 0U)
            {
                return NearestHit{0U, 0.0};
            }
            else
            {
                struct Pending
                {
                    std::uint32_t ref = 0U;
                    double box_dist_sq = 0.0;
                    std::array<double, kDimSlots> outside{};
                };

                if ((root_ & kLeafBit) != 0U)
                {
                    double best_d2 = std::numeric_limits<double>::infinity();
                    std::uint32_t best_item = std::numeric_limits<std::uint32_t>::max();
                    scan_leaf(root_ & ~kLeafBit, query, best_d2, best_item);
                    return NearestHit{best_item, best_d2};
                }

                std::array<Pending, 64U> stack{};
                std::size_t sp = 1U;
                stack[0U] = Pending{root_, 0.0, {}};

                double best_d2 = std::numeric_limits<double>::infinity();
                std::uint32_t best_item = std::numeric_limits<std::uint32_t>::max();

                while (sp > 0U)
                {
                    --sp;
                    Pending cur = stack[sp];
                    if (cur.box_dist_sq > best_d2)
                    {
                        continue;
                    }
                    std::uint32_t node_ref = cur.ref;
                    double box_d2 = cur.box_dist_sq;
                    std::array<double, kDimSlots> outside = cur.outside;

                    while ((node_ref & kLeafBit) == 0U)
                    {
                        const InternalNode& node = nodes_[node_ref];
                        const std::size_t ax = node.axis;
                        const double diff = query[ax] - node.split_val;
                        const bool go_left = (diff < 0.0);
                        const std::uint32_t near_ref = go_left ? node.left : node.right;
                        const std::uint32_t far_ref = go_left ? node.right : node.left;

                        const double prev_out = outside[ax];
                        const double far_d2 = box_d2 - prev_out * prev_out + diff * diff;
                        if (far_d2 <= best_d2 && sp < stack.size())
                        {
                            Pending& pushed = stack[sp++];
                            pushed.ref = far_ref;
                            pushed.box_dist_sq = far_d2;
                            pushed.outside = outside;
                            pushed.outside[ax] = diff;
                        }
                        node_ref = near_ref;
                    }
                    scan_leaf(node_ref & ~kLeafBit, query, best_d2, best_item);
                }
                return NearestHit{best_item, best_d2};
            }
        }

    private:
        [[nodiscard]] std::uint32_t build_range(
            std::span<const std::array<double, D>> points,
            std::vector<std::uint32_t>& perm,
            std::size_t lo,
            std::size_t hi
        )
        {
            if (hi - lo <= kBucketSize)
            {
                const auto leaf_idx = static_cast<std::uint32_t>(leaves_.size());
                LeafBucket bucket{};
                bucket.count = static_cast<std::uint32_t>(hi - lo);
                const double inf = std::numeric_limits<double>::infinity();
                for (std::size_t d = 0U; d < D; ++d)
                {
                    bucket.coords[d].fill(inf);
                }
                bucket.items.fill(std::numeric_limits<std::uint32_t>::max());
                for (std::size_t k = 0U; k < (hi - lo); ++k)
                {
                    const std::uint32_t idx = perm[lo + k];
                    bucket.items[k] = idx;
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        bucket.coords[d][k] = points[idx][d];
                    }
                }
                leaves_.push_back(bucket);
                return kLeafBit | leaf_idx;
            }

            std::size_t best_axis = 0U;
            double best_spread = -1.0;
            for (std::size_t d = 0U; d < D; ++d)
            {
                double min_v = std::numeric_limits<double>::infinity();
                double max_v = -std::numeric_limits<double>::infinity();
                for (std::size_t i = lo; i < hi; ++i)
                {
                    const double v = points[perm[i]][d];
                    min_v = std::min(min_v, v);
                    max_v = std::max(max_v, v);
                }
                const double spread = max_v - min_v;
                if (spread > best_spread)
                {
                    best_spread = spread;
                    best_axis = d;
                }
            }

            const std::size_t mid = lo + (hi - lo) / 2U;
            std::nth_element(
                perm.begin() + static_cast<std::ptrdiff_t>(lo), perm.begin() + static_cast<std::ptrdiff_t>(mid),
                perm.begin() + static_cast<std::ptrdiff_t>(hi), [&](std::uint32_t a, std::uint32_t b) noexcept
            {
                const double va = points[a][best_axis];
                const double vb = points[b][best_axis];
                return (va < vb) || (va == vb && a < b);
            }
            );
            const double split_val = points[perm[mid]][best_axis];

            const auto node_idx = static_cast<std::uint32_t>(nodes_.size());
            nodes_.push_back(InternalNode{});
            const std::uint32_t left_ref = build_range(points, perm, lo, mid);
            const std::uint32_t right_ref = build_range(points, perm, mid, hi);
            nodes_[node_idx] = InternalNode{split_val, left_ref, right_ref, static_cast<std::uint32_t>(best_axis)};
            return node_idx;
        }

        void scan_leaf(
            std::uint32_t leaf_idx, const std::array<double, D>& query, double& best_d2, std::uint32_t& best_item
        ) const noexcept
        {
            const LeafBucket& bucket = leaves_[leaf_idx];
            alignas(64) std::array<double, kBucketSize> dist2{};
            const double q0 = query[0U];
            const auto& c0 = bucket.coords[0U];
            for (std::size_t k = 0U; k < kBucketSize; ++k)
            {
                const double d = c0[k] - q0;
                dist2[k] = d * d;
            }
            for (std::size_t d = 1U; d < D; ++d)
            {
                const double qd = query[d];
                const auto& cd = bucket.coords[d];
                for (std::size_t k = 0U; k < kBucketSize; ++k)
                {
                    const double diff = cd[k] - qd;
                    dist2[k] += diff * diff;
                }
            }
            const std::uint32_t count = bucket.count;
            for (std::size_t k = 0U; k < count; ++k)
            {
                const double d2 = dist2[k];
                const std::uint32_t item = bucket.items[k];
                if (d2 < best_d2 || (d2 == best_d2 && item < best_item))
                {
                    best_d2 = d2;
                    best_item = item;
                }
            }
        }

        std::vector<InternalNode> nodes_;
        std::vector<LeafBucket> leaves_;
        std::uint32_t root_ = kLeafBit;
    };

}  // namespace cxxinterp::detail
