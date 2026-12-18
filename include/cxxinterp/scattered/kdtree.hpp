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
        /// @brief Original input index of the nearest point (`UINT32_MAX` when pruned by `max_dist_sq`).
        std::uint32_t item = 0U;
        /// @brief Squared Euclidean distance from the query to the nearest point.
        double dist_sq = 0.0;
    };

    /// @brief Immutable, cache-friendly, SoA-bucketed k-d tree for fast 1-NN queries with zero heap allocations.
    /// @tparam D Spatial dimension (`D >= 1`; `D == 0` compiles safely and returns index 0 with distance 0).
    template <std::size_t D> class FlatKdTree
    {
    public:
        static constexpr std::size_t kBucketSize = 16U;
        static constexpr std::size_t kDimSlots = (D == 0U ? 1U : D);
        static constexpr std::uint32_t kLeafBit = 0x80000000U;

        struct alignas(64) LeafBucket
        {
            std::array<std::array<double, kBucketSize>, kDimSlots> coords{};
            std::array<std::uint32_t, kBucketSize> items{};
        };

        struct InternalNode
        {
            double split_val = 0.0;
            std::uint32_t left = 0U;
            std::uint32_t right = 0U;
            std::uint32_t axis = 0U;
        };

        /// @brief Contiguous build entry pairing coordinates with their original input index.
        struct BuildPoint
        {
            std::array<double, kDimSlots> coords{};
            std::uint32_t orig_idx = 0U;
        };

        /// @brief Builds the k-d tree from `points` (non-empty when `D > 0`), mapping leaves to `0..points.size()-1`.
        [[nodiscard]] static FlatKdTree build(std::span<const std::array<double, D>> points)
        {
            std::vector<BuildPoint> entries(points.size());
            if constexpr (D > 0U)
            {
                for (std::size_t i = 0U; i < points.size(); ++i)
                {
                    entries[i].coords = points[i];
                    entries[i].orig_idx = static_cast<std::uint32_t>(i);
                }
            }
            return build_from_entries(entries);
        }

        /// @brief Builds the k-d tree by partitioning `entries` in place without indirect pointer-chasing.
        [[nodiscard]] static FlatKdTree build_from_entries(std::vector<BuildPoint>& entries)
        {
            FlatKdTree tree;
            if constexpr (D == 0U)
            {
                return tree;
            }
            else
            {
                if (entries.empty())
                {
                    return tree;
                }
                tree.leaves_.reserve((entries.size() + kBucketSize - 1U) / (kBucketSize / 2U) + 1U);
                tree.nodes_.reserve(tree.leaves_.capacity());
                tree.root_ = tree.build_range(entries, 0U, entries.size());
                return tree;
            }
        }

        /// @brief Finds the nearest point to `query` within `max_dist_sq` without allocating heap memory.
        [[nodiscard]] NearestHit nearest_one(
            const std::array<double, D>& query, double max_dist_sq = std::numeric_limits<double>::infinity()
        ) const noexcept
        {
            if constexpr (D == 0U)
            {
                return NearestHit{0U, 0.0};
            }
            else
            {
                struct Pending
                {
                    std::uint32_t ref;
                    double box_dist_sq;
                    std::array<double, kDimSlots> outside;
                };

                double best_d2 = max_dist_sq;
                std::uint32_t best_item = std::numeric_limits<std::uint32_t>::max();

                if ((root_ & kLeafBit) != 0U)
                {
                    scan_leaf(root_ & ~kLeafBit, query, best_d2, best_item);
                    return NearestHit{best_item, best_d2};
                }

                // Default-initialized without braces so unvisited stack slots are not zero-filled per query.
                std::array<Pending, 64U> stack;
                std::size_t sp = 0U;

                std::uint32_t node_ref = root_;
                double box_d2 = 0.0;
                std::array<double, kDimSlots> outside{};

                for (;;)
                {
                    while ((node_ref & kLeafBit) == 0U)
                    {
                        const InternalNode& node = nodes_[node_ref];
                        const std::size_t ax = node.axis;
                        const double diff = query[ax] - node.split_val;
                        const bool go_left = (diff < 0.0);
                        const std::uint32_t near_ref = go_left ? node.left : node.right;
                        const std::uint32_t far_ref = go_left ? node.right : node.left;

                        const double prev_out = outside[ax];
                        const double base_d2 = std::max(0.0, box_d2 - (prev_out * prev_out));
                        const double far_d2 = base_d2 + (diff * diff);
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

                    bool found_next = false;
                    while (sp > 0U)
                    {
                        const Pending& top = stack[--sp];
                        if (top.box_dist_sq <= best_d2)
                        {
                            node_ref = top.ref;
                            box_d2 = top.box_dist_sq;
                            outside = top.outside;
                            found_next = true;
                            break;
                        }
                    }
                    if (!found_next)
                    {
                        break;
                    }
                }
                return NearestHit{best_item, best_d2};
            }
        }

    private:
        [[nodiscard]] std::uint32_t build_range(std::vector<BuildPoint>& entries, std::size_t lo, std::size_t hi)
        {
            const std::size_t count = hi - lo;
            if (count <= kBucketSize)
            {
                const auto leaf_idx = static_cast<std::uint32_t>(leaves_.size());
                leaves_.emplace_back();
                LeafBucket& bucket = leaves_.back();
                const double inf = std::numeric_limits<double>::infinity();
                for (std::size_t k = 0U; k < count; ++k)
                {
                    const BuildPoint& bp = entries[lo + k];
                    bucket.items[k] = bp.orig_idx;
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        bucket.coords[d][k] = bp.coords[d];
                    }
                }
                for (std::size_t k = count; k < kBucketSize; ++k)
                {
                    bucket.items[k] = std::numeric_limits<std::uint32_t>::max();
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        bucket.coords[d][k] = inf;
                    }
                }
                return kLeafBit | leaf_idx;
            }

            std::array<double, D> min_v{};
            std::array<double, D> max_v{};
            min_v.fill(std::numeric_limits<double>::infinity());
            max_v.fill(-std::numeric_limits<double>::infinity());
            for (std::size_t i = lo; i < hi; ++i)
            {
                const auto& c = entries[i].coords;
                for (std::size_t d = 0U; d < D; ++d)
                {
                    min_v[d] = std::min(min_v[d], c[d]);
                    max_v[d] = std::max(max_v[d], c[d]);
                }
            }

            std::size_t best_axis = 0U;
            double best_spread = -1.0;
            for (std::size_t d = 0U; d < D; ++d)
            {
                const double spread = max_v[d] - min_v[d];
                if (spread > best_spread)
                {
                    best_spread = spread;
                    best_axis = d;
                }
            }

            const std::size_t mid = lo + (count / 2U);
            std::nth_element(
                entries.begin() + static_cast<std::ptrdiff_t>(lo), entries.begin() + static_cast<std::ptrdiff_t>(mid),
                entries.begin() + static_cast<std::ptrdiff_t>(hi),
                [best_axis](const BuildPoint& a, const BuildPoint& b) noexcept
            {
                const double va = a.coords[best_axis];
                const double vb = b.coords[best_axis];
                return (va < vb) || (va == vb && a.orig_idx < b.orig_idx);
            }
            );
            const double split_val = entries[mid].coords[best_axis];

            const auto node_idx = static_cast<std::uint32_t>(nodes_.size());
            nodes_.push_back(InternalNode{});
            const std::uint32_t left_ref = build_range(entries, lo, mid);
            const std::uint32_t right_ref = build_range(entries, mid, hi);
            nodes_[node_idx] = InternalNode{split_val, left_ref, right_ref, static_cast<std::uint32_t>(best_axis)};
            return node_idx;
        }

        void scan_leaf(
            std::uint32_t leaf_idx, const std::array<double, D>& query, double& best_d2, std::uint32_t& best_item
        ) const noexcept
        {
            const LeafBucket& bucket = leaves_[leaf_idx];
            alignas(64) std::array<double, kBucketSize> dist2;
            double leaf_min = std::numeric_limits<double>::infinity();

            for (std::size_t k = 0U; k < kBucketSize; ++k)
            {
                double d2 = 0.0;
                for (std::size_t d = 0U; d < D; ++d)
                {
                    const double diff = bucket.coords[d][k] - query[d];
                    d2 += diff * diff;
                }
                dist2[k] = d2;
                leaf_min = std::min(leaf_min, d2);
            }
            if (!(leaf_min <= best_d2))
            {
                return;
            }
            for (std::size_t k = 0U; k < kBucketSize; ++k)
            {
                const double d2 = dist2[k];
                if (d2 <= best_d2)
                {
                    const std::uint32_t item = bucket.items[k];
                    if (d2 < best_d2 || item < best_item)
                    {
                        best_d2 = d2;
                        best_item = item;
                    }
                }
            }
        }

        std::vector<InternalNode> nodes_;
        std::vector<LeafBucket> leaves_;
        std::uint32_t root_ = kLeafBit;
    };

}  // namespace cxxinterp::detail
