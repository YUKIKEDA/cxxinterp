// SPDX-License-Identifier: Apache-2.0
/// @file subspace_linear_nd.hpp
/// @brief Rank-adaptive scattered linear interpolator projecting degenerate point sets onto orthonormal subspaces.

#pragma once

#include "cxxinterp/core/error.hpp"
#include "cxxinterp/core/extrapolate.hpp"
#include "cxxinterp/core/interpolator.hpp"
#include "cxxinterp/core/search.hpp"
#include "cxxinterp/core/value.hpp"
#include "cxxinterp/oned/linear.hpp"
#include "cxxinterp/scattered/linear_nd.hpp"
#include "cxxinterp/scattered/mesh.hpp"
#include "cxxinterp/scattered/scaling.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

namespace cxxinterp
{

    /// @brief Caller-held cursor unifying 1D interval and N-D simplex hints across subspace ranks.
    struct SubspaceHint
    {
        /// @brief Last 1D interval index used when `affine_dim() == 1`.
        std::size_t interval = 0U;
        /// @brief Last simplex index used when `affine_dim() >= 2`.
        std::uint32_t simplex = 0U;

        /// @brief Equality comparison for testing and cursor inspection.
        [[nodiscard]] constexpr bool operator==(const SubspaceHint& other) const noexcept = default;
    };

    namespace detail
    {

        inline constexpr double k_default_rank_tol = 1.0e-12;
        inline constexpr double k_default_normal_rel_tol = 1.0e-9;
        inline constexpr double k_line_merge_rel_tol = 1.0e-14;

        template <typename Interp, typename Pt>
        [[nodiscard]] auto eval_nd_with_optional_hint(
            const Interp& interp, const Pt& pt, std::uint32_t& simplex_cursor
        ) noexcept
        {
            SimplexHint native_hint{simplex_cursor};
            const auto res = interp.eval_hinted(pt, native_hint);
            simplex_cursor = native_hint.simplex;
            return res;
        }

        /// @brief Computes `factor * ||vec||_2` with power-of-two exponent scaling so near-`DBL_MAX` vectors
        /// multiplied by small relative tolerances (`factor <= 1`) never overflow intermediate norms.
        template <std::size_t N>
        [[nodiscard]] double scaled_l2_norm_times(const std::array<double, N>& vec, double factor = 1.0) noexcept
        {
            double max_abs = 0.0;
            for (std::size_t i = 0U; i < N; ++i)
            {
                const double a = std::abs(vec[i]);
                if (!std::isfinite(a))
                {
                    return std::numeric_limits<double>::quiet_NaN();
                }
                max_abs = std::max(max_abs, a);
            }
            if (!(max_abs > 0.0))
            {
                return 0.0;
            }
            const int exp = std::ilogb(max_abs);
            double sum_sq = 0.0;
            for (std::size_t i = 0U; i < N; ++i)
            {
                const double s = std::scalbn(vec[i], -exp);
                sum_sq += s * s;
            }
            return std::scalbn(factor * std::sqrt(sum_sq), exp);
        }

        /// @brief Computes `(a - b) * 2^(-exp_shift)` (when `use_exp_shift`) without overflowing `a - b` near
        /// `DBL_MAX`.
        [[nodiscard]] inline double shifted_diff(double a, double b, int exp_shift, bool use_exp_shift) noexcept
        {
            const double diff = a - b;
            if (!use_exp_shift)
            {
                return diff;
            }
            return std::isfinite(diff) ? std::scalbn(diff, -exp_shift)
                                       : (std::scalbn(a, -exp_shift) - std::scalbn(b, -exp_shift));
        }

        template <typename V> struct SubspaceConstantBackend
        {
            V value{};
        };

        template <typename V> struct SubspaceLine1DBackend
        {
            Linear1D<double, V> interp;
            double u_min = 0.0;
            double u_max = 0.0;
            double span = 0.0;
            double edge_eps = 0.0;
        };

        template <std::size_t D, typename V, typename Seq> struct SubspaceVariantBuilder;

        template <std::size_t D, typename V, std::size_t... ExtraRanks>
        struct SubspaceVariantBuilder<D, V, std::index_sequence<ExtraRanks...>>
        {
            using type = std::variant<
                SubspaceConstantBackend<V>,
                SubspaceLine1DBackend<V>,
                LinearNDInterpolator<ExtraRanks + 2U, V>...>;
        };

        template <std::size_t D, typename V> struct SubspaceVariantSelector
        {
            using type = typename SubspaceVariantBuilder<D, V, std::make_index_sequence<D - 1U>>::type;
        };

        template <typename V> struct SubspaceVariantSelector<0U, V>
        {
            using type = std::variant<SubspaceConstantBackend<V>>;
        };

        template <typename V> struct SubspaceVariantSelector<1U, V>
        {
            using type = std::variant<SubspaceConstantBackend<V>, SubspaceLine1DBackend<V>>;
        };

        template <std::size_t D> struct OrthonormalFrameResult
        {
            static constexpr std::size_t kSlots = (D == 0U ? 1U : D);

            std::array<double, kSlots> origin{};
            std::array<std::array<double, kSlots>, kSlots> frame{};
            std::array<double, kSlots> singular_values{};
            double max_spread = 0.0;
            double max_spread_scaled = 0.0;
            int exp_shift = 0;
            bool use_exp_shift = false;
            std::size_t rank = 0U;
        };

        /// @brief Computes centroid, principal orthonormal frame (`O(D)`), and numerical affine rank via R-SVD
        /// (exponent-normalized Householder QR followed by one-sided Hestenes Jacobi SVD on `D x D`).
        template <std::size_t D>
        [[nodiscard]] OrthonormalFrameResult<D> extract_orthonormal_subspace(
            std::span<const std::array<double, D>> unique_points, double rank_tol
        )
        {
            OrthonormalFrameResult<D> res{};
            for (std::size_t r = 0U; r < D; ++r)
            {
                res.frame[r][r] = 1.0;
            }
            if constexpr (D == 0U)
            {
                return res;
            }
            else
            {
                const std::size_t m = unique_points.size();
                if (m == 0U)
                {
                    return res;
                }
                if (m == 1U)
                {
                    res.origin = unique_points[0U];
                    return res;
                }

                std::array<double, D> min_v{};
                std::array<double, D> max_v{};
                min_v.fill(std::numeric_limits<double>::infinity());
                max_v.fill(-std::numeric_limits<double>::infinity());
                for (const auto& pt : unique_points)
                {
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        min_v[d] = std::min(min_v[d], pt[d]);
                        max_v[d] = std::max(max_v[d], pt[d]);
                    }
                }

                std::array<double, D> box_mid{};
                double max_half_span = 0.0;
                for (std::size_t d = 0U; d < D; ++d)
                {
                    box_mid[d] = (0.5 * min_v[d]) + (0.5 * max_v[d]);
                    const double half_a = std::abs(max_v[d] - box_mid[d]);
                    const double half_b = std::abs(box_mid[d] - min_v[d]);
                    max_half_span = std::max({max_half_span, half_a, half_b});
                }

                if (!(max_half_span > 0.0))
                {
                    res.origin = unique_points[0U];
                    return res;
                }

                const int exp_shift = std::ilogb(max_half_span);
                res.exp_shift = exp_shift;
                res.use_exp_shift = (exp_shift < -50) || (exp_shift > 50);

                // Shift coordinates by exact power-of-two `2^(-exp_shift)` so entries lie in `[-2, 2]`
                // with zero mantissa rounding and full immunity to extreme-scale overflow/underflow.
                std::vector<std::array<double, D>> work(m);
                std::array<double, D> mean_scaled{};
                mean_scaled.fill(0.0);
                for (std::size_t i = 0U; i < m; ++i)
                {
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        const double s = std::scalbn(unique_points[i][d] - box_mid[d], -exp_shift);
                        work[i][d] = s;
                        mean_scaled[d] += s;
                    }
                }
                const double inv_m = 1.0 / static_cast<double>(m);
                for (std::size_t d = 0U; d < D; ++d)
                {
                    mean_scaled[d] *= inv_m;
                    res.origin[d] = box_mid[d] + std::scalbn(mean_scaled[d], exp_shift);
                }

                double max_dist_sq_scaled = 0.0;
                for (std::size_t i = 0U; i < m; ++i)
                {
                    double d2 = 0.0;
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        work[i][d] -= mean_scaled[d];
                        d2 += work[i][d] * work[i][d];
                    }
                    max_dist_sq_scaled = std::max(max_dist_sq_scaled, d2);
                }
                res.max_spread_scaled = std::sqrt(max_dist_sq_scaled);
                res.max_spread = std::scalbn(res.max_spread_scaled, exp_shift);

                // Compress `m x D` centered matrix `work` into `D x D` matrix `r_mat` via Householder QR.
                std::array<std::array<double, D>, D> r_mat{};
                if (m <= D)
                {
                    for (std::size_t i = 0U; i < m; ++i)
                    {
                        r_mat[i] = work[i];
                    }
                }
                else
                {
                    for (std::size_t col = 0U; col < D; ++col)
                    {
                        double norm_sq = 0.0;
                        for (std::size_t row = col; row < m; ++row)
                        {
                            norm_sq += work[row][col] * work[row][col];
                        }
                        if (!(norm_sq > 0.0))
                        {
                            continue;
                        }
                        const double norm = std::sqrt(norm_sq);
                        const double x0 = work[col][col];
                        const double alpha = (x0 >= 0.0) ? -norm : norm;
                        const double v0 = x0 - alpha;
                        const double v_norm_sq = (norm_sq - (x0 * x0)) + (v0 * v0);
                        if (!(v_norm_sq > 0.0))
                        {
                            continue;
                        }
                        work[col][col] = v0;
                        const double beta = 2.0 / v_norm_sq;

                        for (std::size_t j = col + 1U; j < D; ++j)
                        {
                            double dot = 0.0;
                            for (std::size_t row = col; row < m; ++row)
                            {
                                dot += work[row][col] * work[row][j];
                            }
                            const double scale = beta * dot;
                            for (std::size_t row = col; row < m; ++row)
                            {
                                work[row][j] -= scale * work[row][col];
                            }
                        }
                        work[col][col] = alpha;
                    }
                    for (std::size_t i = 0U; i < D; ++i)
                    {
                        for (std::size_t j = i; j < D; ++j)
                        {
                            r_mat[i][j] = work[i][j];
                        }
                    }
                }

                // Normalize `r_mat` by `1 / sqrt(m)` so column norms stay O(1) independent of point count `m`.
                const double inv_sqrt_m = 1.0 / std::sqrt(static_cast<double>(m));
                for (std::size_t i = 0U; i < D; ++i)
                {
                    for (std::size_t j = 0U; j < D; ++j)
                    {
                        r_mat[i][j] *= inv_sqrt_m;
                    }
                }

                // One-sided Hestenes Jacobi SVD on `r_mat` (`D x D`): accumulates exact Givens rotations into `v_mat`.
                std::array<std::array<double, D>, D> v_mat{};
                for (std::size_t d = 0U; d < D; ++d)
                {
                    v_mat[d][d] = 1.0;
                }

                constexpr std::size_t k_max_sweeps = 24U;
                constexpr double k_jacobi_eps = std::numeric_limits<double>::epsilon();
                for (std::size_t sweep = 0U; sweep < k_max_sweeps; ++sweep)
                {
                    bool rotated = false;
                    for (std::size_t p = 0U; p < D; ++p)
                    {
                        for (std::size_t q = p + 1U; q < D; ++q)
                        {
                            double a_pp = 0.0;
                            double a_qq = 0.0;
                            double a_pq = 0.0;
                            for (std::size_t i = 0U; i < D; ++i)
                            {
                                const double ap = r_mat[i][p];
                                const double aq = r_mat[i][q];
                                a_pp += ap * ap;
                                a_qq += aq * aq;
                                a_pq += ap * aq;
                            }
                            if (std::abs(a_pq) <= (k_jacobi_eps * std::sqrt(a_pp)) * std::sqrt(a_qq))
                            {
                                continue;
                            }
                            rotated = true;
                            const double zeta = (a_qq - a_pp) / (2.0 * a_pq);
                            const double sign_z = (zeta >= 0.0) ? 1.0 : -1.0;
                            const double t = sign_z / (std::abs(zeta) + std::sqrt(1.0 + (zeta * zeta)));
                            const double c = 1.0 / std::sqrt(1.0 + (t * t));
                            const double s = c * t;

                            for (std::size_t i = 0U; i < D; ++i)
                            {
                                const double rp = r_mat[i][p];
                                const double rq = r_mat[i][q];
                                r_mat[i][p] = (c * rp) - (s * rq);
                                r_mat[i][q] = (s * rp) + (c * rq);

                                const double vp = v_mat[i][p];
                                const double vq = v_mat[i][q];
                                v_mat[i][p] = (c * vp) - (s * vq);
                                v_mat[i][q] = (s * vp) + (c * vq);
                            }
                        }
                    }
                    if (!rotated)
                    {
                        break;
                    }
                }

                std::array<double, D> col_norms{};
                std::array<std::size_t, D> order{};
                for (std::size_t j = 0U; j < D; ++j)
                {
                    double sum_sq = 0.0;
                    for (std::size_t i = 0U; i < D; ++i)
                    {
                        sum_sq += r_mat[i][j] * r_mat[i][j];
                    }
                    col_norms[j] = std::sqrt(sum_sq);
                    order[j] = j;
                }

                std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) noexcept {
                    return col_norms[a] > col_norms[b];
                });

                for (std::size_t r = 0U; r < D; ++r)
                {
                    const std::size_t col = order[r];
                    res.singular_values[r] = col_norms[col];
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        res.frame[r][d] = v_mat[d][col];
                    }
                }

                const double sigma0 = res.singular_values[0U];
                if (!(sigma0 > 0.0))
                {
                    res.rank = 0U;
                    return res;
                }
                std::size_t rank = 1U;
                const double cutoff = rank_tol * sigma0;
                for (std::size_t r = 1U; r < D; ++r)
                {
                    if (res.singular_values[r] > cutoff)
                    {
                        ++rank;
                    }
                    else
                    {
                        break;
                    }
                }
                res.rank = rank;
                return res;
            }
        }

    }  // namespace detail

    /// @brief Rank-adaptive scattered linear interpolator in `D` dimensions.
    /// @details Detects the effective affine subspace dimension `K in {0, ..., D}` via `R-SVD` (Householder QR +
    /// one-sided Jacobi SVD) and transparently projects coplanar (`K = 2`), collinear (`K = 1`), or coincident
    /// (`K = 0`) point sets onto their principal orthonormal basis while rejecting off-subspace queries outside
    /// `normal_tolerance()` (or extruding orthogonally when `normal_tolerance() == +infinity`).
    /// @tparam D Ambient spatial dimension (`D >= 0`).
    /// @tparam V Output value type (`double` or `std::array<double, M>`).
    template <std::size_t D, typename V = double>
        requires Value<V, double>
    class SubspaceLinearNDInterpolator :
        public InterpolatorBase<SubspaceLinearNDInterpolator<D, V>, std::array<double, D>, V>
    {
    public:
        static constexpr std::size_t kDimSlots = (D == 0U ? 1U : D);

        /// @brief Builds the rank-adaptive interpolant by copying `points` and `values`.
        [[nodiscard]] static std::expected<SubspaceLinearNDInterpolator, InterpolateError> create(
            std::span<const std::array<double, D>> points,
            std::span<const V> values,
            double rank_tolerance = detail::k_default_rank_tol
        )
        {
            return build(
                std::vector<std::array<double, D>>(points.begin(), points.end()),
                std::vector<V>(values.begin(), values.end()), false, rank_tolerance
            );
        }

        /// @brief Builds the rank-adaptive interpolant by taking ownership of `points` and `values`.
        [[nodiscard]] static std::expected<SubspaceLinearNDInterpolator, InterpolateError> from_owned(
            std::vector<std::array<double, D>> points,
            std::vector<V> values,
            double rank_tolerance = detail::k_default_rank_tol
        )
        {
            return build(std::move(points), std::move(values), false, rank_tolerance);
        }

        /// @brief Builds the rank-adaptive interpolant after rescaling each coordinate axis by `(x - mean) / range`.
        [[nodiscard]] static std::expected<SubspaceLinearNDInterpolator, InterpolateError> rescaled(
            std::span<const std::array<double, D>> points,
            std::span<const V> values,
            double rank_tolerance = detail::k_default_rank_tol
        )
        {
            return build(
                std::vector<std::array<double, D>>(points.begin(), points.end()),
                std::vector<V>(values.begin(), values.end()), true, rank_tolerance
            );
        }

        /// @brief Builds a rescaled rank-adaptive interpolant by taking ownership of `points` and `values`.
        [[nodiscard]] static std::expected<SubspaceLinearNDInterpolator, InterpolateError> rescaled_from_owned(
            std::vector<std::array<double, D>> points,
            std::vector<V> values,
            double rank_tolerance = detail::k_default_rank_tol
        )
        {
            return build(std::move(points), std::move(values), true, rank_tolerance);
        }

        /// @brief Returns a copy accepting queries within perpendicular distance `<= tolerance` of the affine subspace.
        /// @details Pass `+infinity` to extrude the subspace interpolant orthogonally across all of `R^D`.
        /// Negative values (including `-infinity`) and `NaN` return `ErrorCode::InvalidParameter`.
        [[nodiscard]] std::expected<SubspaceLinearNDInterpolator, InterpolateError> with_normal_tolerance(
            double tolerance
        ) const&
        {
            SubspaceLinearNDInterpolator copy(*this);
            if (auto ok = copy.apply_normal_tolerance(tolerance); !ok)
            {
                return std::unexpected(ok.error());
            }
            return copy;
        }

        /// @brief Updates perpendicular subspace tolerance on an rvalue `SubspaceLinearNDInterpolator`.
        [[nodiscard]] std::expected<SubspaceLinearNDInterpolator, InterpolateError> with_normal_tolerance(
            double tolerance
        ) &&
        {
            if (auto ok = apply_normal_tolerance(tolerance); !ok)
            {
                return std::unexpected(ok.error());
            }
            return std::move(*this);
        }

        /// @brief Returns a copy with in-subspace hull/endpoint tolerance scaled by `tolerance` (`> 0` and finite).
        [[nodiscard]] std::expected<SubspaceLinearNDInterpolator, InterpolateError> with_simplex_tolerance(
            double tolerance
        ) const&
        {
            SubspaceLinearNDInterpolator copy(*this);
            if (auto ok = copy.apply_simplex_tolerance(tolerance); !ok)
            {
                return std::unexpected(ok.error());
            }
            return copy;
        }

        /// @brief Updates in-subspace hull/endpoint tolerance on an rvalue `SubspaceLinearNDInterpolator`.
        [[nodiscard]] std::expected<SubspaceLinearNDInterpolator, InterpolateError> with_simplex_tolerance(
            double tolerance
        ) &&
        {
            if (auto ok = apply_simplex_tolerance(tolerance); !ok)
            {
                return std::unexpected(ok.error());
            }
            return std::move(*this);
        }

        /// @brief Returns the detected affine subspace dimension (`0 <= affine_dim() <= D`).
        [[nodiscard]] std::size_t affine_dim() const noexcept { return affine_dim_; }

        /// @brief Returns the perpendicular distance bound (in rescaled units when built with `rescaled`).
        [[nodiscard]] double normal_tolerance() const noexcept { return normal_tol_; }

        /// @brief Returns the active in-subspace simplex/endpoint tolerance multiplier (default 1.0).
        [[nodiscard]] double simplex_tolerance() const noexcept { return simplex_tol_; }

        /// @brief Returns the number of simplices (or 1D segments when `affine_dim() == 1`, `0` when `0`).
        [[nodiscard]] std::size_t simplex_count() const noexcept { return simplex_count_; }

        /// @brief Returns the number of input points passed to the constructor.
        [[nodiscard]] std::size_t size() const noexcept { return input_count_; }

        /// @brief Returns the number of input points (`interpx`-compatible alias for `size()`).
        [[nodiscard]] std::size_t len() const noexcept { return input_count_; }

        /// @brief Returns the subspace anchor point (centroid in working coordinates).
        [[nodiscard]] const std::array<double, kDimSlots>& origin() const noexcept { return origin_; }

        /// @brief Returns the `D x D` orthonormal frame: rows `[0..affine_dim)` span the subspace,
        /// rows `[affine_dim..D)` span the orthogonal normal complement.
        [[nodiscard]] const std::array<std::array<double, kDimSlots>, kDimSlots>& frame() const noexcept
        {
            return frame_;
        }

        /// @brief Evaluates the subspace-projected linear interpolant at `point` with zero heap allocations.
        [[nodiscard]] std::optional<V> eval(const std::array<double, D>& point) const noexcept
        {
            SubspaceHint unused_hint{};
            return eval_impl(point, unused_hint, false);
        }

        /// @brief Evaluates at `point` updating `hint` for spatially coherent queries with zero heap allocations.
        [[nodiscard]] std::optional<V> eval_hinted(
            const std::array<double, D>& point, SubspaceHint& hint
        ) const noexcept
        {
            return eval_impl(point, hint, true);
        }

    private:
        using ConstantBackend = detail::SubspaceConstantBackend<V>;
        using Line1DBackend = detail::SubspaceLine1DBackend<V>;
        using BackendVariant = typename detail::SubspaceVariantSelector<D, V>::type;

        [[nodiscard]] std::expected<void, InterpolateError> apply_normal_tolerance(double tolerance) noexcept
        {
            if (std::isnan(tolerance))
            {
                return std::unexpected(InterpolateError::invalid_parameter_non_finite("normal_tolerance"));
            }
            if (tolerance < 0.0)
            {
                return std::unexpected(InterpolateError::invalid_parameter_negative("normal_tolerance"));
            }
            normal_tol_ = tolerance;
            normal_unbounded_ = std::isinf(tolerance);
            if (normal_unbounded_)
            {
                normal_tol_working_sq_ = std::numeric_limits<double>::infinity();
            }
            else
            {
                const double w = use_exp_shift_ ? std::scalbn(tolerance, -exp_shift_) : tolerance;
                normal_tol_working_sq_ = w * w;
            }
            return {};
        }

        [[nodiscard]] std::expected<void, InterpolateError> apply_simplex_tolerance(double tolerance)
        {
            if (!std::isfinite(tolerance))
            {
                return std::unexpected(InterpolateError::invalid_parameter_non_finite("simplex_tolerance"));
            }
            if (tolerance <= 0.0)
            {
                return std::unexpected(InterpolateError::invalid_parameter_not_positive("simplex_tolerance"));
            }
            simplex_tol_ = tolerance;
            std::visit(
                [tolerance](auto& b)
            {
                using T = std::decay_t<decltype(b)>;
                if constexpr (std::is_same_v<T, ConstantBackend>)
                {
                    (void)tolerance;
                }
                else if constexpr (std::is_same_v<T, Line1DBackend>)
                {
                    b.edge_eps = detail::k_simplex_eps * tolerance * b.span;
                }
                else
                {
                    auto updated = std::move(b).with_simplex_tolerance(tolerance);
                    if (updated.has_value())
                    {
                        b = std::move(*updated);
                    }
                }
            }, backend_
            );
            return {};
        }

        [[nodiscard]] std::optional<V> eval_impl(
            const std::array<double, D>& point, SubspaceHint& hint, bool use_hint
        ) const noexcept
        {
            if (!detail::point_all_finite(point))
            {
                return std::nullopt;
            }
            if constexpr (D == 0U)
            {
                (void)hint;
                (void)use_hint;
                return std::get<ConstantBackend>(backend_).value;
            }
            else
            {
                if constexpr (D >= 2U)
                {
                    if (direct_full_dim_)
                    {
                        const auto& full = std::get<LinearNDInterpolator<D, V>>(backend_);
                        if (use_hint)
                        {
                            return detail::eval_nd_with_optional_hint(full, point, hint.simplex);
                        }
                        return full.eval(point);
                    }
                }

                const std::array<double, D> x = scaling_.has_value() ? scaling_->apply(point) : point;
                if (scaling_.has_value() && !detail::point_all_finite(x))
                {
                    return std::nullopt;
                }

                std::array<double, D> shifted{};
                bool shifted_finite = true;
                for (std::size_t d = 0U; d < D; ++d)
                {
                    const double s = detail::shifted_diff(x[d], origin_[d], exp_shift_, use_exp_shift_);
                    shifted[d] = s;
                    shifted_finite = shifted_finite && std::isfinite(s);
                }

                // Fallback vector `dx = (x - origin_) * 2^(-dx_exp)` used only when `shifted` overflows `DBL_MAX`
                // (e.g. a sub-scale `1e-180` subspace extruded to `z = 1e150`, or `z = +1e308` extruded to `-1e308`),
                // projecting onto `frame_` BEFORE scaling by `2^(-exp_shift_)` to prevent `0.0 * (+inf) = NaN`.
                std::array<double, D> dx{};
                int dx_exp = 0;
                if (!shifted_finite)
                {
                    bool raw_dx_finite = true;
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        dx[d] = x[d] - origin_[d];
                        raw_dx_finite = raw_dx_finite && std::isfinite(dx[d]);
                    }
                    if (!raw_dx_finite)
                    {
                        dx_exp = 1;
                        for (std::size_t d = 0U; d < D; ++d)
                        {
                            dx[d] = (0.5 * x[d]) - (0.5 * origin_[d]);
                            if (!std::isfinite(dx[d]))
                            {
                                return std::nullopt;
                            }
                        }
                    }
                }

                if (affine_dim_ < D && !normal_unbounded_)
                {
                    if (shifted_finite)
                    {
                        double normal_d2 = 0.0;
                        std::array<double, kDimSlots> normal_comp{};
                        for (std::size_t r = affine_dim_; r < D; ++r)
                        {
                            double dot = 0.0;
                            for (std::size_t d = 0U; d < D; ++d)
                            {
                                dot += frame_[r][d] * shifted[d];
                            }
                            normal_comp[r] = dot;
                            normal_d2 += dot * dot;
                        }
                        if (std::isfinite(normal_d2) && std::isfinite(normal_tol_working_sq_)
                            && normal_tol_working_sq_ >= std::numeric_limits<double>::min())
                        {
                            if (!(normal_d2 <= normal_tol_working_sq_))
                            {
                                return std::nullopt;
                            }
                        }
                        else
                        {
                            double max_c = 0.0;
                            for (std::size_t r = affine_dim_; r < D; ++r)
                            {
                                const double c = std::abs(normal_comp[r]);
                                if (!std::isfinite(c))
                                {
                                    return std::nullopt;
                                }
                                max_c = std::max(max_c, c);
                            }
                            double normal_dist = 0.0;
                            if (max_c > 0.0)
                            {
                                const int c_exp = std::ilogb(max_c);
                                double s2 = 0.0;
                                for (std::size_t r = affine_dim_; r < D; ++r)
                                {
                                    const double sc = std::scalbn(normal_comp[r], -c_exp);
                                    s2 += sc * sc;
                                }
                                const int out_exp = use_exp_shift_ ? (c_exp + exp_shift_) : c_exp;
                                normal_dist = std::scalbn(std::sqrt(s2), out_exp);
                            }
                            if (!(normal_dist <= normal_tol_))
                            {
                                return std::nullopt;
                            }
                        }
                    }
                    else
                    {
                        double max_c = 0.0;
                        std::array<double, kDimSlots> normal_comp{};
                        for (std::size_t r = affine_dim_; r < D; ++r)
                        {
                            double dot = 0.0;
                            for (std::size_t d = 0U; d < D; ++d)
                            {
                                dot += frame_[r][d] * dx[d];
                            }
                            const double c = std::abs(dot);
                            if (!std::isfinite(c))
                            {
                                return std::nullopt;
                            }
                            normal_comp[r] = dot;
                            max_c = std::max(max_c, c);
                        }
                        double normal_dist = 0.0;
                        if (max_c > 0.0)
                        {
                            const int c_exp = std::ilogb(max_c);
                            double s2 = 0.0;
                            for (std::size_t r = affine_dim_; r < D; ++r)
                            {
                                const double sc = std::scalbn(normal_comp[r], -c_exp);
                                s2 += sc * sc;
                            }
                            normal_dist = std::scalbn(std::sqrt(s2), c_exp + dx_exp);
                        }
                        if (!(normal_dist <= normal_tol_))
                        {
                            return std::nullopt;
                        }
                    }
                }

                const auto project_axis = [&](std::size_t r) noexcept -> double
                {
                    if (shifted_finite)
                    {
                        double dot = 0.0;
                        for (std::size_t d = 0U; d < D; ++d)
                        {
                            dot += frame_[r][d] * shifted[d];
                        }
                        return dot;
                    }
                    double dot = 0.0;
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        dot += frame_[r][d] * dx[d];
                    }
                    const int tang_shift = use_exp_shift_ ? (dx_exp - exp_shift_) : dx_exp;
                    return std::scalbn(dot, tang_shift);
                };

                return std::visit(
                    [&](const auto& b) noexcept -> std::optional<V>
                {
                    using T = std::decay_t<decltype(b)>;
                    if constexpr (std::is_same_v<T, ConstantBackend>)
                    {
                        return b.value;
                    }
                    else if constexpr (std::is_same_v<T, Line1DBackend>)
                    {
                        double u = project_axis(0U);
                        if (u >= b.u_min - b.edge_eps && u < b.u_min)
                        {
                            u = b.u_min;
                        }
                        else if (u <= b.u_max + b.edge_eps && u > b.u_max)
                        {
                            u = b.u_max;
                        }
                        if (use_hint)
                        {
                            Hint h1d{hint.interval};
                            const auto out = b.interp.eval_hinted(u, h1d);
                            hint.interval = h1d.interval;
                            return out;
                        }
                        return b.interp.eval(u);
                    }
                    else
                    {
                        using PointK = typename T::Point;
                        constexpr std::size_t K = std::tuple_size_v<PointK>;
                        PointK uk{};
                        for (std::size_t r = 0U; r < K; ++r)
                        {
                            uk[r] = project_axis(r);
                        }
                        if (use_hint)
                        {
                            return detail::eval_nd_with_optional_hint(b, uk, hint.simplex);
                        }
                        return b.eval(uk);
                    }
                }, backend_
                );
            }
        }

        template <std::size_t K>
        [[nodiscard]] static std::optional<BackendVariant> try_build_projected_nd(
            const std::vector<std::array<double, D>>& working_pts,
            const std::vector<V>& values,
            const detail::OrthonormalFrameResult<D>& subspace
        )
        {
            const std::size_t n = working_pts.size();
            std::vector<std::array<double, K>> proj(n);
            for (std::size_t i = 0U; i < n; ++i)
            {
                std::array<double, D> shifted{};
                for (std::size_t d = 0U; d < D; ++d)
                {
                    shifted[d] = detail::shifted_diff(
                        working_pts[i][d], subspace.origin[d], subspace.exp_shift, subspace.use_exp_shift
                    );
                }
                for (std::size_t r = 0U; r < K; ++r)
                {
                    double dot = 0.0;
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        dot += subspace.frame[r][d] * shifted[d];
                    }
                    proj[i][r] = dot;
                }
            }
            auto nd = LinearNDInterpolator<K, V>::from_owned(std::move(proj), values);
            if (!nd.has_value())
            {
                return std::nullopt;
            }
            return BackendVariant{std::move(*nd)};
        }

        template <std::size_t K>
        [[nodiscard]] static std::optional<std::pair<BackendVariant, std::size_t>> dispatch_build_nd(
            std::size_t target_k,
            const std::vector<std::array<double, D>>& working_pts,
            const std::vector<V>& values,
            const detail::OrthonormalFrameResult<D>& subspace
        )
        {
            if constexpr (K >= 2U)
            {
                if (target_k == K)
                {
                    if (auto built = try_build_projected_nd<K>(working_pts, values, subspace); built.has_value())
                    {
                        const auto& nd = std::get<LinearNDInterpolator<K, V>>(*built);
                        const std::size_t sc = nd.simplex_count();
                        return std::pair<BackendVariant, std::size_t>{std::move(*built), sc};
                    }
                    return dispatch_build_nd<K - 1U>(K - 1U, working_pts, values, subspace);
                }
                return dispatch_build_nd<K - 1U>(target_k, working_pts, values, subspace);
            }
            else
            {
                (void)target_k;
                (void)working_pts;
                (void)values;
                (void)subspace;
                return std::nullopt;
            }
        }

        [[nodiscard]] static std::optional<std::pair<Line1DBackend, std::size_t>> try_build_line_1d(
            const std::vector<std::array<double, D>>& working_pts,
            const std::vector<V>& values,
            const detail::OrthonormalFrameResult<D>& subspace
        )
        {
            if constexpr (D == 0U)
            {
                (void)working_pts;
                (void)values;
                (void)subspace;
                return std::nullopt;
            }
            else
            {
                const std::size_t n = working_pts.size();

                struct KnotEntry
                {
                    double u = 0.0;
                    std::size_t orig_idx = 0U;
                };

                std::vector<KnotEntry> knots(n);
                double u_lo = std::numeric_limits<double>::infinity();
                double u_hi = -std::numeric_limits<double>::infinity();
                for (std::size_t i = 0U; i < n; ++i)
                {
                    double u = 0.0;
                    for (std::size_t d = 0U; d < D; ++d)
                    {
                        const double s = detail::shifted_diff(
                            working_pts[i][d], subspace.origin[d], subspace.exp_shift, subspace.use_exp_shift
                        );
                        u += subspace.frame[0U][d] * s;
                    }
                    knots[i] = KnotEntry{u, i};
                    u_lo = std::min(u_lo, u);
                    u_hi = std::max(u_hi, u);
                }

                const double span = u_hi - u_lo;
                if (!(span > 0.0) || !std::isfinite(span))
                {
                    return std::nullopt;
                }

                std::sort(knots.begin(), knots.end(), [](const KnotEntry& a, const KnotEntry& b) noexcept {
                    return (a.u < b.u) || (a.u == b.u && a.orig_idx < b.orig_idx);
                });

                const double merge_tol = detail::k_line_merge_rel_tol * span;
                std::vector<double> u_unique;
                std::vector<V> y_unique;
                u_unique.reserve(n);
                y_unique.reserve(n);

                std::size_t group_start = 0U;
                while (group_start < n)
                {
                    const double base_u = knots[group_start].u;
                    std::size_t best_orig = knots[group_start].orig_idx;
                    double chosen_u = base_u;
                    std::size_t cur = group_start + 1U;
                    while (cur < n && (knots[cur].u - base_u) <= merge_tol)
                    {
                        if (knots[cur].orig_idx < best_orig)
                        {
                            best_orig = knots[cur].orig_idx;
                            chosen_u = knots[cur].u;
                        }
                        ++cur;
                    }
                    if (!u_unique.empty() && !(chosen_u > u_unique.back()))
                    {
                        chosen_u = std::nextafter(u_unique.back(), std::numeric_limits<double>::infinity());
                    }
                    u_unique.push_back(chosen_u);
                    y_unique.push_back(values[best_orig]);
                    group_start = cur;
                }

                if (u_unique.size() < 2U)
                {
                    return std::nullopt;
                }

                auto lin1d = Linear1D<double, V>::create(u_unique, y_unique);
                if (!lin1d.has_value())
                {
                    return std::nullopt;
                }
                const double final_min = u_unique.front();
                const double final_max = u_unique.back();
                const double final_span = final_max - final_min;
                const std::size_t seg_count = u_unique.size() - 1U;
                Line1DBackend backend{
                    std::move(*lin1d).with_extrapolate(Extrapolate::Forbid),
                    final_min,
                    final_max,
                    final_span,
                    detail::k_simplex_eps * final_span,
                };
                return std::pair<Line1DBackend, std::size_t>{std::move(backend), seg_count};
            }
        }

        [[nodiscard]] static double compute_default_normal_tolerance(
            const std::vector<std::array<double, D>>& working_pts,
            const detail::OrthonormalFrameResult<D>& subspace,
            std::size_t final_rank
        ) noexcept
        {
            if constexpr (D == 0U)
            {
                (void)working_pts;
                (void)subspace;
                (void)final_rank;
                return 0.0;
            }
            else
            {
                if (final_rank >= D)
                {
                    return 0.0;
                }
                double max_pt_normal_sq = 0.0;
                for (const auto& pt : working_pts)
                {
                    double d2 = 0.0;
                    for (std::size_t r = final_rank; r < D; ++r)
                    {
                        double dot = 0.0;
                        for (std::size_t d = 0U; d < D; ++d)
                        {
                            const double s = detail::shifted_diff(
                                pt[d], subspace.origin[d], subspace.exp_shift, subspace.use_exp_shift
                            );
                            dot += subspace.frame[r][d] * s;
                        }
                        d2 += dot * dot;
                    }
                    max_pt_normal_sq = std::max(max_pt_normal_sq, d2);
                }
                const double max_pt_normal = subspace.use_exp_shift
                    ? std::scalbn(std::sqrt(max_pt_normal_sq), subspace.exp_shift)
                    : std::sqrt(max_pt_normal_sq);

                const double origin_jitter = detail::scaled_l2_norm_times<kDimSlots>(
                    subspace.origin, 100.0 * std::numeric_limits<double>::epsilon()
                );
                const double spread_band = (subspace.max_spread_scaled > 0.0)
                    ? std::scalbn(detail::k_default_normal_rel_tol * subspace.max_spread_scaled, subspace.exp_shift)
                    : 0.0;
                return std::max(2.0 * max_pt_normal, spread_band) + origin_jitter;
            }
        }

        [[nodiscard]] static std::expected<SubspaceLinearNDInterpolator, InterpolateError> build(
            std::vector<std::array<double, D>> points, std::vector<V> values, bool rescale, double rank_tolerance
        )
        {
            if (auto ok = detail::check_scattered_inputs<D, V>(points, values, 1U); !ok)
            {
                return std::unexpected(ok.error());
            }
            if (!std::isfinite(rank_tolerance))
            {
                return std::unexpected(InterpolateError::invalid_parameter_non_finite("rank_tolerance"));
            }
            if (rank_tolerance <= 0.0)
            {
                return std::unexpected(InterpolateError::invalid_parameter_not_positive("rank_tolerance"));
            }

            const std::size_t input_count = values.size();
            if constexpr (D == 0U)
            {
                SubspaceLinearNDInterpolator out(
                    BackendVariant{ConstantBackend{values[0U]}}, std::nullopt, {}, {}, 0U, 0U, input_count, 0, false,
                    false
                );
                (void)out.apply_normal_tolerance(0.0);
                return out;
            }
            else
            {
                std::optional<detail::Scaling<D>> scaling;
                if (rescale)
                {
                    auto sc = detail::Scaling<D>::of(points);
                    if (!sc)
                    {
                        return std::unexpected(sc.error());
                    }
                    scaling = *sc;
                    for (auto& pt : points)
                    {
                        pt = scaling->apply(pt);
                    }
                }

                const std::vector<std::uint32_t> first = detail::first_of_each<D>(points);
                std::vector<std::array<double, D>> unique_pts;
                unique_pts.reserve(first.size());
                for (const std::uint32_t idx : first)
                {
                    unique_pts.push_back(points[idx]);
                }

                const auto subspace = detail::extract_orthonormal_subspace<D>(unique_pts, rank_tolerance);
                std::size_t final_rank = subspace.rank;

                // Fast native path when points are full-dimensional (`K == D >= 2`) and well-scaled.
                if constexpr (D >= 2U)
                {
                    if (final_rank == D && !rescale && !subspace.use_exp_shift)
                    {
                        auto full = LinearNDInterpolator<D, V>::create(points, values);
                        if (full.has_value())
                        {
                            const std::size_t sc = full->simplex_count();
                            SubspaceLinearNDInterpolator out(
                                BackendVariant{std::move(*full)}, std::nullopt, subspace.origin, subspace.frame, D, sc,
                                input_count, 0, false, true
                            );
                            (void)out.apply_normal_tolerance(0.0);
                            return out;
                        }
                    }
                }

                if constexpr (D >= 2U)
                {
                    if (final_rank >= 2U)
                    {
                        if (auto nd_res = dispatch_build_nd<D>(final_rank, points, values, subspace);
                            nd_res.has_value())
                        {
                            const std::size_t built_rank = nd_res->first.index();
                            const double def_norm_tol = compute_default_normal_tolerance(points, subspace, built_rank);
                            SubspaceLinearNDInterpolator out(
                                std::move(nd_res->first), scaling, subspace.origin, subspace.frame, built_rank,
                                nd_res->second, input_count, subspace.exp_shift, subspace.use_exp_shift, false
                            );
                            (void)out.apply_normal_tolerance(def_norm_tol);
                            return out;
                        }
                        final_rank = 1U;
                    }
                }

                if (final_rank >= 1U)
                {
                    if (auto line_res = try_build_line_1d(points, values, subspace); line_res.has_value())
                    {
                        const double def_norm_tol = compute_default_normal_tolerance(points, subspace, 1U);
                        SubspaceLinearNDInterpolator out(
                            BackendVariant{std::move(line_res->first)}, scaling, subspace.origin, subspace.frame, 1U,
                            line_res->second, input_count, subspace.exp_shift, subspace.use_exp_shift, false
                        );
                        (void)out.apply_normal_tolerance(def_norm_tol);
                        return out;
                    }
                }

                const double def_norm_tol = compute_default_normal_tolerance(points, subspace, 0U);
                SubspaceLinearNDInterpolator out(
                    BackendVariant{ConstantBackend{values[first[0U]]}}, scaling, subspace.origin, subspace.frame, 0U,
                    0U, input_count, subspace.exp_shift, subspace.use_exp_shift, false
                );
                (void)out.apply_normal_tolerance(def_norm_tol);
                return out;
            }
        }

        SubspaceLinearNDInterpolator(
            BackendVariant backend,
            std::optional<detail::Scaling<D>> scaling,
            std::array<double, kDimSlots> origin,
            std::array<std::array<double, kDimSlots>, kDimSlots> frame,
            std::size_t affine_dim,
            std::size_t simplex_count,
            std::size_t input_count,
            int exp_shift,
            bool use_exp_shift,
            bool direct_full_dim
        ) noexcept :
            backend_(std::move(backend)),
            scaling_(scaling),
            origin_(origin),
            frame_(frame),
            affine_dim_(affine_dim),
            simplex_count_(simplex_count),
            input_count_(input_count),
            exp_shift_(exp_shift),
            use_exp_shift_(use_exp_shift),
            direct_full_dim_(direct_full_dim)
        {
        }

        BackendVariant backend_;
        std::optional<detail::Scaling<D>> scaling_;
        std::array<double, kDimSlots> origin_{};
        std::array<std::array<double, kDimSlots>, kDimSlots> frame_{};
        std::size_t affine_dim_ = D;
        std::size_t simplex_count_ = 0U;
        std::size_t input_count_ = 0U;
        int exp_shift_ = 0;
        bool use_exp_shift_ = false;
        bool direct_full_dim_ = false;
        bool normal_unbounded_ = false;
        double normal_tol_ = 0.0;
        double normal_tol_working_sq_ = 0.0;
        double simplex_tol_ = 1.0;
    };

}  // namespace cxxinterp
