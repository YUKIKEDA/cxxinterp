// SPDX-License-Identifier: Apache-2.0
/// @file golden_test.cpp
/// @brief Verification against SciPy 1.18 and NumPy golden reference data from interpx.

#include "cxxinterp/cxxinterp.hpp"

#include <gtest/gtest.h>
#include <nlohmann/json.hpp>

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

namespace
{

    using json = nlohmann::json;
    using cxxinterp::Extrapolate;
    using cxxinterp::Linear1D;
    using cxxinterp::LinearNDInterpolator;
    using cxxinterp::Nearest1D;
    using cxxinterp::NearestKind;
    using cxxinterp::NearestNDInterpolator;
    using cxxinterp::PPoly;

    [[nodiscard]] json load_golden(const std::string& name)
    {
        const auto path = std::filesystem::path(CXXINTERP_GOLDEN_DIR) / (name + ".json");
        std::ifstream ifs(path);
        if (!ifs)
        {
            throw std::runtime_error("Failed to open golden file: " + path.string());
        }
        json j;
        ifs >> j;
        return j;
    }

    [[nodiscard]] double decode_real(const json& v)
    {
        if (v.is_number())
        {
            return v.get<double>();
        }
        const auto s = v.get<std::string>();
        if (s == "nan" || s == "NaN")
        {
            return std::numeric_limits<double>::quiet_NaN();
        }
        if (s == "inf" || s == "Infinity")
        {
            return std::numeric_limits<double>::infinity();
        }
        if (s == "-inf" || s == "-Infinity")
        {
            return -std::numeric_limits<double>::infinity();
        }
        throw std::runtime_error("Unknown real token: " + s);
    }

    [[nodiscard]] std::vector<double> decode_vec(const json& arr)
    {
        std::vector<double> out;
        out.reserve(arr.size());
        for (const auto& item : arr)
        {
            out.push_back(decode_real(item));
        }
        return out;
    }

    [[nodiscard]] std::vector<std::vector<double>> decode_rows(const json& arr)
    {
        std::vector<std::vector<double>> out;
        if (!arr.is_array() || arr.empty())
        {
            return out;
        }
        if (arr[0].is_array())
        {
            out.reserve(arr.size());
            for (const auto& row : arr)
            {
                out.push_back(decode_vec(row));
            }
        }
        else
        {
            for (const auto& item : arr)
            {
                out.push_back({decode_real(item)});
            }
        }
        return out;
    }

    void expect_close(double got, double want, double tol, const std::string& label)
    {
        if (std::isnan(want))
        {
            EXPECT_TRUE(std::isnan(got)) << label;
            return;
        }
        if (std::isinf(want))
        {
            EXPECT_EQ(got, want) << label;
            return;
        }
        const double bound = tol * (1.0 + std::abs(want));
        EXPECT_LE(std::abs(got - want), bound) << label << " got=" << got << " want=" << want;
    }

    TEST(GoldenTest, NumpyInterpMatchesLinear1D)
    {
        const json file = load_golden("oned");
        std::size_t count = 0U;
        for (const auto& c : file.at("cases"))
        {
            if (c.at("reference") != "numpy.interp")
            {
                continue;
            }
            const std::string name = c.at("name").get<std::string>();
            const auto x = decode_vec(c.at("x"));
            const auto y = decode_vec(c.at("y"));
            const auto queries = decode_vec(c.at("queries"));
            const auto expected = decode_vec(c.at("expected"));
            auto line_res = Linear1D<double>::create(x, y);
            ASSERT_TRUE(line_res.has_value()) << name;
            const auto& line = *line_res;

            const auto& opts = c.at("options");
            if (opts.contains("left") && opts.contains("right") && opts["left"].is_number()
                && opts["right"].is_number())
            {
                const double left = decode_real(opts["left"]);
                const double right = decode_real(opts["right"]);
                const auto forbid = line.with_extrapolate(Extrapolate::Forbid);
                for (std::size_t k = 0U; k < queries.size(); ++k)
                {
                    const double got = forbid.eval_or(queries[k], queries[k] < x.front() ? left : right);
                    expect_close(got, expected[k], 1.0e-14, name);
                }
            }
            else
            {
                std::vector<double> batch(queries.size());
                ASSERT_TRUE(line.eval_batch_into(queries, batch, std::numeric_limits<double>::quiet_NaN()).has_value());
                for (std::size_t k = 0U; k < queries.size(); ++k)
                {
                    const auto got = line.eval(queries[k]);
                    if (!got.has_value())
                    {
                        ADD_FAILURE() << name;
                        return;
                    }
                    expect_close(*got, expected[k], 1.0e-14, name);
                    EXPECT_EQ(std::bit_cast<std::uint64_t>(*got), std::bit_cast<std::uint64_t>(batch[k]));
                }
            }
            ++count;
        }
        EXPECT_EQ(count, 12U);
    }

    template <std::size_t M>
    void check_nearest1d_case(const json& c, NearestKind kind, const std::vector<Extrapolate>& modes)
    {
        const std::string name = c.at("name").get<std::string>();
        const auto x = decode_vec(c.at("x"));
        const auto y_rows = decode_rows(c.at("y"));
        const auto exp_rows = decode_rows(c.at("expected"));
        const auto queries = decode_vec(c.at("queries"));

        std::vector<std::array<double, M>> y(y_rows.size());
        std::vector<std::array<double, M>> expected(exp_rows.size());
        for (std::size_t i = 0U; i < y_rows.size(); ++i)
        {
            for (std::size_t col = 0U; col < M; ++col)
            {
                y[i][col] = y_rows[i][col];
            }
        }
        for (std::size_t i = 0U; i < exp_rows.size(); ++i)
        {
            for (std::size_t col = 0U; col < M; ++col)
            {
                expected[i][col] = exp_rows[i][col];
            }
        }

        for (Extrapolate mode : modes)
        {
            auto fn_res = Nearest1D<double, std::array<double, M>>::create(x, y, kind);
            ASSERT_TRUE(fn_res.has_value()) << name;
            const auto fn = std::move(*fn_res).with_extrapolate(mode);
            std::array<double, M> nan_fill{};
            nan_fill.fill(std::numeric_limits<double>::quiet_NaN());
            std::vector<std::array<double, M>> batch(queries.size());
            ASSERT_TRUE(fn.eval_batch_into(queries, batch, nan_fill).has_value());

            for (std::size_t k = 0U; k < queries.size(); ++k)
            {
                const auto got = fn.eval(queries[k]);
                if (!got.has_value())
                {
                    for (std::size_t col = 0U; col < M; ++col)
                    {
                        EXPECT_TRUE(std::isnan(expected[k][col])) << name;
                        EXPECT_TRUE(std::isnan(batch[k][col])) << name;
                    }
                }
                else
                {
                    for (std::size_t col = 0U; col < M; ++col)
                    {
                        EXPECT_EQ(
                            std::bit_cast<std::uint64_t>((*got)[col]), std::bit_cast<std::uint64_t>(expected[k][col])
                        ) << name;
                        EXPECT_EQ(
                            std::bit_cast<std::uint64_t>(batch[k][col]), std::bit_cast<std::uint64_t>(expected[k][col])
                        ) << name;
                    }
                }
            }
        }
    }

    TEST(GoldenTest, ScipyNearest1DMatchesBitForBit)
    {
        const json file = load_golden("oned");
        std::size_t count = 0U;
        for (const auto& c : file.at("cases"))
        {
            const auto& opts = c.at("options");
            if (!opts.contains("kind") || !opts["kind"].is_string())
            {
                continue;
            }
            const std::string kind_str = opts["kind"].get<std::string>();
            NearestKind kind = NearestKind::Nearest;
            if (kind_str == "nearest")
            {
                kind = NearestKind::Nearest;
            }
            else if (kind_str == "nearest-up")
            {
                kind = NearestKind::NearestUp;
            }
            else if (kind_str == "previous")
            {
                kind = NearestKind::Previous;
            }
            else if (kind_str == "next")
            {
                kind = NearestKind::Next;
            }
            else
            {
                continue;
            }

            const bool extrapolates = opts.contains("fill_value") && opts["fill_value"] == "extrapolate";
            const std::vector<Extrapolate> modes = extrapolates
                ? std::vector<Extrapolate>{Extrapolate::Clamp, Extrapolate::Extend}
                : std::vector<Extrapolate>{Extrapolate::Forbid};
            const std::size_t cols = decode_rows(c.at("y")).front().size();
            if (cols == 1U)
            {
                check_nearest1d_case<1U>(c, kind, modes);
            }
            else
            {
                ASSERT_EQ(cols, 2U);
                check_nearest1d_case<2U>(c, kind, modes);
            }
            ++count;
        }
        EXPECT_EQ(count, 20U);
    }

    template <std::size_t D> void check_linear_nd_case(const json& c)
    {
        const std::string name = c.at("name").get<std::string>();
        const auto pts_rows = decode_rows(c.at("points"));
        const auto qry_rows = decode_rows(c.at("queries"));
        const auto vals = decode_vec(c.at("values"));
        const auto expected = decode_vec(c.at("expected"));

        std::vector<std::array<double, D>> pts(pts_rows.size());
        std::vector<std::array<double, D>> qrys(qry_rows.size());
        for (std::size_t i = 0U; i < pts_rows.size(); ++i)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                pts[i][d] = pts_rows[i][d];
            }
        }
        for (std::size_t i = 0U; i < qry_rows.size(); ++i)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                qrys[i][d] = qry_rows[i][d];
            }
        }

        const auto& opts = c.at("options");
        const bool rescale = opts.contains("rescale") && opts["rescale"].is_boolean() && opts["rescale"].get<bool>();
        auto lin_res =
            rescale ? LinearNDInterpolator<D>::rescaled(pts, vals) : LinearNDInterpolator<D>::create(pts, vals);
        ASSERT_TRUE(lin_res.has_value()) << name;
        auto lin = std::move(*lin_res);
        if (opts.contains("simplex_tolerance") && opts["simplex_tolerance"].is_number())
        {
            auto tol_res = std::move(lin).with_simplex_tolerance(opts["simplex_tolerance"].get<double>());
            ASSERT_TRUE(tol_res.has_value()) << name;
            lin = std::move(*tol_res);
        }

        double max_val = 0.0;
        for (double v : vals)
        {
            max_val = std::max(max_val, std::abs(v));
        }
        const double scale = std::max(1.0, max_val);

        std::vector<double> batch(qrys.size());
        ASSERT_TRUE(lin.eval_batch_into(qrys, batch, std::numeric_limits<double>::quiet_NaN()).has_value());

        for (std::size_t k = 0U; k < qrys.size(); ++k)
        {
            const auto got = lin.eval(qrys[k]);
            if (std::isnan(expected[k]))
            {
                EXPECT_FALSE(got.has_value()) << name << " q=" << k;
                EXPECT_TRUE(std::isnan(batch[k])) << name << " q=" << k;
            }
            else
            {
                if (!got.has_value())
                {
                    ADD_FAILURE() << name << " q=" << k;
                    return;
                }
                EXPECT_LE(std::abs(*got - expected[k]) / scale, 1.0e-13)
                    << name << " q=" << k << " got=" << *got << " want=" << expected[k];
                EXPECT_EQ(std::bit_cast<std::uint64_t>(*got), std::bit_cast<std::uint64_t>(batch[k]));
            }
        }
    }

    template <std::size_t D> void check_nearest_nd_case(const json& c)
    {
        const std::string name = c.at("name").get<std::string>();
        const auto pts_rows = decode_rows(c.at("points"));
        const auto qry_rows = decode_rows(c.at("queries"));
        const auto vals = decode_vec(c.at("values"));
        const auto expected = decode_vec(c.at("expected"));
        std::vector<bool> tied(qry_rows.size(), false);
        if (c.contains("tied") && c["tied"].is_array())
        {
            for (std::size_t k = 0U; k < std::min(tied.size(), c["tied"].size()); ++k)
            {
                tied[k] = c["tied"][k].get<bool>();
            }
        }

        std::vector<std::array<double, D>> pts(pts_rows.size());
        std::vector<std::array<double, D>> qrys(qry_rows.size());
        for (std::size_t i = 0U; i < pts_rows.size(); ++i)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                pts[i][d] = pts_rows[i][d];
            }
        }
        for (std::size_t i = 0U; i < qry_rows.size(); ++i)
        {
            for (std::size_t d = 0U; d < D; ++d)
            {
                qrys[i][d] = qry_rows[i][d];
            }
        }

        const auto& opts = c.at("options");
        const bool rescale = opts.contains("rescale") && opts["rescale"].is_boolean() && opts["rescale"].get<bool>();
        auto nn_res =
            rescale ? NearestNDInterpolator<D>::rescaled(pts, vals) : NearestNDInterpolator<D>::create(pts, vals);
        ASSERT_TRUE(nn_res.has_value()) << name;
        auto nn = std::move(*nn_res);
        if (opts.contains("distance_upper_bound") && opts["distance_upper_bound"].is_number())
        {
            nn = std::move(nn).with_distance_bound(opts["distance_upper_bound"].get<double>());
        }

        std::vector<double> batch(qrys.size());
        ASSERT_TRUE(nn.eval_batch_into(qrys, batch, std::numeric_limits<double>::quiet_NaN()).has_value());

        for (std::size_t k = 0U; k < qrys.size(); ++k)
        {
            const auto got = nn.eval(qrys[k]);
            if (std::isnan(expected[k]))
            {
                EXPECT_FALSE(got.has_value()) << name << " q=" << k;
                EXPECT_TRUE(std::isnan(batch[k])) << name << " q=" << k;
            }
            else if (!tied[k])
            {
                if (!got.has_value())
                {
                    ADD_FAILURE() << name << " q=" << k;
                    return;
                }
                EXPECT_EQ(std::bit_cast<std::uint64_t>(*got), std::bit_cast<std::uint64_t>(expected[k]))
                    << name << " q=" << k;
                EXPECT_EQ(std::bit_cast<std::uint64_t>(*got), std::bit_cast<std::uint64_t>(batch[k]));
            }
            else
            {
                if (!got.has_value())
                {
                    ADD_FAILURE() << name << " q=" << k;
                    return;
                }
                EXPECT_EQ(std::bit_cast<std::uint64_t>(*got), std::bit_cast<std::uint64_t>(batch[k]));
            }
        }
    }

    TEST(GoldenTest, ScipyScatteredLinearAndNearestNDMatchGoldens)
    {
        const json file = load_golden("scattered");
        std::size_t linear_count = 0U;
        std::size_t nearest_count = 0U;
        for (const auto& c : file.at("cases"))
        {
            const std::string name = c.at("name").get<std::string>();
            const std::size_t dim = c.at("points").at(0).size();
            if (name.starts_with("linear/"))
            {
                if (dim == 2U)
                {
                    check_linear_nd_case<2U>(c);
                }
                else if (dim == 3U)
                {
                    check_linear_nd_case<3U>(c);
                }
                else if (dim == 4U)
                {
                    check_linear_nd_case<4U>(c);
                }
                else
                {
                    FAIL() << "Unexpected dim " << dim << " in " << name;
                }
                ++linear_count;
            }
            else if (name.starts_with("nearest/"))
            {
                if (dim == 2U)
                {
                    check_nearest_nd_case<2U>(c);
                }
                else if (dim == 3U)
                {
                    check_nearest_nd_case<3U>(c);
                }
                else if (dim == 4U)
                {
                    check_nearest_nd_case<4U>(c);
                }
                else if (dim == 6U)
                {
                    check_nearest_nd_case<6U>(c);
                }
                else
                {
                    FAIL() << "Unexpected dim " << dim << " in " << name;
                }
                ++nearest_count;
            }
        }
        EXPECT_EQ(linear_count, 23U);
        EXPECT_EQ(nearest_count, 24U);
    }

    TEST(GoldenTest, ScipyPPolyCalculusMatchesGoldens)
    {
        const json file = load_golden("calculus");
        std::size_t count = 0U;
        for (const auto& c : file.at("cases"))
        {
            const std::string name = c.at("name").get<std::string>();
            const auto bp = decode_vec(c.at("breakpoints"));
            const auto raw_coeffs = decode_rows(c.at("coefficients"));
            const auto queries = decode_vec(c.at("queries"));
            const std::size_t order = raw_coeffs.size();
            ASSERT_GE(order, 1U) << name;
            const std::size_t intervals = bp.size() - 1U;
            std::vector<double> coeffs(intervals * order);
            for (std::size_t iv = 0U; iv < intervals; ++iv)
            {
                for (std::size_t p = 0U; p < order; ++p)
                {
                    coeffs[(iv * order) + p] = raw_coeffs[p][iv];
                }
            }

            Extrapolate mode = Extrapolate::Extend;
            const auto& extrap_val = c.at("options").at("extrapolate");
            if (extrap_val.is_string() && extrap_val.get<std::string>() == "periodic")
            {
                mode = Extrapolate::Periodic;
            }
            else if (extrap_val.is_boolean() && !extrap_val.get<bool>())
            {
                mode = Extrapolate::Forbid;
            }

            auto poly_res = PPoly<double>::create(bp, coeffs, order - 1U);
            ASSERT_TRUE(poly_res.has_value()) << name;
            const auto poly = std::move(*poly_res).with_extrapolate(mode);

            for (const auto& deriv : c.at("derivatives"))
            {
                const auto nu = deriv.at("nu").get<std::size_t>();
                const auto expected = decode_vec(deriv.at("values"));
                auto dpoly = poly.derivative(nu);
                ASSERT_TRUE(dpoly.has_value()) << name << " nu=" << nu;
                for (std::size_t k = 0U; k < queries.size(); ++k)
                {
                    const auto direct = poly.eval_derivative(queries[k], nu);
                    const auto via_obj = dpoly->eval(queries[k]);
                    ASSERT_TRUE(direct.has_value() && via_obj.has_value()) << name << " nu=" << nu;
                    expect_close(*direct, expected[k], 1.0e-11, name);
                    expect_close(*via_obj, expected[k], 1.0e-11, name);
                }
            }

            if (c.contains("antiderivatives"))
            {
                for (const auto& anti : c.at("antiderivatives"))
                {
                    const auto nu = anti.at("nu").get<std::size_t>();
                    const auto expected = decode_vec(anti.at("values"));
                    auto apoly = poly.antiderivative(nu);
                    ASSERT_TRUE(apoly.has_value()) << name << " anti nu=" << nu;
                    for (std::size_t k = 0U; k < queries.size(); ++k)
                    {
                        const auto got = apoly->eval(queries[k]);
                        ASSERT_TRUE(got.has_value()) << name << " anti nu=" << nu;
                        expect_close(*got, expected[k], 1.0e-11, name);
                    }
                }
            }
            else
            {
                auto apoly = poly.antiderivative(1U);
                ASSERT_TRUE(apoly.has_value()) << name;
                EXPECT_EQ(apoly->extrapolate(), Extrapolate::Forbid) << name;
            }

            for (const auto& integ : c.at("integrals"))
            {
                const double a = decode_real(integ.at(0));
                const double b = decode_real(integ.at(1));
                const double want = decode_real(integ.at(2));
                const auto got = poly.integrate(a, b);
                ASSERT_TRUE(got.has_value()) << name;
                expect_close(*got, want, 1.0e-11, name);
            }
            ++count;
        }
        EXPECT_EQ(count, 4U);
    }

}  // namespace
