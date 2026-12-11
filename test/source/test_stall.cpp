#include <doctest/doctest.h>

#include <algorithm>                 // for max
#include <cmath>                     // for abs
#include <complex>                   // for complex
#include <cstddef>                   // for size_t
#include <ginger/aberth.hpp>         // for aberth, horner_eval_c, initial_aberth
#include <ginger/aberth_atomic.hpp>  // for aberth_atomic
#include <ginger/aberth_mt.hpp>      // for aberth_mt
#include <ginger/config.hpp>         // for Options, residual_scale, stall_detector, stalled
#include <ginger/rootfinding.hpp>    // for horner, initial_guess, pbairstow_even
#include <random>                    // for mt19937, uniform_real_distribution
#include <utility>                   // for pair
#include <vector>                    // for vector

/**
 * @file test_stall.cpp
 * @brief Tests for the stall guard shared by the iterative solvers.
 *
 * The guard mirrors `ellalgo`'s `stalled`/`Options::stall_guard`: when the
 * iteration residual stops decreasing beyond floating-point resolution, the loop
 * stops instead of burning every remaining iteration for no gain. Because
 * ginger-cpp reports convergence as a boolean (there is no `SolverStatus`), a
 * stalled stop returns `converged == false` with `niter < max_iters` -- the
 * counterpart of ellalgo's `SolverStatus::Stalled` being distinct from both
 * `Success` and `MaxIters`.
 *
 * Unlike the ellipsoid volume, the root-finder residual is not monotone (a
 * two-cycle can repeat a value once before improving again), so the guard needs
 * two consecutive eps-equal pairs before it gives up.
 */

namespace {
    using Complex = std::complex<double>;

    /// Degree-6 polynomials whose residuals floor out above `Options::tolerance`:
    /// the corrections stop changing, so the unguarded loops hit `max_iters`
    /// without improving anything.
    auto aberth_stall_poly() -> std::vector<double> {
        return {0.03183710955322283, 6.144387824178509,  -3.2086912088995945, -7.488296675657926,
                -8.177010317925799,  2.1750991086679576, 6.955724038822833};
    }

    auto bairstow_stall_poly() -> std::vector<double> {
        return {-0.2173918691630039, -9.045873749321583,  -5.261940253857345, 7.6656857364167585,
                5.704831698973425,   -3.9633382721794224, -8.97952173162988};
    }

    /// Largest residual |P(z)| at the roots, using the scaled coefficients.
    auto aberth_residual(const std::vector<double>& coeffs,
                         const std::vector<Complex>& zs) -> double {
        const auto scale = ginger::residual_scale(coeffs);
        auto scaled = coeffs;
        for (auto& c : scaled) {
            c /= scale;
        }
        auto worst = 0.0;
        for (const auto& z : zs) {
            worst = std::max(worst, std::abs(horner_eval_c(scaled, z)));
        }
        return worst;
    }

    /// Largest remainder from dividing the scaled polynomial by each factor.
    auto bairstow_residual(const std::vector<double>& coeffs,
                           const std::vector<Vec2>& vrs) -> double {
        const auto scale = ginger::residual_scale(coeffs);
        auto scaled = coeffs;
        for (auto& c : scaled) {
            c /= scale;
        }
        const auto degree = scaled.size() - 1;
        auto worst = 0.0;
        for (const auto& vr : vrs) {
            auto local = scaled;
            const auto vA = horner(local, degree, vr);
            worst = std::max({worst, std::abs(vA.x()), std::abs(vA.y())});
        }
        return worst;
    }
}  // namespace

TEST_CASE("stalled reports an indistinguishable residual") {
    CHECK_FALSE(ginger::stalled(1.0, std::nullopt));
    CHECK_FALSE(ginger::stalled(0.0, 1.0));
    CHECK(ginger::stalled(1.0, 1.0));
    CHECK(ginger::stalled(1.0, 1.0 + 1e-18));
    CHECK_FALSE(ginger::stalled(1.0, 1.5));
}

TEST_CASE("stall_detector requires two consecutive stalled pairs") {
    // A single eps-equal pair is not enough: the residual sequence is not
    // monotone (a two-cycle repeats a value once before improving again).
    auto detector = ginger::stall_detector{};
    CHECK_FALSE(detector.stalled(4.0));
    CHECK_FALSE(detector.stalled(2.0));
    CHECK_FALSE(detector.stalled(1.0));
    CHECK_FALSE(detector.stalled(1.0));
    CHECK(detector.stalled(1.0));
    // Improving again resets the guard.
    CHECK_FALSE(detector.stalled(0.5));
    CHECK_FALSE(detector.stalled(0.5));
    CHECK(detector.stalled(0.5));
}

TEST_CASE("aberth stall guard stops a non-convergent run early") {
    const auto coeffs = aberth_stall_poly();

    auto opts = ginger::Options();
    opts.max_iters = 400;
    auto zs_on = initial_aberth(coeffs);
    const auto [niter_on, converged_on] = aberth(coeffs, zs_on, opts);

    auto opts_off = opts;
    opts_off.stall_guard = false;
    auto zs_off = initial_aberth(coeffs);
    const auto [niter_off, converged_off] = aberth(coeffs, zs_off, opts_off);

    CHECK(niter_off == opts.max_iters);
    CHECK_FALSE(converged_off);
    CHECK(niter_on < niter_off);
    // Stalled before the tolerance was met: an early stop, not a success.
    CHECK_FALSE(converged_on);
    // The remaining iterations cannot refine the roots any further.
    CHECK(aberth_residual(coeffs, zs_on)
          == doctest::Approx(aberth_residual(coeffs, zs_off)).epsilon(1e-9));
}

TEST_CASE("aberth_mt stall guard stops a non-convergent run early") {
    const auto coeffs = aberth_stall_poly();

    auto opts = ginger::Options();
    opts.max_iters = 400;
    auto zs_on = initial_aberth(coeffs);
    const auto [niter_on, converged_on] = aberth_mt(coeffs, zs_on, opts);

    auto opts_off = opts;
    opts_off.stall_guard = false;
    auto zs_off = initial_aberth(coeffs);
    const auto [niter_off, converged_off] = aberth_mt(coeffs, zs_off, opts_off);

    CHECK(niter_off == opts.max_iters);
    CHECK_FALSE(converged_off);
    CHECK(niter_on < niter_off);
    CHECK_FALSE(converged_on);
    CHECK(aberth_residual(coeffs, zs_on)
          == doctest::Approx(aberth_residual(coeffs, zs_off)).epsilon(1e-9));
}

TEST_CASE("aberth_atomic stall guard stops a non-convergent run early") {
    // Degree 4 -> 4 roots, which is not above PARALLEL_THRESHOLD, so the atomic
    // policy runs as a single writer and the guard applies. The coefficients are
    // a fixed seed of std::mt19937 over [-10, 10).
    std::mt19937 rng(43);
    std::uniform_real_distribution<double> dist(-10.0, 10.0);
    auto coeffs = std::vector<double>{};
    for (auto i = 0; i != 5; ++i) {
        coeffs.push_back(dist(rng));
    }

    auto opts = ginger::Options();
    opts.max_iters = 400;
    auto zs_on = initial_aberth(coeffs);
    const auto [niter_on, converged_on] = aberth_atomic(coeffs, zs_on, opts);

    auto opts_off = opts;
    opts_off.stall_guard = false;
    auto zs_off = initial_aberth(coeffs);
    const auto [niter_off, converged_off] = aberth_atomic(coeffs, zs_off, opts_off);

    CHECK(niter_off == opts.max_iters);
    CHECK_FALSE(converged_off);
    CHECK(niter_on < niter_off);
    CHECK_FALSE(converged_on);
}

TEST_CASE("multi-threaded atomic policy skips the stall guard") {
    // With neighbours changing concurrently, a transitory plateau in one chunk is
    // not evidence of representable progress, so the guard is deliberately not
    // applied on the multi-threaded atomic path.
    const auto coeffs = aberth_stall_poly();

    auto opts = ginger::Options();
    opts.max_iters = 400;
    auto zs_on = initial_aberth(coeffs);
    const auto [niter_on, converged_on] = aberth_atomic(coeffs, zs_on, opts);

    auto opts_off = opts;
    opts_off.stall_guard = false;
    auto zs_off = initial_aberth(coeffs);
    const auto [niter_off, converged_off] = aberth_atomic(coeffs, zs_off, opts_off);

    CHECK(niter_on == opts.max_iters);
    CHECK(niter_off == opts.max_iters);
    CHECK_FALSE(converged_on);
    CHECK_FALSE(converged_off);
}

TEST_CASE("bairstow stall guard stops a non-convergent run early") {
    const auto coeffs = bairstow_stall_poly();

    auto opts = ginger::Options();
    opts.max_iters = 400;
    auto vrs_on = initial_guess(coeffs);
    const auto [niter_on, converged_on] = pbairstow_even(coeffs, vrs_on, opts);

    auto opts_off = opts;
    opts_off.stall_guard = false;
    auto vrs_off = initial_guess(coeffs);
    const auto [niter_off, converged_off] = pbairstow_even(coeffs, vrs_off, opts_off);

    CHECK(niter_off == opts.max_iters);
    CHECK_FALSE(converged_off);
    CHECK(niter_on < niter_off);
    CHECK_FALSE(converged_on);
    CHECK(bairstow_residual(coeffs, vrs_on)
          == doctest::Approx(bairstow_residual(coeffs, vrs_off)).epsilon(1e-9));
}

TEST_CASE("stall guard leaves convergent runs unchanged") {
    const auto coeffs = std::vector<double>{10.0, 34.0, 75.0, 94.0, 150.0, 94.0, 75.0, 34.0, 10.0};

    auto opts = ginger::Options();
    auto zs_on = initial_aberth(coeffs);
    const auto [niter_on, converged_on] = aberth(coeffs, zs_on, opts);

    auto opts_off = opts;
    opts_off.stall_guard = false;
    auto zs_off = initial_aberth(coeffs);
    const auto [niter_off, converged_off] = aberth(coeffs, zs_off, opts_off);

    CHECK(converged_on);
    CHECK(converged_off);
    CHECK(niter_on == niter_off);
}
