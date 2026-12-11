/**
 * @file config.hpp
 * @brief Algorithm options (max iterations, tolerance)
 */

#pragma once

#include <algorithm>  // for max
#include <cmath>      // for abs
#include <cstddef>    // for size_t
#include <limits>     // for numeric_limits
#include <optional>   // for optional
#include <vector>     // for vector

/**
 * @brief Options for convergence-based algorithms
 *
 * Stores maximum iteration count, tolerance for global convergence,
 * per-root tolerance for convergence checks, and the stall-guard switch
 * used by Bairstow and Aberth root-finding methods.
 */
namespace ginger {

    class Options {
      public:
        unsigned int max_iters = 2000U;
        double tolerance = 1e-12;
        double tol_ind = 1e-15;
        /// @brief Stop early once the residual stops decreasing beyond float resolution.
        ///
        /// An absolute threshold on a residual that scales with the polynomial can be
        /// unreachable once the roots are as accurate as `double` allows; without this
        /// guard the loop then runs to `max_iters` for no gain. Mirroring
        /// `ellalgo`'s distinction between `SolverStatus::Stalled` and
        /// `SolverStatus::Success`, such a stop reports `converged == false` with
        /// `niter < max_iters`, so a stalled run is distinguishable from an
        /// iteration-cap run (`niter == max_iters`).
        ///
        /// The guard is applied by the sequential and Jacobi-MT policies, and by the
        /// atomic-decoupled policy when it runs single-threaded. It is skipped on the
        /// multi-threaded atomic path: with neighbours changing concurrently, a
        /// transitory plateau in one chunk is not evidence of representable progress.
        bool stall_guard = true;
    };

    /// @brief Number of roots above which the multi-threaded policies are used by default.
    inline constexpr std::size_t PARALLEL_THRESHOLD = 4;

    /// @brief Whether `num_roots` should use the multi-threaded execution policy.
    inline auto should_parallelize(std::size_t num_roots) -> bool {
        return num_roots > PARALLEL_THRESHOLD;
    }

    /**
     * @brief Whether the residual has stopped decreasing beyond float resolution.
     *
     * The residual used as the convergence measure shrinks geometrically until it
     * hits the floating-point floor set by the coefficient magnitudes and the
     * arithmetic itself. From then on consecutive iterates differ by at most a
     * relative machine epsilon, so further iterations cannot refine the roots and
     * the loop would burn every remaining iteration up to `Options::max_iters`.
     * This companion test to the absolute threshold detects that stagnation,
     * mirroring `ellalgo`'s stall guard.
     *
     * @param[in] tolerance Residual of the current iteration
     * @param[in] tolerance_prev Residual of the previous iteration, or `std::nullopt`
     *     on the first iteration
     * @return True when the residual is indistinguishable from its predecessor
     */
    inline auto stalled(double tolerance, std::optional<double> tolerance_prev) -> bool {
        if (!tolerance_prev.has_value() || tolerance <= 0.0) {
            return false;
        }
        return std::abs(*tolerance_prev - tolerance)
               <= std::numeric_limits<double>::epsilon() * tolerance;
    }

    /**
     * @brief Confirmed stall test for a residual sequence that is not monotone.
     *
     * `stalled()` alone suffices when the convergence measure decreases
     * monotonically, as the ellipsoid volume does in `ellalgo`. The root-finder
     * residual does not: a two-cycle can repeat a value for one iteration before
     * improving again, so an eps-equal pair is not yet evidence that no further
     * progress is representable. Passing the residual of every iteration through
     * this detector requires the stall test to hold on two consecutive iterations
     * before the loop gives up.
     */
    class stall_detector {
      public:
        /// @brief Record `tolerance` and report whether progress has stopped.
        /// @param[in] tolerance Residual of the current iteration
        /// @return True when the residual has failed to decrease for two consecutive
        ///     iterations
        auto stalled(double tolerance) -> bool {
            const auto confirmed = prev_.has_value() && ginger::stalled(tolerance, prev_)
                                   && ginger::stalled(*prev_, prev2_);
            prev2_ = prev_;
            prev_ = tolerance;
            return confirmed;
        }

      private:
        std::optional<double> prev_{};
        std::optional<double> prev2_{};
    };

    /**
     * @brief Normalisation factor making the convergence test scale-invariant.
     *
     * At a root, |P(z)| has a floating-point floor proportional to the
     * coefficient magnitudes. A fixed *absolute* tolerance is therefore
     * unreachable for badly scaled polynomials, and the solver burns every
     * iteration up to `max_iters` even though the roots are already accurate.
     * Dividing the coefficients by this factor (roots are invariant under the
     * scaling P -> P/s) makes `Options::tolerance` a relative measure.
     *
     * The factor is floored at 1.0 so the historical absolute test is never
     * made *stricter* for well-scaled polynomials.
     *
     * @param[in] coeffs Polynomial coefficients (highest degree first)
     * @return Scale factor, at least 1.0
     */
    inline auto residual_scale(const std::vector<double>& coeffs) -> double {
        auto scale = 1.0;
        for (const auto coeff : coeffs) {
            scale = std::max(scale, std::abs(coeff));
        }
        return scale;
    }

}  // namespace ginger
