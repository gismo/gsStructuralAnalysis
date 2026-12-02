/** @file gsALMSolver_test.cpp

    @brief Regression recordings of the four arc-length presets (load control,
    Riks, Crisfield, consistent Crisfield) on the two-dof von Mises truss of
    gsStage0Truss.h.

    * Reference gates: for each preset and each combination of AdaptiveLength
      and Quasi, the per-step (lambda, |U|, status, iterations) trajectory is
      compared with a recording stored in gsStage0TrussReferences.h. Steps
      whose iteration count is not robust against a change of the convergence
      tolerance are marked as boundary steps; their iteration count is not
      gated.
    * Negative controls: load control cannot pass the limit point; Riks,
      Crisfield and consistent Crisfield do.
    * State-space A/B check: the truss on a plain vector space and the same
      truss behind a space whose exported vector carries a state-dependent
      marker (steps, restart, solutionDifference, branch switch, serial
      gsAPALM) give bitwise equal results.
    * Singular points: with the legacy values of its four options the
      extended system reproduces a test-local block-elimination iteration
      bitwise; at the defaults it locates the limit point of the truss in
      three rows; the failure options and the divergence guard keep the
      documented state and status; the count of extended iterations is the
      number of rows executed.
    * Initial guess: a guess equal to the point or whose vector the state
      space cannot compare is skipped, a guess that is applied has the
      documented sign and size of effect, a failed load-control step drops
      its guess, a failed (or throwing) guided arc-length step leaves the
      step history of before the guess so that the next step equals that of
      an unguided twin, and serial gsAPALM compares the start of a branch with its
      previous point in the state space.
    * Branch switching on toy pitchfork and transcritical problems: the
      normal-form switch on both halves of the new branch, the fold
      classification and the off-branch point, and gsAPALM splitting a
      bifurcation into the halves of the new branch, including the legacy
      layout and the previous point of a new branch.

    Setting the environment variable GSSA_STAGE0_PRINT prints all reference
    arrays as C++ initialisers for gsStage0TrussReferences.h (through gsInfo)
    and skips the comparison with the stored arrays.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst
 **/

#include "gismo_unittest.h"

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <limits>
#include <algorithm>
#include <memory>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMLoadControl.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMRiks.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMCrisfield.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMConsistentCrisfield.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsAPALMData.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsAPALM.h>
#include "gsStage0Truss.h"
#include "gsStage0TrussReferences.h"

SUITE(gsALMSolver_test)
{
    using namespace gismo::stage0;

    namespace
    {
    /// A recorded step together with the apex deflection w = U[0] and the
    /// load factor the step aimed at (previous lambda plus the arc length;
    /// for load control the target of the load increment)
    struct T1Rec
    {
        T1Step step;
        real_t w;
        real_t target;
    };

    /// Truss, its operators and a solver of type S, configured with
    /// the options of one trajectory
    template<class S>
    struct T1Setup
    {
        typedef typename gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef typename gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;

        gsStage0Truss<real_t> truss;
        Jacobian_t            J;
        ALResidual_t          R;
        gsVector<real_t>      F;
        S                     solver;

        T1Setup(real_t ds, bool adaptive, bool quasi, real_t tolScale)
        : J(truss.jacobian()), R(truss.alResidual()), F(truss.force()), solver(J,R,F)
        {
            // setOptions() re-reads "Length", so all options are set at once
            gsOptionList opts = solver.options();
            opts.setReal("Length", ds);
            opts.setSwitch("AdaptiveLength", adaptive);
            opts.setInt("AdaptiveIterations", 4);
            opts.setSwitch("Quasi", quasi);
            opts.setReal("TolF", T1_tol*tolScale);
            opts.setReal("TolU", T1_tol*tolScale);
            solver.setOptions(opts);
            solver.initialize();
        }
    };

    /// Runs N steps (stopping after the first failed step) of a fresh solver
    template<class S>
    std::vector<T1Rec> t1Run(real_t ds, index_t N, bool adaptive, bool quasi, real_t tolScale = 1)
    {
        T1Setup<S> setup(ds, adaptive, quasi, tolScale);
        std::vector<T1Rec> rec;
        for (index_t k = 0; k < N; ++k)
        {
            const real_t target = setup.solver.solutionL() + setup.solver.getLength();
            const gsStatus st = setup.solver.step();
            T1Rec r;
            r.target          = target;
            r.step.L          = setup.solver.solutionL();
            r.step.normU      = setup.solver.solutionU().norm();
            r.step.status     = st;
            r.step.iterations = setup.solver.numIterations();
            r.step.boundary   = false;
            r.w               = setup.solver.solutionU()[0];
            rec.push_back(r);
            if (st != gsStatus::Success)
                break;
        }
        return rec;
    }

    /// Result of the three tolerance-perturbed runs of one trajectory
    struct T1Marked
    {
        std::vector<T1Rec> rec;   ///< the run at scale 1, boundary flags set
        T1Meta             meta;
        bool               targetPrefixEnd;   ///< the prefix was cut at the first load-control target near lambda_max
        bool               adaptivePrefixEnd; ///< the prefix was cut at the first boundary step (AdaptiveLength)
    };

    /// Runs a trajectory at the tolerance scales 0.7, 1 and 1.4. A step is a
    /// boundary step when its iteration count differs between the runs or the
    /// step is missing in one of them. The gated prefix ends at the first
    /// index where the runs disagree on status or on the existence of a step
    /// with AdaptiveLength at the first boundary step, and for load control at
    /// the first step whose target lies within 1e-2 of lambda_max. Iteration counts are gated only if at most 20 % of the gated steps are
    /// boundary steps.
    template<class S>
    T1Marked t1RunMarked(real_t ds, index_t N, bool adaptive, bool quasi, bool loadControl)
    {
        const std::vector<T1Rec> lo = t1Run<S>(ds, N, adaptive, quasi, 0.7);
        T1Marked m;
        m.adaptivePrefixEnd = false;
        m.targetPrefixEnd   = false;
        m.rec = t1Run<S>(ds, N, adaptive, quasi, 1.0);
        const std::vector<T1Rec> hi = t1Run<S>(ds, N, adaptive, quasi, 1.4);
        std::vector<T1Rec> & mid = m.rec;

        const size_t maxLen = std::max(lo.size(), std::max(mid.size(), hi.size()));
        size_t K = maxLen;
        for (size_t i = 0; i < maxLen; ++i)
        {
            const bool inLo = i < lo.size(), inMid = i < mid.size(), inHi = i < hi.size();
            if (!(inLo && inMid && inHi) || lo[i].step.status != mid[i].step.status
                || hi[i].step.status != mid[i].step.status)
            {
                K = i;
                break;
            }
        }
        for (size_t i = 0; i < mid.size(); ++i)
        {
            const bool inLo = i < lo.size(), inHi = i < hi.size();
            mid[i].step.boundary = !inLo || !inHi
                || lo[i].step.iterations != mid[i].step.iterations
                || hi[i].step.iterations != mid[i].step.iterations;
        }
        // With AdaptiveLength the iteration count sets the next arc length, so a
        // boundary step changes every later step: the gated prefix ends there.
        if (adaptive)
            for (size_t i = 0; i < K && i < mid.size(); ++i)
                if (mid[i].step.boundary)
                {
                    K = i;
                    m.adaptivePrefixEnd = true;
                    break;
                }
        // Whether a load-control step with a target close to lambda_max
        // converges, fails, or jumps to the far branch is decided by round-off.
        if (loadControl)
            for (size_t i = 0; i < K && i < mid.size(); ++i)
                if (math::abs(mid[i].target - gsStage0Truss<real_t>().lambdaMax()) <= 1e-2)
                {
                    K = i;
                    m.targetPrefixEnd = true;
                    break;
                }
        index_t b = 0;
        for (size_t i = 0; i < K && i < mid.size(); ++i)
            b += mid[i].step.boundary ? 1 : 0;
        m.meta.gated          = static_cast<index_t>(std::min(K, mid.size()));
        m.meta.fragile        = K < maxLen;
        m.meta.gateIterations = 5*b <= m.meta.gated;
        return m;
    }

    bool t1PrintMode() { return std::getenv("GSSA_STAGE0_PRINT") != nullptr; }

    const char * t1StatusName(const gsStatus s)
    {
        switch (s)
        {
        case gsStatus::Success:       return "gsStatus::Success";
        case gsStatus::NotConverged:  return "gsStatus::NotConverged";
        case gsStatus::AssemblyError: return "gsStatus::AssemblyError";
        case gsStatus::SolverError:   return "gsStatus::SolverError";
        case gsStatus::NotStarted:    return "gsStatus::NotStarted";
        default:                      return "gsStatus::OtherError";
        }
    }

    index_t t1CountBoundary(const std::vector<T1Rec> & rec, size_t n)
    {
        index_t b = 0;
        for (size_t i = 0; i < rec.size() && i < n; ++i)
            b += rec[i].step.boundary ? 1 : 0;
        return b;
    }

    /// True when a successful step beyond the limit point has a lower load
    /// factor than its predecessor
    bool t1PassedLimit(const std::vector<T1Rec> & rec, const real_t wLimit)
    {
        for (size_t i = 1; i < rec.size(); ++i)
            if (rec[i].step.status == gsStatus::Success && rec[i].w > wLimit
                && rec[i].step.L < rec[i-1].step.L)
                return true;
        return false;
    }

    /// Prints the recording and its gating data as ready-to-paste initialisers
    void t1Print(const std::string & name, const T1Params & p, const bool adaptive,
                 const bool quasi, const T1Marked & m)
    {
        const std::vector<T1Rec> & rec = m.rec;
        char buf[512];
        const index_t b = t1CountBoundary(rec, static_cast<size_t>(m.meta.gated));
        std::snprintf(buf, sizeof(buf), "// %s: ds=%g N=%d adaptive=%d quasi=%d boundary %d / %d steps, limit point passed %d, final status %s at lambda %.6g\n",
                      name.c_str(), double(p.ds), int(p.N), int(adaptive), int(quasi),
                      int(b), int(m.meta.gated), int(t1PassedLimit(rec, gsStage0Truss<real_t>().wLimit())),
                      rec.empty() ? "none" : t1StatusName(rec.back().step.status),
                      rec.empty() ? 0.0 : double(rec.back().step.L));
        gsInfo << buf;
        if (m.meta.fragile)
            gsInfo << "// " << name << ": fragile from step " << m.meta.gated << "\n";
        if (m.targetPrefixEnd)
            gsInfo << "// " << name << ": load-control prefix ends at step " << m.meta.gated << "\n";
        if (m.adaptivePrefixEnd)
            gsInfo << "// " << name << ": adaptive prefix ends at step " << m.meta.gated << "\n";
        if (!m.meta.gateIterations)
        {
            std::snprintf(buf, sizeof(buf), "// %s: iterations not gated: %d / %d boundary\n",
                          name.c_str(), int(b), int(m.meta.gated));
            gsInfo << buf;
        }
        gsInfo << "static const std::vector<T1Step> " << name << " = {\n";
        for (size_t i = 0; i < rec.size(); ++i)
        {
            const T1Step & s = rec[i].step;
            std::snprintf(buf, sizeof(buf), "    { %.17g, %.17g, %s, %d, %s },\n",
                          double(s.L), double(s.normU), t1StatusName(s.status),
                          int(s.iterations), s.boundary ? "true" : "false");
            gsInfo << buf;
        }
        gsInfo << "};\n";
        gsInfo << "static const T1Meta " << name << "_meta = { " << m.meta.gated << ", "
               << (m.meta.fragile ? "true" : "false") << ", "
               << (m.meta.gateIterations ? "true" : "false") << " };\n";
    }

    /// Checks the recording of one trajectory against the reference \a ref
    /// and its gating data \a meta. The problem is nondimensional
    /// (lambda_max = 1, h = 1), so the value tolerance 1e-8 is relative to
    /// max(|ref|, 1). Only the first meta.gated steps are compared; the length
    /// of the recording is compared unless the trajectory is fragile. In print
    /// mode the recording is printed instead of compared; the checks on the
    /// fresh recording (every gated load-control
    /// step target stays clear of lambda_max, the
    /// non-vacuity of iteration gating of the plain cells) always run.
    template<class S>
    void t1Gate(const std::string & name, const std::vector<T1Step> & ref, const T1Meta & meta,
                const T1Preset preset, const bool adaptive, const bool quasi)
    {
        const T1Params p = t1Params(preset, adaptive, quasi);
        const gsStage0Truss<real_t> truss;
        const bool print = t1PrintMode();
        const bool plain = !adaptive && !quasi;

        std::vector<T1Rec> rec;
        T1Meta fresh = { 0, false, false };
        if (print)
        {
            const T1Marked m = t1RunMarked<S>(p.ds, p.N, adaptive, quasi, preset == LoadControl);
            t1Print(name, p, adaptive, quasi, m);
            rec = m.rec;
            fresh = m.meta;
        }
        else
            rec = t1Run<S>(p.ds, p.N, adaptive, quasi);

        if (preset == LoadControl)
        {
            const size_t n = std::min(rec.size(), static_cast<size_t>(print ? fresh.gated : meta.gated));
            for (size_t i = 0; i < n; ++i)
                CHECK(math::abs(rec[i].target - truss.lambdaMax()) > 1e-2);
        }

        if (print)
        {
            if (plain)
                CHECK(fresh.gateIterations);
            return;
        }

        CHECK(!ref.empty());
        if (plain)
            CHECK(meta.gateIterations);
        {
            index_t b = 0;
            for (size_t i = 0; i < static_cast<size_t>(meta.gated) && i < ref.size(); ++i)
                b += ref[i].boundary ? 1 : 0;
            CHECK_EQUAL(meta.gateIterations, 5*b <= meta.gated);
            if (adaptive)
                CHECK_EQUAL(0, b);
        }
        CHECK(meta.gated <= static_cast<index_t>(ref.size()));
        if (meta.fragile)
            CHECK(rec.size() >= static_cast<size_t>(meta.gated));
        else
            CHECK_EQUAL(ref.size(), rec.size());

        for (size_t i = 0; i < static_cast<size_t>(meta.gated) && i < ref.size() && i < rec.size(); ++i)
        {
            CHECK(rec[i].step.status == ref[i].status);
            CHECK_CLOSE(ref[i].L,     rec[i].step.L,     1e-8*math::max(math::abs(ref[i].L), real_t(1)));
            CHECK_CLOSE(ref[i].normU, rec[i].step.normU, 1e-8*math::max(math::abs(ref[i].normU), real_t(1)));
            if (meta.gateIterations && !ref[i].boundary)
                CHECK_EQUAL(ref[i].iterations, rec[i].step.iterations);
        }
    }
    } // anonymous namespace

    /// The closed forms of gsStage0Truss agree with each other: the residual
    /// vanishes at path points U(w) for w in {0.1, w*, 0.8, 1.5}, the analytic
    /// tangent K matches a central difference of the residual, lambda_max =
    /// lambda(w*) and f'(w*) = 0. Every other T1 check builds on these.
    /// The reference is the analytic truss (gsStage0Truss.h). The tolerances are
    /// margins over round-off at the defaults, where all terms are O(1-10).
    /// 1e-12 on |R|: the residual is zero in exact arithmetic, only round-off
    /// (about 1e-15) remains. The finite-difference check uses step eps = 1e-6
    /// and tolerance 1e-6: f is a cubic, so the central-difference truncation
    /// error is eps^2 c, about 2.6e-12, and the cancellation error is about
    /// eps_mach |R| / eps, about 1e-10. 1e-14 on lambda_max - lambda(w*): two
    /// closed forms of the same number 1, a few ulp apart. 1e-12 on f'(w*):
    /// c(3w^2 - 6hw + 2h^2) cancels terms of size 2c (about 5) to zero, so
    /// round-off is about 1e-15. The load factor 0.3 in the finite-difference
    /// loop does not matter: R is affine in lambda and K does not depend on it.
    TEST(T1_truss_selfcheck)
    {
        const gsStage0Truss<real_t> truss;
        const real_t ws[4] = { 0.1, truss.wLimit(), 0.8, 1.5 };
        for (index_t i = 0; i < 4; ++i)
        {
            gsVector<real_t> R;
            CHECK(truss.residual(truss.pathPoint(ws[i]), truss.lambdaOf(ws[i]), R));
            CHECK(R.norm() <= 1e-12);
        }

        // Tangent against a central finite difference of the residual
        const real_t eps = 1e-6;
        for (index_t i = 0; i < 4; ++i)
        {
            const gsVector<real_t> U = truss.pathPoint(ws[i]);
            gsSparseMatrix<real_t> K;
            CHECK(truss.jacobianMatrix(U, K));
            for (index_t j = 0; j < 2; ++j)
            {
                gsVector<real_t> Up = U, Um = U, Rp, Rm;
                Up[j] += eps;
                Um[j] -= eps;
                truss.residual(Up, 0.3, Rp);
                truss.residual(Um, 0.3, Rm);
                const gsVector<real_t> fd = (Rp - Rm)/(2*eps);
                for (index_t r = 0; r < 2; ++r)
                    CHECK_CLOSE(K.coeff(r,j), fd[r], 1e-6);
            }
        }

        CHECK_CLOSE(truss.lambdaMax(), truss.lambdaOf(truss.wLimit()), 1e-14);
        CHECK_CLOSE(0.0, truss.dfint(truss.wLimit()), 1e-12);
    }

    /// The per-step trajectory (status, lambda, |U|, iterations) of the load
    /// control preset matches its recording for all four (AdaptiveLength,
    /// Quasi) combinations; see t1Gate. The reference is
    /// gsStage0TrussReferences.h, recorded 2026-10-03 with GSSA_STAGE0_PRINT at
    /// gsStructuralAnalysis b5ec853. The final rows of the A0_Q1 and A1_Q0
    /// recordings were re-recorded on 2026-10-05 under the MaxIter and
    /// ConstraintTol semantics, so those rows are self-referential.
    /// Tolerances: lambda and |U| to 1e-8 relative to max(|ref|, 1); the
    /// reason is the T1_tol documentation in gsStage0TrussReferences.h: a flipped
    /// iteration count moves a step by about one last Newton correction at
    /// TolF = TolU = 1e-10, which stays below 1e-8. Status is exact. Iterations
    /// are exact except on boundary steps, i.e. steps whose count differs
    /// between the runs at tolerance scales 0.7, 1 and 1.4 (see t1RunMarked).
    TEST(T1_LoadControl_reference)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        t1Gate<gsALMLoadControl<real_t> >("T1_LoadControl_A0_Q0", T1_LoadControl_A0_Q0, T1_LoadControl_A0_Q0_meta, LoadControl, false, false);
        t1Gate<gsALMLoadControl<real_t> >("T1_LoadControl_A0_Q1", T1_LoadControl_A0_Q1, T1_LoadControl_A0_Q1_meta, LoadControl, false, true);
        t1Gate<gsALMLoadControl<real_t> >("T1_LoadControl_A1_Q0", T1_LoadControl_A1_Q0, T1_LoadControl_A1_Q0_meta, LoadControl, true,  false);
        t1Gate<gsALMLoadControl<real_t> >("T1_LoadControl_A1_Q1", T1_LoadControl_A1_Q1, T1_LoadControl_A1_Q1_meta, LoadControl, true,  true);
    }

    /// The per-step trajectory (status, lambda, |U|, iterations) of the Riks
    /// preset matches its recording for all four (AdaptiveLength, Quasi)
    /// combinations; see t1Gate. The reference is gsStage0TrussReferences.h
    /// (block above T1_Riks_A0_Q0), recorded 2026-10-05 with GSSA_STAGE0_PRINT.
    /// Tolerances: lambda and |U| to 1e-8 relative to max(|ref|, 1),
    /// because a flipped iteration count moves a step by about one last Newton
    /// correction at TolF = TolU = 1e-10, below 1e-8 (T1_tol documentation in
    /// gsStage0TrussReferences.h). Status is exact; iterations are exact except
    /// on boundary steps (see t1RunMarked).
    TEST(T1_Riks_reference)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        t1Gate<gsALMRiks<real_t> >("T1_Riks_A0_Q0", T1_Riks_A0_Q0, T1_Riks_A0_Q0_meta, Riks, false, false);
        t1Gate<gsALMRiks<real_t> >("T1_Riks_A0_Q1", T1_Riks_A0_Q1, T1_Riks_A0_Q1_meta, Riks, false, true);
        t1Gate<gsALMRiks<real_t> >("T1_Riks_A1_Q0", T1_Riks_A1_Q0, T1_Riks_A1_Q0_meta, Riks, true,  false);
        t1Gate<gsALMRiks<real_t> >("T1_Riks_A1_Q1", T1_Riks_A1_Q1, T1_Riks_A1_Q1_meta, Riks, true,  true);
    }

    /// The per-step trajectory (status, lambda, |U|, iterations) of the
    /// Crisfield preset matches its recording for all four (AdaptiveLength,
    /// Quasi) combinations; see t1Gate. The reference is
    /// gsStage0TrussReferences.h, recorded 2026-10-03 with GSSA_STAGE0_PRINT at
    /// gsStructuralAnalysis b5ec853. Tolerances: lambda and |U| to 1e-8 relative
    /// to max(|ref|, 1), because a flipped iteration count moves a step by
    /// about one last Newton correction at TolF = TolU = 1e-10, below 1e-8
    /// (T1_tol documentation in gsStage0TrussReferences.h). Status is exact;
    /// iterations are exact except on boundary steps (see t1RunMarked).
    TEST(T1_Crisfield_reference)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        t1Gate<gsALMCrisfield<real_t> >("T1_Crisfield_A0_Q0", T1_Crisfield_A0_Q0, T1_Crisfield_A0_Q0_meta, Crisfield, false, false);
        t1Gate<gsALMCrisfield<real_t> >("T1_Crisfield_A0_Q1", T1_Crisfield_A0_Q1, T1_Crisfield_A0_Q1_meta, Crisfield, false, true);
        t1Gate<gsALMCrisfield<real_t> >("T1_Crisfield_A1_Q0", T1_Crisfield_A1_Q0, T1_Crisfield_A1_Q0_meta, Crisfield, true,  false);
        t1Gate<gsALMCrisfield<real_t> >("T1_Crisfield_A1_Q1", T1_Crisfield_A1_Q1, T1_Crisfield_A1_Q1_meta, Crisfield, true,  true);
    }

    /// The per-step trajectory (status, lambda, |U|, iterations) of the
    /// consistent Crisfield preset matches its recording for all four
    /// (AdaptiveLength, Quasi) combinations; see t1Gate. The reference is
    /// gsStage0TrussReferences.h (block above T1_ConsistentCrisfield_A0_Q0),
    /// recorded 2026-10-06 with GSSA_STAGE0_PRINT, with the automatic scaling
    /// phi frozen at its first-step value. Tolerances: lambda and |U| to 1e-8
    /// relative to max(|ref|, 1), because a flipped iteration count moves a step by
    /// about one last Newton correction at TolF = TolU = 1e-10, below 1e-8
    /// (T1_tol documentation in gsStage0TrussReferences.h). Status is exact;
    /// iterations are exact except on boundary steps (see t1RunMarked).
    TEST(T1_ConsistentCrisfield_reference)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        t1Gate<gsALMConsistentCrisfield<real_t> >("T1_ConsistentCrisfield_A0_Q0", T1_ConsistentCrisfield_A0_Q0, T1_ConsistentCrisfield_A0_Q0_meta, ConsistentCrisfield, false, false);
        t1Gate<gsALMConsistentCrisfield<real_t> >("T1_ConsistentCrisfield_A0_Q1", T1_ConsistentCrisfield_A0_Q1, T1_ConsistentCrisfield_A0_Q1_meta, ConsistentCrisfield, false, true);
        t1Gate<gsALMConsistentCrisfield<real_t> >("T1_ConsistentCrisfield_A1_Q0", T1_ConsistentCrisfield_A1_Q0, T1_ConsistentCrisfield_A1_Q0_meta, ConsistentCrisfield, true,  false);
        t1Gate<gsALMConsistentCrisfield<real_t> >("T1_ConsistentCrisfield_A1_Q1", T1_ConsistentCrisfield_A1_Q1, T1_ConsistentCrisfield_A1_Q1_meta, ConsistentCrisfield, true,  true);
    }

    namespace
    {
    /// Steps a fresh non-adaptive, non-quasi solver of type S through a
    /// trajectory and checks that every step is Success and lies on the
    /// analytic equilibrium path
    template<class S>
    std::vector<T1Rec> t1RunOnPath(const T1Preset preset, const bool requireAllSuccess)
    {
        const T1Params p = t1Params(preset, false, false);
        const gsStage0Truss<real_t> truss;
        std::vector<T1Rec> rec = t1Run<S>(p.ds, p.N, false, false);
        for (size_t i = 0; i < rec.size(); ++i)
        {
            if (requireAllSuccess)
                CHECK(rec[i].step.status == gsStatus::Success);
            if (rec[i].step.status == gsStatus::Success)
                CHECK(math::abs(rec[i].step.L - truss.lambdaOf(rec[i].w))
                      <= 3*T1_tol*math::max(real_t(1), math::abs(rec[i].step.L)));
        }
        return rec;
    }

    /// Load control: steps below lambda_max are on the path; the first step
    /// whose target exceeds lambda_max either fails and leaves the state
    /// unchanged, or jumps to the far stable branch
    template<class S>
    void t1LoadControlLimit()
    {
        const T1Params p = t1Params(LoadControl, false, false);
        const gsStage0Truss<real_t> truss;
        T1Setup<S> setup(p.ds, false, false, 1);

        real_t Lprev = 0, wprev = 0;
        bool crossed = false;
        for (index_t k = 0; k < p.N && !crossed; ++k)
        {
            const real_t target = (k + 1)*p.ds;
            const gsVector<real_t> Ubefore = setup.solver.solutionU();
            const real_t Lbefore = setup.solver.solutionL();
            const gsStatus st = setup.solver.step();
            if (target < truss.lambdaMax())
            {
                CHECK(st == gsStatus::Success);
                CHECK(math::abs(setup.solver.solutionL() - truss.lambdaOf(setup.solver.solutionU()[0]))
                      <= 3*T1_tol*math::max(real_t(1), math::abs(setup.solver.solutionL())));
                CHECK(setup.solver.solutionL() >= Lprev);
            }
            else
            {
                crossed = true;
                const real_t jump = setup.solver.solutionU()[0] - wprev;
                const bool failedUnchanged = st != gsStatus::Success
                    && setup.solver.solutionL() == Lbefore
                    && (setup.solver.solutionU() - Ubefore).norm() == 0;
                const bool jumped = st == gsStatus::Success && jump > 0.5;
                gsInfo << "T1 load control crossing step " << k << ": status "
                       << t1StatusName(st) << (failedUnchanged ? " (state unchanged)" : "")
                       << ", w jump " << jump << "\n";
                CHECK(failedUnchanged || jumped);
            }
            Lprev = setup.solver.solutionL();
            wprev = setup.solver.solutionU()[0];
        }
        CHECK(crossed);
    }
    } // anonymous namespace

    /// Negative control: load control cannot pass the limit point. Steps whose
    /// target is below lambda_max succeed on the path; the first target above
    /// lambda_max either fails and leaves the state unchanged, or converges
    /// onto the far stable branch (see t1LoadControlLimit). The reference is
    /// the analytic truss (lambda(w), lambda_max). On the path means
    /// |lambda - f(w)| <= 3 T1_tol max(1, |lambda|): a margin of 3 over the
    /// residual level TolF = T1_tol = 1e-10 at which the step was accepted
    /// (lambda - f(w) is the sum of the two residual components). The test
    /// jump > 0.5 on the apex deflection is a margin: the far stable branch
    /// returns to lambda_max at w = h(1 + 2/sqrt(3)), about 2.15, against
    /// w* of about 0.42, so a converged crossing step moves w by well over 0.5,
    /// while a step that stays on the near branch moves w by much less.
    TEST(T1_LoadControl_fails_at_limit_point)
    {
        t1LoadControlLimit<gsALMLoadControl<real_t> >();
    }

    namespace
    {
    /// Riks/Crisfield-type solvers pass the limit point: all steps succeed, lie
    /// on the path, reach lambda_max and later have a decreasing lambda
    template<class S>
    void t1PassesLimit(const T1Preset preset)
    {
        const gsStage0Truss<real_t> truss;
        const std::vector<T1Rec> rec = t1RunOnPath<S>(preset, true);
        real_t Lmax = 0;
        for (size_t i = 0; i < rec.size(); ++i)
            Lmax = math::max(Lmax, rec[i].step.L);
        CHECK(Lmax >= 0.98*truss.lambdaMax());
        CHECK(t1PassedLimit(rec, truss.wLimit()));
    }
    } // anonymous namespace

    /// The Riks preset passes the limit point: every step succeeds and lies on
    /// the path, lambda reaches 0.98 lambda_max, and a later step beyond w* has
    /// a lower lambda (see t1PassesLimit). The reference is the analytic truss.
    /// On-path tolerance 3 T1_tol max(1, |lambda|): a margin of 3 over the
    /// TolF = T1_tol = 1e-10 residual level the steps are accepted at. The
    /// factor 0.98 is a margin: at arc length 0.05 the recorded A0_Q0 run peaks
    /// at lambda = 0.9984 (gsStage0TrussReferences.h), against lambda_max = 1.
    TEST(T1_Riks_passes_limit_point)
    {
        t1PassesLimit<gsALMRiks<real_t> >(Riks);
    }

    /// The Crisfield preset passes the limit point: every step succeeds and
    /// lies on the path, lambda reaches 0.98 lambda_max, and a later step beyond
    /// w* has a lower lambda (see t1PassesLimit). The reference is the analytic
    /// truss. On-path tolerance 3 T1_tol max(1, |lambda|): a margin of 3 over
    /// the TolF = T1_tol = 1e-10 residual level the steps are accepted at. The
    /// factor 0.98 is a margin: at arc length 0.05 the recorded A0_Q0 run peaks
    /// at lambda = 0.9986 (gsStage0TrussReferences.h), against lambda_max = 1.
    TEST(T1_Crisfield_passes_limit_point)
    {
        t1PassesLimit<gsALMCrisfield<real_t> >(Crisfield);
    }

    namespace
    {
    /// Consistent Crisfield solver exposing its scaling factor phi
    class T1CCProbe : public gsALMConsistentCrisfield<real_t>
    {
    public:
        using gsALMConsistentCrisfield<real_t>::gsALMConsistentCrisfield;
        real_t phi() const { return this->m_cc->scaling(); }
    };

    /// Steps a fresh non-adaptive solver of type S with arc length ds for N
    /// steps; checks that every step is Success (when requested) and, for a
    /// non-quasi run, that every successful step lies on the analytic path
    template<class S>
    std::vector<T1Rec> t1RunOnPathAt(real_t ds, index_t N, bool quasi, bool requireAllSuccess)
    {
        const gsStage0Truss<real_t> truss;
        std::vector<T1Rec> rec = t1Run<S>(ds, N, false, quasi);
        for (size_t i = 0; i < rec.size(); ++i)
        {
            if (requireAllSuccess)
                CHECK(rec[i].step.status == gsStatus::Success);
            if (!quasi && rec[i].step.status == gsStatus::Success)
                CHECK(math::abs(rec[i].step.L - truss.lambdaOf(rec[i].w))
                      <= 3*T1_tol*math::max(real_t(1), math::abs(rec[i].step.L)));
        }
        return rec;
    }

    /// All N steps succeed, lambda_max is reached and the limit point is passed
    template<class S>
    void t1PassesLimitAt(real_t ds, index_t N, bool quasi)
    {
        const gsStage0Truss<real_t> truss;
        const std::vector<T1Rec> rec = t1RunOnPathAt<S>(ds, N, quasi, true);
        CHECK_EQUAL(size_t(N), rec.size());
        real_t Lmax = 0;
        for (size_t i = 0; i < rec.size(); ++i)
            Lmax = math::max(Lmax, rec[i].step.L);
        CHECK(Lmax >= 0.98*truss.lambdaMax());
        CHECK(t1PassedLimit(rec, truss.wLimit()));
    }
    } // anonymous namespace

    /// The consistent Crisfield preset passes the limit point: ds = 0.1 with
    /// full Newton and ds = 0.05 with Quasi, 40 steps each, all succeed (see
    /// t1PassesLimitAt). The on-path check applies to the full-Newton run only,
    /// as t1RunOnPathAt states. The reference is the analytic truss; the
    /// tolerances 3 T1_tol max(1, |lambda|) and 0.98 lambda_max are margins over
    /// the acceptance residual level TolF = T1_tol = 1e-10 and, as for the other
    /// arc-length presets, over the peak lambda of a run at arc length 0.05
    /// (the recorded A0_Q0 runs of Riks and Crisfield peak at 0.9984 and
    /// 0.9986, against lambda_max = 1).
    TEST(T1_ConsistentCrisfield_passes_limit_point)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        t1PassesLimitAt<gsALMConsistentCrisfield<real_t> >(0.1,  40, false);
        t1PassesLimitAt<gsALMConsistentCrisfield<real_t> >(0.05, 40, true);
    }

    namespace
    {
    /// Tangent ratio |u_t|/|F| with u_t = K(U)^{-1} F, from a dense solve
    real_t t1TangentPhi(const gsStage0Truss<real_t> & truss, const gsVector<real_t> & F, const gsVector<real_t> & U)
    {
        gsSparseMatrix<real_t> K;
        truss.jacobian()(U, K);
        const gsMatrix<real_t> Kd = K.toDense();
        const gsVector<real_t> ut = Kd.partialPivLu().solve(F);
        return std::sqrt(ut.squaredNorm() / F.squaredNorm());
    }
    } // anonymous namespace

    /// With automatic scaling, phi is one constant per run: the tangent ratio
    /// |u_t|/|F| at the start point, whatever the step does afterwards
    TEST(T1_ConsistentCrisfield_scaling_is_frozen)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        struct Cell { real_t ds; bool adaptive; bool quasi; };
        const Cell cells[] = { {0.05, false, false}, {0.05, false, true},
                               {0.05, true,  false}, {0.05, true,  true},
                               {0.1,  false, false} };
        index_t checked = 0;
        for (size_t c = 0; c < sizeof(cells)/sizeof(cells[0]); ++c)
        {
            T1Setup<T1CCProbe> setup(cells[c].ds, cells[c].adaptive, cells[c].quasi, 1);
            real_t phi0 = 0;
            for (index_t k = 0; k < 40; ++k)
            {
                const gsStatus st = setup.solver.step();
                if (st != gsStatus::Success)
                    break;
                if (k == 0)
                {
                    phi0 = setup.solver.phi();
                    const real_t tangent = t1TangentPhi(setup.truss, setup.F, gsVector<real_t>::Zero(2));
                    CHECK_CLOSE(tangent, phi0, 1e-12*phi0);
                }
                else
                {
                    // phi was frozen by the first step and is only read back afterwards, with no
                    // arithmetic in between, so the value is the stored copy.
                    CHECK(setup.solver.phi() == phi0);
                    ++checked;
                }
            }
        }
        CHECK(checked > 40);
    }

    /// The path crosses lambda = 0 forward at w > 1: every step is a Success
    /// with w increasing (no reversal), also for the five steps after the
    /// crossing
    TEST(T1_ConsistentCrisfield_crosses_zero_load_forward)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        const real_t steps[] = { 0.2, 0.4 };
        for (size_t c = 0; c < 2; ++c)
            for (index_t q = 0; q < 2; ++q)
            {
                const bool quasi = (q == 1);
                T1Setup<T1CCProbe> setup(steps[c], false, quasi, 1);
                const gsStage0Truss<real_t> & truss = setup.truss;
                real_t wprev = 0;
                index_t crossing = -1, after = 0;
                for (index_t k = 0; k < 30; ++k)
                {
                    const gsStatus st = setup.solver.step();
                    CHECK(st == gsStatus::Success);
                    if (st != gsStatus::Success)
                        break;
                    const real_t L = setup.solver.solutionL();
                    const real_t w = setup.solver.solutionU()[0];
                    CHECK(w > wprev);
                    if (!quasi)
                        CHECK(math::abs(L - truss.lambdaOf(w)) <= 3*T1_tol*math::max(real_t(1), math::abs(L)));
                    wprev = w;
                    if (crossing < 0)
                    {
                        if (L < 0 && w > 1)
                            crossing = k;
                    }
                    else if (++after == 5)
                        break;
                }
                gsInfo << "T1 zero-load crossing: ds " << steps[c] << ", quasi " << quasi
                       << ", crossing step " << crossing << ", steps after " << after << "\n";
                CHECK(crossing >= 0);
                CHECK_EQUAL(5, after);
            }
    }

    /// A mid-run applyOptions() resets the Scaling option, not the scaling of
    /// the run: the trajectory is unchanged
    TEST(T1_ConsistentCrisfield_scaling_survives_applyOptions)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        const index_t N = 40;
        T1Setup<T1CCProbe> R(0.05, false, false, 1);
        std::vector<T1Step> ref;
        for (index_t k = 0; k < N; ++k)
        {
            T1Step s;
            s.status     = R.solver.step();
            s.L          = R.solver.solutionL();
            s.normU      = R.solver.solutionU().norm();
            s.iterations = R.solver.numIterations();
            s.boundary   = false;
            ref.push_back(s);
        }

        T1Setup<T1CCProbe> X(0.05, false, false, 1);
        real_t phi0 = 0;
        index_t nSame = 0;
        for (index_t k = 0; k < N; ++k)
        {
            if (k == 10)
                X.solver.applyOptions();
            const gsStatus st = X.solver.step();
            CHECK(st == ref[k].status);
            CHECK_CLOSE(ref[k].L,     X.solver.solutionL(),         1e-14*math::abs(ref[k].L));
            CHECK_CLOSE(ref[k].normU, X.solver.solutionU().norm(),  1e-14*math::abs(ref[k].normU));
            if (st == gsStatus::Success)
            {
                if (k == 0)
                    phi0 = X.solver.phi();
                // phi was frozen by the first step and is only read back afterwards, with no
                // arithmetic in between, so the value is the stored copy.
                CHECK(X.solver.phi() == phi0);
                ++nSame;
            }
        }
        CHECK(phi0 > 0);
        CHECK(nSame > 20);
    }

    /// A run that does not start at the origin takes its scaling from the
    /// first step of that run: after setSolution on a fresh solver, after
    /// initialize() on a used solver, and through an initial guess
    TEST(T1_ConsistentCrisfield_scaling_on_restart)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        T1Setup<T1CCProbe> A(0.05, false, false, 1);
        gsVector<real_t> U9, U10;
        real_t L9 = 0, L10 = 0, phi0A = 0;
        for (index_t k = 0; k < 10; ++k)
        {
            A.solver.step();
            if (k == 0)
                phi0A = A.solver.phi();
            if (k == 8)
            {
                U9 = A.solver.solutionU();
                L9 = A.solver.solutionL();
            }
        }
        U10 = A.solver.solutionU();
        L10 = A.solver.solutionL();
        const real_t phiRestart = t1TangentPhi(A.truss, A.F, U10);

        // (b1) fresh solver restarted at step 10
        T1Setup<T1CCProbe> Y(0.05, false, false, 1);
        Y.solver.setSolution(U10, L10);
        Y.solver.setPrevious(U9, L9);
        const gsStatus stY = Y.solver.step();
        CHECK_CLOSE(phiRestart, Y.solver.phi(), 1e-10*phiRestart);
        CHECK(Y.solver.phi() != phi0A);

        // (b2) the used solver, re-initialised and restarted at step 10
        A.solver.initialize();
        A.solver.setSolution(U10, L10);
        A.solver.setPrevious(U9, L9);
        const gsStatus stA = A.solver.step();
        // Both solvers restart from the same U10, L10, U9, L9 and take the same first
        // step, so phi comes out of identical operations and the bits agree.
        CHECK(A.solver.phi() == Y.solver.phi());
        CHECK_CLOSE(Y.solver.solutionL(),        A.solver.solutionL(),        1e-14*math::abs(Y.solver.solutionL()));
        CHECK_CLOSE(Y.solver.solutionU().norm(), A.solver.solutionU().norm(), 1e-14*Y.solver.solutionU().norm());

        // (b3) fresh solver restarted through an initial guess
        T1Setup<T1CCProbe> Z(0.05, false, false, 1);
        Z.solver.setSolution(U10, L10);
        Z.solver.setPrevious(U9, L9);
        Z.solver.setInitialGuess(2*U10 - U9, 2*L10 - L9);
        const gsStatus stZ = Z.solver.step();
        CHECK_CLOSE(phiRestart, Z.solver.phi(), 1e-10*phiRestart);

        gsInfo << "T1 restart: phi0 of the run " << phi0A << ", tangent phi at restart " << phiRestart
               << "; statuses b1 " << t1StatusName(stY) << ", b2 " << t1StatusName(stA)
               << ", b3 " << t1StatusName(stZ) << "\n";
    }

    /// Putting the solver back at the start of its last converged step, as the
    /// drivers do for a redo and for computeSingularPoint(), keeps the scaling
    /// of the run
    TEST(T1_ConsistentCrisfield_scaling_survives_redo)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        {
            T1Setup<T1CCProbe> setup(0.05, false, false, 1);
            gsVector<real_t> Uold;
            real_t Lold = 0, phi0 = 0;
            for (index_t k = 0; k < 10; ++k)
            {
                Uold = setup.solver.solutionU();
                Lold = setup.solver.solutionL();
                setup.solver.step();
                if (k == 0)
                    phi0 = setup.solver.phi();
            }
            CHECK(phi0 > 0);
            setup.solver.setSolution(Uold, Lold);
            for (index_t j = 0; j < 2; ++j)
            {
                const gsStatus st = setup.solver.step();
                CHECK(st == gsStatus::Success);
                // phi was frozen by the first step and is only read back afterwards, with no
                // arithmetic in between, so the value is the stored copy.
                CHECK(setup.solver.phi() == phi0);
            }
        }
        {
            T1Setup<T1CCProbe> setup(0.05, false, false, 1);
            gsALMBase<real_t> & base = setup.solver;
            gsVector<real_t> Uold;
            real_t Lold = 0, phi0 = 0;
            bool found = false;
            for (index_t k = 0; k < 40 && !found; ++k)
            {
                Uold = setup.solver.solutionU();
                Lold = setup.solver.solutionL();
                const gsStatus st = setup.solver.step();
                if (k == 0)
                    phi0 = setup.solver.phi();
                if (st != gsStatus::Success)
                    break;
                base.computeStability(true);
                found = base.stabilityChange();
            }
            gsInfo << "T1 redo: stability change found " << found << "\n";
            CHECK(found);
            if (found)
            {
                base.computeSingularPoint(Uold, Lold, false);
                for (index_t j = 0; j < 3; ++j)
                {
                    setup.solver.step();
                    // phi was frozen by the first step and is only read back afterwards, with no
                    // arithmetic in between, so the value is the stored copy.
                    CHECK(setup.solver.phi() == phi0);
                }
            }
        }
    }

    /// The only exercise of predictorGuess(): an initial guess on the straight
    /// continuation of the last two converged points reproduces the plain run
    TEST(T1_ConsistentCrisfield_predictorGuess)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        typedef gsALMConsistentCrisfield<real_t> S;
        const real_t ds = 0.05;
        const index_t N = 40;
        const std::vector<T1Rec> ref = t1Run<S>(ds, N, false, true);

        T1Setup<S> setup(ds, false, true, 1);
        std::vector<T1Rec> rec;
        gsVector<real_t> Uprev = setup.solver.solutionU();
        real_t Lprev = setup.solver.solutionL();
        for (index_t k = 0; k < N; ++k)
        {
            const gsVector<real_t> U = setup.solver.solutionU();
            const real_t           L = setup.solver.solutionL();
            if (k > 0)
                setup.solver.setInitialGuess(2*U - Uprev, 2*L - Lprev);
            const gsStatus st = setup.solver.step();
            T1Rec r;
            r.step.L          = setup.solver.solutionL();
            r.step.normU      = setup.solver.solutionU().norm();
            r.step.status     = st;
            r.step.iterations = setup.solver.numIterations();
            r.step.boundary   = false;
            r.w               = setup.solver.solutionU()[0];
            r.target          = 0;
            rec.push_back(r);
            Uprev = U;
            Lprev = L;
            if (st != gsStatus::Success)
                break;
        }
        gsInfo << "T1 predictorGuess: plain run " << ref.size() << " steps, guess run "
               << rec.size() << " steps, last guess-run status "
               << t1StatusName(rec.back().step.status) << "\n";
        CHECK_EQUAL(size_t(N), ref.size());
        CHECK_EQUAL(size_t(N), rec.size());
        for (size_t i = 0; i < std::min(ref.size(), rec.size()); ++i)
        {
            CHECK(ref[i].step.status == gsStatus::Success);
            CHECK(rec[i].step.status == gsStatus::Success);
            CHECK_CLOSE(ref[i].step.L,     rec[i].step.L,     1e-8*math::max(math::abs(ref[i].step.L), real_t(1)));
            CHECK_CLOSE(ref[i].step.normU, rec[i].step.normU, 1e-8*math::max(math::abs(ref[i].step.normU), real_t(1)));
        }
        CHECK(t1PassedLimit(rec, gsStage0Truss<real_t>().wLimit()));
    }

    /// A user-set "Scaling" is never overwritten by the predictor
    TEST(T1_ConsistentCrisfield_user_scaling)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        typedef gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;
        gsStage0Truss<real_t> truss;
        Jacobian_t       J = truss.jacobian();
        ALResidual_t     R = truss.alResidual();
        gsVector<real_t> F = truss.force();
        T1CCProbe solver(J, R, F);
        gsOptionList opts = solver.options();
        opts.setReal("Length", 0.05);
        opts.setSwitch("AdaptiveLength", false);
        opts.setInt("AdaptiveIterations", 4);
        opts.setSwitch("Quasi", false);
        opts.setReal("TolF", T1_tol);
        opts.setReal("TolU", T1_tol);
        opts.setReal("Scaling", 0.5);
        solver.setOptions(opts);
        solver.initialize();
        for (index_t k = 0; k < 40; ++k)
        {
            const gsStatus st = solver.step();
            // The user Scaling is passed unchanged to the constraint and never
            // recomputed; 0.5 is exactly representable.
            CHECK_EQUAL(real_t(0.5), solver.phi());
            if (st != gsStatus::Success)
                break;
        }
    }

    namespace
    {
    /// Truss, its operators and a solver of type S for the acceptance-gate
    /// tests. A \a scaling > 0 sets "Scaling" (only Crisfield and consistent
    /// Crisfield have this option); a \a constraintTol >= 0 sets "ConstraintTol".
    /// AdaptiveLength and Quasi are off.
    template<class S>
    struct GateSetup
    {
        typedef typename gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef typename gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;

        gsStage0Truss<real_t> truss;
        Jacobian_t            J;
        ALResidual_t          R;
        gsVector<real_t>      F;
        S                     solver;

        GateSetup(real_t ds, real_t tolFU, index_t maxIter, real_t scaling = -1, real_t constraintTol = -1)
        : J(truss.jacobian()), R(truss.alResidual()), F(truss.force()), solver(J,R,F)
        {
            // setOptions() re-reads "Length", so all options are set at once
            gsOptionList opts = solver.options();
            opts.setReal("Length", ds);
            opts.setSwitch("AdaptiveLength", false);
            opts.setSwitch("Quasi", false);
            opts.setInt("MaxIter", maxIter);
            opts.setReal("TolF", tolFU);
            opts.setReal("TolU", tolFU);
            if (scaling > 0)
                opts.setReal("Scaling", scaling);
            if (constraintTol >= 0)
                opts.setReal("ConstraintTol", constraintTol);
            solver.setOptions(opts);
            solver.initialize();
        }
    };

    /// |g|/s^2 of the path constraint of \a preset, evaluated from the accepted
    /// increment (DU, DL) and the arc length s. Scaling is 1 for Crisfield and
    /// consistent Crisfield; Riks uses phi = 1/numDof = 1/2 on the 2-dof truss.
    real_t gateResidual(const T1Preset preset, const real_t s, const gsVector<real_t> & DU, const real_t DL)
    {
        switch (preset)
        {
        case Riks:
            return math::abs(0.5*DU.dot(DU) + 0.5*DL*DL - s*s) / (s*s);
        case LoadControl:
            return math::abs(DL/s - 1);
        default:
            return math::abs(DU.dot(DU) + DL*DL - s*s) / (s*s);
        }
    }

    /// Three steps with acceptance tolerances so loose that every finite
    /// iterate passes TolF and TolU; each accepted step must still satisfy the
    /// path constraint to 1e-6.
    template<class S>
    void gateHolds(const T1Preset preset, const char * name, const real_t ds, const real_t scaling)
    {
        GateSetup<S> setup(ds, 10, 100, scaling);
        for (index_t k = 0; k < 3; ++k)
        {
            const gsStatus st = setup.solver.step();
            const real_t g2 = gateResidual(preset, setup.solver.getLength(),
                                           setup.solver.solutionDU(), setup.solver.solutionDL());
            char line[256];
            std::snprintf(line, sizeof(line), "%s step %d: status %d, iterations %d, |g|/s^2 = %.3e\n",
                          name, static_cast<int>(k), static_cast<int>(st),
                          static_cast<int>(setup.solver.numIterations()), static_cast<double>(g2));
            gsInfo << line;
            CHECK(st == gsStatus::Success);
            CHECK(g2 < 1e-6);
        }
    }
    } // anonymous namespace

    /// The acceptance gate enforces the path constraint by itself, for load
    /// control. With TolF = TolU = 10 every finite iterate passes the residue
    /// tests, yet each of three accepted steps satisfies |g|/s^2 < 1e-6 (see
    /// gateHolds). The reference is the closed form of the constraint in
    /// gateResidual: |DL/s - 1| for load control. 1e-6 is the default
    /// ConstraintTol of gsALMBase; the step length 0.07 is the load increment
    /// of t1Params.
    TEST(ALMGate_LoadControl)
    {
        gateHolds<gsALMLoadControl<real_t> >(LoadControl, "ALMGate_LoadControl", 0.07, -1);
    }

    /// The acceptance gate enforces the path constraint by itself, for Riks.
    /// With TolF = TolU = 10 every finite iterate passes the residue tests, yet
    /// each of three accepted steps satisfies |g|/s^2 < 1e-6 (see gateHolds).
    /// The reference is the closed form of the constraint in gateResidual, with
    /// phi = 1/numDof = 1/2 on the 2-dof truss. 1e-6 is the default
    /// ConstraintTol of gsALMBase; the arc length 0.05 is that of t1Params.
    TEST(ALMGate_Riks)
    {
        gateHolds<gsALMRiks<real_t> >(Riks, "ALMGate_Riks", 0.05, -1);
    }

    /// The acceptance gate enforces the path constraint by itself, for
    /// Crisfield. With TolF = TolU = 10 every finite iterate passes the residue
    /// tests, yet each of three accepted steps satisfies |g|/s^2 < 1e-6 (see
    /// gateHolds). The reference is the closed form of the constraint in
    /// gateResidual, with Scaling = 1. 1e-6 is the default ConstraintTol of
    /// gsALMBase; the arc length 0.05 is that of t1Params.
    TEST(ALMGate_Crisfield)
    {
        gateHolds<gsALMCrisfield<real_t> >(Crisfield, "ALMGate_Crisfield", 0.05, 1);
    }

    /// The acceptance gate enforces the path constraint by itself, for
    /// consistent Crisfield. With TolF = TolU = 10 every finite iterate passes
    /// the residue tests, yet each of three accepted steps satisfies |g|/s^2 <
    /// 1e-6 (see gateHolds). The reference is the closed form of the constraint
    /// in gateResidual, with Scaling = 1. 1e-6 is the default ConstraintTol of
    /// gsALMBase; the arc length 0.05 is that of t1Params.
    TEST(ALMGate_ConsistentCrisfield)
    {
        gateHolds<gsALMConsistentCrisfield<real_t> >(ConsistentCrisfield, "ALMGate_ConsistentCrisfield", 0.05, 1);
    }

    namespace
    {
    /// With TolF = TolU = 0 the strict residue test never holds, so a step
    /// must run exactly MaxIter corrector iterations and report NotConverged.
    template<class S>
    void maxIterIsIterationCount(const real_t ds)
    {
        const index_t budgets[] = {1, 5};
        for (index_t i = 0; i < 2; ++i)
        {
            GateSetup<S> setup(ds, 0, budgets[i]);
            CHECK(setup.solver.step() == gsStatus::NotConverged);
            CHECK_EQUAL(budgets[i], setup.solver.numIterations());
        }
    }

    /// A negative MaxIter counts as 0: setOptions() and applyOptions() accept it,
    /// and a step then runs no corrector iteration and reports NotConverged.
    template<class S>
    void maxIterNegative(const real_t ds)
    {
        bool threw = false;
        try
        {
            GateSetup<S> setup(ds, T1_tol, -1);
            setup.solver.options().setInt("MaxIter", -3);
            setup.solver.applyOptions();
            CHECK(setup.solver.step() == gsStatus::NotConverged);
            CHECK_EQUAL(0, setup.solver.numIterations());
        }
        catch (const std::exception &) { threw = true; }
        CHECK(!threw);
    }
    } // anonymous namespace

    /// MaxIter is the number of corrector iterations: with TolF = TolU = 0 no
    /// step converges, so a step of load control runs exactly MaxIter in {1, 5}
    /// iterations and reports NotConverged (see maxIterIsIterationCount). The
    /// reference is the documented meaning of the "MaxIter" option (gsALMBase).
    /// The integer counts are compared exactly.
    TEST(ALMMaxIter_LoadControl)
    {
        maxIterIsIterationCount<gsALMLoadControl<real_t> >(0.07);
    }

    /// MaxIter is the number of corrector iterations: with TolF = TolU = 0 no
    /// step converges, so a Riks step runs exactly MaxIter in {1, 5}
    /// iterations and reports NotConverged (see maxIterIsIterationCount). The
    /// reference is the documented meaning of the "MaxIter" option (gsALMBase).
    /// The integer counts are compared exactly.
    TEST(ALMMaxIter_Riks)
    {
        maxIterIsIterationCount<gsALMRiks<real_t> >(0.05);
    }

    /// MaxIter is the number of corrector iterations: with TolF = TolU = 0 no
    /// step converges, so a Crisfield step runs exactly MaxIter in {1, 5}
    /// iterations and reports NotConverged (see maxIterIsIterationCount). The
    /// reference is the documented meaning of the "MaxIter" option (gsALMBase).
    /// The integer counts are compared exactly.
    TEST(ALMMaxIter_Crisfield)
    {
        maxIterIsIterationCount<gsALMCrisfield<real_t> >(0.05);
    }

    /// MaxIter is the number of corrector iterations: with TolF = TolU = 0 no
    /// step converges, so a consistent Crisfield step runs exactly MaxIter in
    /// {1, 5} iterations and reports NotConverged (see
    /// maxIterIsIterationCount). The reference is the documented meaning of the
    /// "MaxIter" option (gsALMBase). The integer counts are compared exactly.
    TEST(ALMMaxIter_ConsistentCrisfield)
    {
        maxIterIsIterationCount<gsALMConsistentCrisfield<real_t> >(0.05);
    }

    /// A negative MaxIter counts as 0, for all four presets: it goes through
    /// setOptions() and applyOptions() without throwing, and step() then
    /// returns NotConverged after 0 iterations (see maxIterNegative). The
    /// reference is the documented semantics of the "MaxIter" option in
    /// gsALMBase ("a negative value counts as 0"), the same clamp the Newmark
    /// facade applies. No tolerance: the iteration count is an integer.
    TEST(ALMMaxIter_negative_counts_as_zero)
    {
        maxIterNegative<gsALMLoadControl<real_t> >(0.07);
        maxIterNegative<gsALMRiks<real_t> >(0.05);
        maxIterNegative<gsALMCrisfield<real_t> >(0.05);
        maxIterNegative<gsALMConsistentCrisfield<real_t> >(0.05);
    }

    namespace
    {
    template<class S>
    void constraintTolDefault(const real_t ds)
    {
        GateSetup<S> setup(ds, 1e-3, 100);
        // The option is never set here, so getReal returns the stored default,
        // the same literal 1e-6 as in gsALMBase.
        CHECK_EQUAL(1e-6, setup.solver.options().getReal("ConstraintTol"));
    }
    } // anonymous namespace

    /// Every preset inherits the ConstraintTol default 1e-6 from gsALMBase (see
    /// constraintTolDefault). The reference is the gsALMBase option default;
    /// the comparison is exact.
    TEST(ALMGate_ConstraintTol_default)
    {
        constraintTolDefault<gsALMLoadControl<real_t> >(0.07);
        constraintTolDefault<gsALMRiks<real_t> >(0.05);
        constraintTolDefault<gsALMCrisfield<real_t> >(0.05);
        constraintTolDefault<gsALMConsistentCrisfield<real_t> >(0.05);
    }

    /// A huge ConstraintTol leaves only the residue tests in the gate: Riks
    /// then accepts after the first iteration although the predictor is off the
    /// constraint.
    TEST(ALMGate_ConstraintTol_honoured)
    {
        GateSetup<gsALMRiks<real_t> > setup(0.05, 10, 100, -1, 1e300);
        CHECK(setup.solver.step() == gsStatus::Success);
        CHECK_EQUAL(1, setup.solver.numIterations());
    }

    /// Pins the iteration count of the first Riks step on a problem with
    /// |u_t| = |K^{-1}F| << 1 (stiff truss, |u_t| = 4.4e-7): the first-step
    /// predictor must lie on the Riks constraint, so the corrector converges in a
    /// few iterations, and the converged step satisfies
    /// phi |U|^2 + (1-phi) lambda^2 = s^2 with phi = 1/2.
    TEST(T1_Riks_first_step_on_constraint)
    {
        typedef gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;

        gsStage0Truss<real_t> truss(real_t(1.5) * math::sqrt(real_t(3)) * 1e6, 1, 5e6);
        Jacobian_t       J = truss.jacobian();
        ALResidual_t     R = truss.alResidual();
        gsVector<real_t> F = truss.force();
        gsALMRiks<real_t> solver(J, R, F);

        const real_t ds = 0.05;
        gsOptionList opts = solver.options();
        opts.setReal("Length", ds);
        opts.setSwitch("AdaptiveLength", false);
        opts.setSwitch("Quasi", false);
        opts.setReal("TolF", 1e-10);
        opts.setReal("TolU", 1e-10);
        solver.setOptions(opts);
        solver.initialize();

        const gsStatus st = solver.step();
        CHECK(st == gsStatus::Success);
        gsInfo << "T1_Riks_first_step_on_constraint: iterations "
               << solver.numIterations() << "\n";
        CHECK(solver.numIterations() <= 5);

        const gsVector<real_t> U = solver.solutionU();
        const real_t L = solver.solutionL();
        const real_t g = 0.5 * U.dot(U) + 0.5 * L * L;
        CHECK_CLOSE(ds * ds, g, 1e-8 * ds * ds);
    }

    namespace
    {
    /// One converged step of a stability run: apex deflection, analytic
    /// stability sign from f'(w), and what the solver reports
    struct StabRec
    {
        real_t  w;          ///< apex deflection U[0]
        real_t  dfint;      ///< f'(w); K is positive definite iff f'(w) > 0
        index_t expected;   ///< +1 stable (f' > 0), -1 unstable
        index_t stability;  ///< solver.stability() after computeStability(true)
        bool    change;     ///< solver.stabilityChange()
        real_t  indicator;  ///< solver.indicator() (smallest eigenvalue or LDL^T pivot)
        gsStatus stepStatus, stabStatus;
    };

    /// Riks (full Newton, fixed arc length 0.05) on the T1 truss with the given
    /// BifurcationMethod; computeStability(true) at every converged point.
    /// Stops after the first failed step or the first step with w > 1, which lies
    /// between the limit point w* = 1 - 1/sqrt(3) and the second critical point
    /// w2 = 1 + 1/sqrt(3), so the window contains exactly one stability change.
    /// \a initStability receives solver.stability() after initialize() (U = 0).
    std::vector<StabRec> stabRun(index_t bifMethod, index_t & initStability)
    {
        typedef gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;

        gsStage0Truss<real_t> truss;
        Jacobian_t       J = truss.jacobian();
        ALResidual_t     R = truss.alResidual();
        gsVector<real_t> F = truss.force();
        gsALMRiks<real_t> riks(J, R, F);
        // gsALMRiks re-declares computeStability() as protected; the public
        // interface is that of the base class
        gsALMBase<real_t> & solver = riks;

        // setOptions() re-reads "Length", so all options are set at once
        gsOptionList opts = solver.options();
        opts.setReal("Length", 0.05);
        opts.setSwitch("AdaptiveLength", false);
        opts.setSwitch("Quasi", false);
        opts.setReal("TolF", 1e-10);
        opts.setReal("TolU", 1e-10);
        opts.setInt("BifurcationMethod", bifMethod);
        solver.setOptions(opts);
        solver.initialize();
        initStability = solver.stability();

        std::vector<StabRec> rec;
        for (index_t k = 0; k < 40; ++k)
        {
            StabRec r;
            r.stepStatus = solver.step();
            r.stabStatus = solver.computeStability(true);
            r.w          = solver.solutionU()[0];
            r.dfint      = truss.dfint(r.w);
            r.expected   = (r.dfint > 0) ? 1 : -1;
            r.stability  = solver.stability();
            r.change     = solver.stabilityChange();
            r.indicator  = solver.indicator();
            rec.push_back(r);
            if (r.stepStatus != gsStatus::Success || r.w > 1)
                break;
        }
        return rec;
    }

    void stabSignCheck(index_t bifMethod, const char * name)
    {
        index_t init = 0;
        const std::vector<StabRec> rec = stabRun(bifMethod, init);
        CHECK_EQUAL(1, init);
        for (size_t i = 0; i < rec.size(); ++i)
            CHECK_EQUAL(rec[i].expected, rec[i].stability);
        gsInfo << name << ": sign checks " << rec.size() + 1 << "\n";
    }

    void stabChangeCheck(index_t bifMethod)
    {
        index_t init = 0;
        const std::vector<StabRec> rec = stabRun(bifMethod, init);
        CHECK(!rec.empty());

        index_t nPlus = 0, nMinus = 0, nFired = 0, jFired = -1, jExpected = -1;
        index_t prev = 1; // U = 0 is stable: f'(0) = 2c > 0
        for (size_t i = 0; i < rec.size(); ++i)
        {
            CHECK(rec[i].stepStatus == gsStatus::Success);
            CHECK(rec[i].stabStatus == gsStatus::Success);
            CHECK(math::abs(rec[i].dfint) > 1e-6);
            CHECK((rec[i].indicator > 0) == (rec[i].expected == 1));
            (rec[i].expected == 1 ? nPlus : nMinus)++;
            if (rec[i].expected != prev)
                jExpected = static_cast<index_t>(i);
            prev = rec[i].expected;
            if (rec[i].change)
            {
                ++nFired;
                jFired = static_cast<index_t>(i);
            }
        }
        CHECK(nPlus >= 3);
        CHECK(nMinus >= 3);
        if (!rec.empty())
            CHECK(rec.back().w > 1);
        CHECK_EQUAL(1, nFired);
        CHECK_EQUAL(jExpected, jFired);
    }
    } // anonymous namespace

    /// At U = 0 and at every converged Riks point up to w > 1, the stability
    /// sign reported for BifurcationMethod Eigenvalue equals the analytic sign
    /// of f'(w) (see stabRun, stabSignCheck). The reference is the analytic
    /// truss: K is positive definite iff f'(w) > 0, since det K = k f'(w) and
    /// the first pivot f' + k is positive. The integer signs are compared
    /// exactly.
    TEST(StabilitySign_Riks_Eigenvalue)
    {
        stabSignCheck(gsALMBase<real_t>::bifmethod::Eigenvalue, "StabilitySign_Riks_Eigenvalue");
    }

    /// At U = 0 and at every converged Riks point up to w > 1, the stability
    /// sign reported for BifurcationMethod Determinant equals the analytic sign
    /// of f'(w) (see stabRun, stabSignCheck). The reference is the analytic
    /// truss: K is positive definite iff f'(w) > 0, since det K = k f'(w) and
    /// the first pivot f' + k is positive. The integer signs are compared
    /// exactly.
    TEST(StabilitySign_Riks_Determinant)
    {
        stabSignCheck(gsALMBase<real_t>::bifmethod::Determinant, "StabilitySign_Riks_Determinant");
    }

    /// Between w = 0 and w > 1 (a window that holds only the limit point w*;
    /// the second critical point is w2 = 1 + 1/sqrt(3)) exactly one stability
    /// change is reported with BifurcationMethod Eigenvalue, at the step where
    /// the analytic sign of f' flips, and the indicator sign matches the
    /// analytic sign as well. At least 3 stable and 3 unstable points make the
    /// check non-vacuous (see stabChangeCheck). The reference is the analytic
    /// truss. The test |f'(w)| > 1e-6 is a margin that keeps every sampled
    /// point off the singular point itself, where the sign is undefined.
    TEST(StabilitySign_ChangeOnce_Riks_Eigenvalue)
    {
        stabChangeCheck(gsALMBase<real_t>::bifmethod::Eigenvalue);
    }

    /// Between w = 0 and w > 1 (a window that holds only the limit point w*;
    /// the second critical point is w2 = 1 + 1/sqrt(3)) exactly one stability
    /// change is reported with BifurcationMethod Determinant, at the step where
    /// the analytic sign of f' flips, and the indicator sign matches the
    /// analytic sign as well. At least 3 stable and 3 unstable points make the
    /// check non-vacuous (see stabChangeCheck). The reference is the analytic
    /// truss. The test |f'(w)| > 1e-6 is a margin that keeps every sampled
    /// point off the singular point itself, where the sign is undefined.
    TEST(StabilitySign_ChangeOnce_Riks_Determinant)
    {
        stabChangeCheck(gsALMBase<real_t>::bifmethod::Determinant);
    }

    namespace
    {
    /// Runs \a n steps through the base interface; (lambda, |U|) after every
    /// successful step is appended to \a rec
    template<class S>
    void frozenScalingRun(T1Setup<S> & setup, index_t n, std::vector<std::pair<real_t,real_t> > & rec)
    {
        gsALMBase<real_t> & b = setup.solver;
        for (index_t k = 0; k < n; ++k)
        {
            if (b.step() != gsStatus::Success)
                break;
            rec.push_back(std::make_pair(b.solutionL(), b.solutionU().norm()));
        }
    }
    } // anonymous namespace

    /// frozenScaling, hasFrozenScaling and setFrozenScaling are virtual on
    /// gsALMBase: consistent Crisfield overrides them, the other presets ignore them
    TEST(ALMFrozenScaling_base_hook)
    {
        UNITTEST_TIME_CONSTRAINT(1000);

        // Automatic scaling: frozen by the first step
        real_t p = 0;
        {
            T1Setup<gsALMConsistentCrisfield<real_t> > A(0.05, false, false, 1);
            gsALMBase<real_t> & b = A.solver;
            CHECK(!b.hasFrozenScaling());
            // Before the first step nothing is frozen, and frozenScaling()
            // returns the literal sentinel 0.
            CHECK_EQUAL(real_t(0), b.frozenScaling());
            CHECK(b.step() == gsStatus::Success);
            p = b.frozenScaling();
            CHECK(b.hasFrozenScaling());
            CHECK(p > 0);
            // The getter returns the stored value p a second time, with no arithmetic.
            CHECK_EQUAL(p, A.solver.frozenScaling());
        }

        // Imposed through the base interface: kept by the first step
        {
            T1Setup<gsALMConsistentCrisfield<real_t> > B(0.05, false, false, 1);
            gsALMBase<real_t> & b = B.solver;
            b.setFrozenScaling(real_t(1.5)*p);
            CHECK(B.solver.hasFrozenScaling());
            // The setter stores 1.5*p and the getter reads it back; the expected value is
            // the same product of the same operands, so the bits agree.
            CHECK_EQUAL(real_t(1.5)*p, B.solver.frozenScaling());
            CHECK(b.step() == gsStatus::Success);
            // The first step keeps the imposed value, so it is still the stored copy.
            CHECK_EQUAL(real_t(1.5)*p, b.frozenScaling());
        }

        // User scaling: never frozen, so nothing is exchanged
        {
            typedef gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
            typedef gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;
            gsStage0Truss<real_t> truss;
            Jacobian_t       J = truss.jacobian();
            ALResidual_t     R = truss.alResidual();
            gsVector<real_t> F = truss.force();
            gsALMConsistentCrisfield<real_t> solver(J, R, F);
            gsOptionList opts = solver.options();
            opts.setReal("Length", 0.05);
            opts.setSwitch("AdaptiveLength", false);
            opts.setInt("AdaptiveIterations", 4);
            opts.setSwitch("Quasi", false);
            opts.setReal("TolF", T1_tol);
            opts.setReal("TolU", T1_tol);
            opts.setReal("Scaling", 0.5);
            solver.setOptions(opts);
            solver.initialize();
            gsALMBase<real_t> & b = solver;
            for (index_t k = 0; k < 3; ++k)
                CHECK(b.step() == gsStatus::Success);
            CHECK(!b.hasFrozenScaling());
            // A user scaling is never frozen, so the sentinel 0 stays.
            CHECK_EQUAL(real_t(0), b.frozenScaling());
        }

        // Presets without a frozen scaling ignore the setter
        {
            T1Setup<gsALMRiks<real_t> >      Rx(0.05, false, false, 1), Ry(0.05, false, false, 1);
            T1Setup<gsALMCrisfield<real_t> > Cx(0.05, false, false, 1), Cy(0.05, false, false, 1);
            std::vector<std::pair<real_t,real_t> > rx, ry, cx, cy;
            gsALMBase<real_t> & bRx = Rx.solver;
            gsALMBase<real_t> & bCx = Cx.solver;
            CHECK(!bRx.hasFrozenScaling());
            // Riks and Crisfield have no frozen scaling; the gsALMBase default
            // returns the literal 0.
            CHECK_EQUAL(real_t(0), bRx.frozenScaling());
            CHECK(!bCx.hasFrozenScaling());
            CHECK_EQUAL(real_t(0), bCx.frozenScaling());
            bRx.setFrozenScaling(1.0);
            bCx.setFrozenScaling(1.0);
            frozenScalingRun(Rx, 5, rx);
            frozenScalingRun(Ry, 5, ry);
            frozenScalingRun(Cx, 5, cx);
            frozenScalingRun(Cy, 5, cy);
            CHECK(!rx.empty());
            CHECK(!cx.empty());
            CHECK_EQUAL(ry.size(), rx.size());
            CHECK_EQUAL(cy.size(), cx.size());
            for (size_t k = 0; k < rx.size() && k < ry.size(); ++k)
            {
                // The setter is ignored, so Rx and Ry run the same preset on the same input
                // with the same operations, and the bits agree.
                CHECK_EQUAL(ry[k].first,  rx[k].first);
                CHECK_EQUAL(ry[k].second, rx[k].second);
            }
            for (size_t k = 0; k < cx.size() && k < cy.size(); ++k)
            {
                // The setter is ignored, so Cx and Cy run the same preset on the same input
                // with the same operations, and the bits agree.
                CHECK_EQUAL(cy[k].first,  cx[k].first);
                CHECK_EQUAL(cy[k].second, cx[k].second);
            }
            CHECK(!bRx.hasFrozenScaling());
            CHECK(!bCx.hasFrozenScaling());
        }
    }

    // ------------------------------------------------------------------
    // Gates of the presets on the continuation driver.
    // ------------------------------------------------------------------

    namespace
    {
    /// The truss in the driver convention (R = lambda F - F_int, K = dF_int/dU)
    /// on a caller's problem and state space. Every tangent assembly records
    /// its load factor and the working state it sees.
    struct FacadeTrussRig
    {
        gsStage0Truss<real_t> truss;
        gsStructuralAnalysisOps<real_t>::Jacobian_t   jac;
        gsStructuralAnalysisOps<real_t>::ALResidual_t alres;
        gsVectorStateSpace<real_t> space;
        gsContinuationProblem<real_t> P;
        gsVector<real_t> Ralm;
        std::vector<real_t> jacLambda;
        std::vector<gsVector<real_t> > jacState;

        FacadeTrussRig() : truss(), jac(truss.jacobian()), alres(truss.alResidual()), space(2)
        {
            P.F = truss.force();
            P.residual = [this](real_t l, gsVector<real_t> & R, gsEvalMode) -> bool
            {
                if (!alres(space.working(), l, Ralm))
                    return false;
                R = -Ralm;
                return true;
            };
            P.jacobian = [this](real_t l, gsSparseMatrix<real_t> & K) -> bool
            {
                jacLambda.push_back(l);
                jacState.push_back(space.working());
                return jac(space.working(), K);
            };
        }
    private:
        FacadeTrussRig(const FacadeTrussRig &);
        FacadeTrussRig & operator=(const FacadeTrussRig &);
    };

    /// Truss, a Jacobian operator that counts its calls, and a non-adaptive
    /// solver of type S (arc length \a ds, TolF = TolU = \a tol, the given
    /// BifurcationMethod). \a tweak may change further options before they are applied.
    template<class S>
    struct FacadeSetup
    {
        typedef typename gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef typename gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;
        typedef std::function<void(gsOptionList &)> Tweak;

        gsStage0Truss<real_t> truss;
        index_t               count;   ///< Jacobian assemblies so far
        Jacobian_t            J;
        ALResidual_t          R;
        gsVector<real_t>      F;
        S                     solver;

        FacadeSetup(real_t ds, bool quasi, index_t bifMethod, real_t tol = T1_tol, const Tweak & tweak = Tweak())
        : truss(), count(0),
          J([this](gsVector<real_t> const & U, gsSparseMatrix<real_t> & K) -> bool
            { ++count; return truss.jacobianMatrix(U, K); }),
          R(truss.alResidual()), F(truss.force()), solver(J, R, F)
        {
            gsOptionList opts = solver.options();
            opts.setReal("Length", ds);
            opts.setSwitch("AdaptiveLength", false);
            opts.setInt("AdaptiveIterations", 4);
            opts.setSwitch("Quasi", quasi);
            opts.setReal("TolF", tol);
            opts.setReal("TolU", tol);
            opts.setInt("BifurcationMethod", bifMethod);
            if (tweak)
                tweak(opts);
            solver.setOptions(opts);
            solver.initialize();
        }
    private:
        FacadeSetup(const FacadeSetup &);
        FacadeSetup & operator=(const FacadeSetup &);
    };

    /// The row gate of the T1 recordings: status exact, lambda and |U| to
    /// 1e-8 (relative to max(|ref|,1)), iterations exact unless the row is a boundary step
    void facadeGateRow(const T1Step & ref, const T1Meta & meta,
                       const gsStatus st, const real_t L, const real_t normU, const index_t it)
    {
        CHECK(st == ref.status);
        CHECK_CLOSE(ref.L,     L,     1e-8*math::max(math::abs(ref.L), real_t(1)));
        CHECK_CLOSE(ref.normU, normU, 1e-8*math::max(math::abs(ref.normU), real_t(1)));
        if (meta.gateIterations && !ref.boundary)
            CHECK_EQUAL(ref.iterations, it);
    }

    // ---- distance -------------------------------------------------------

    /// After three accepted steps the distance of the accepted increment is
    /// its arc length: |d^2 - s^2| <= ConstraintTol s^2 by the acceptance gate
    /// (load control: |DL| = s). gsAPALM relies on this to compare the pieces of one path.
    template<class S>
    void facadeDistanceAfterSteps(T1Setup<S> & s, const bool loadControl, real_t & worst)
    {
        gsALMBase<real_t> & b = s.solver;
        for (index_t k = 0; k < 3; ++k)
        {
            CHECK(b.step() == gsStatus::Success);
            const real_t len = b.getLength();
            const real_t d = b.distance(b.solutionDU(), b.solutionDL());
            // d - d is exactly 0 for every finite d and NaN for an infinite or NaN d, so
            // this exact comparison is a finiteness test.
            CHECK((d - d) == 0);
            CHECK(b.solutionDL() != 0);
            CHECK(b.solutionDU().norm() > 0);
            const real_t err = loadControl ? math::abs(d - len)/len : math::abs(d*d - len*len)/(len*len);
            CHECK(err <= 1e-6);
            worst = math::max(worst, err);
        }
    }

    /// distance() is defined before the first step and has the closed form of the
    /// constraint: |DL| (load control), sqrt(phi |U|^2 + (1-phi) DL^2) with phi = 1/n
    /// (Riks), sqrt(|U|^2 + phi^2 |F|^2 DL^2) with the sentinel phi = -1 of the
    /// automatic scaling (Crisfield, consistent Crisfield)
    template<class S>
    void facadeDistance(const T1Preset preset)
    {
        const T1Params p = t1Params(preset, false, false);
        T1Setup<S> s(p.ds, false, false, 1);
        gsALMBase<real_t> & b = s.solver;
        const gsVector<real_t> v = s.F/s.F.norm()*0.1;
        const real_t DL = 0.2, FF = s.F.dot(s.F);
        real_t ref = 0;
        if (preset == LoadControl)
            ref = DL;
        else if (preset == Riks)
            ref = math::sqrt(0.5*v.dot(v) + 0.5*DL*DL);
        else
            ref = math::sqrt(v.dot(v) + FF*DL*DL);
        const real_t d = b.distance(v, DL);
        // d - d is exactly 0 for every finite d and NaN for an infinite or NaN d, so
        // this exact comparison is a finiteness test.
        CHECK((d - d) == 0);
        CHECK(d > 0);
        CHECK_CLOSE(ref, d, 1e-14*ref);
        real_t worst = 0;
        facadeDistanceAfterSteps(s, preset == LoadControl, worst);
        gsInfo << "Facade distance preset " << int(preset) << ": before the first step " << d << " (closed form "
               << ref << "), max |d^2 - s^2|/s^2 over 3 accepted steps " << worst << "\n";
    }

    /// A frozen scaling set before the first step enters the distance
    template<class S>
    void facadeDistanceFrozenScaling()
    {
        T1Setup<S> s(0.05, false, false, 1);
        gsALMBase<real_t> & b = s.solver;
        const gsVector<real_t> v = s.F/s.F.norm()*0.1;
        const real_t DL = 0.2, p = 0.37;
        b.setFrozenScaling(p);
        const real_t ref = math::sqrt(v.dot(v) + p*p*s.F.dot(s.F)*DL*DL);
        const real_t d = b.distance(v, DL);
        // d - d is exactly 0 for every finite d and NaN for an infinite or NaN d, so
        // this exact comparison is a finiteness test.
        CHECK((d - d) == 0);
        CHECK_CLOSE(ref, d, 1e-14*ref);
    }

    /// A user "Scaling" enters the distance before the first step
    template<class S>
    void facadeDistanceUserScaling()
    {
        GateSetup<S> s(0.05, T1_tol, 100, 0.5);
        const gsVector<real_t> v = s.F/s.F.norm()*0.1;
        const real_t DL = 0.2;
        const real_t ref = math::sqrt(v.dot(v) + 0.25*s.F.dot(s.F)*DL*DL);
        const real_t d = s.solver.distance(v, DL);
        // d - d is exactly 0 for every finite d and NaN for an infinite or NaN d, so
        // this exact comparison is a finiteness test.
        CHECK((d - d) == 0);
        CHECK_CLOSE(ref, d, 1e-14*ref);
    }
    } // anonymous namespace

    /// distance() exists before the first step and equals the closed form of
    /// each preset's constraint, also with a frozen and with a user scaling.
    /// After three accepted steps the distance of the increment equals its arc
    /// length to within the acceptance gate (see facadeDistance and
    /// facadeDistanceAfterSteps). The reference is the closed form stated in the
    /// documentation of facadeDistance: |DL| for load control, phi = 1/2 for
    /// Riks, and for Crisfield and consistent Crisfield the scaling sentinel
    /// -1, a frozen phi = 0.37 or the user phi = 0.5. The tolerance 1e-14 ref
    /// is a margin over round-off: the closed form is the same formula as the
    /// solver's in a different operation order. The tolerance 1e-6 is the
    /// default ConstraintTol of the acceptance gate (|d^2 - s^2|/s^2, and
    /// |d - s|/s for load control).
    TEST(Facade_distance_all_presets)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        facadeDistance<gsALMLoadControl<real_t> >(LoadControl);
        facadeDistance<gsALMRiks<real_t> >(Riks);
        facadeDistance<gsALMCrisfield<real_t> >(Crisfield);
        facadeDistance<gsALMConsistentCrisfield<real_t> >(ConsistentCrisfield);
        facadeDistanceFrozenScaling<gsALMConsistentCrisfield<real_t> >();
        facadeDistanceUserScaling<gsALMCrisfield<real_t> >();
    }

    // ---- restarting a path piece (APALM) --------------------------------

    namespace
    {
    /// A fresh solver started with setLength, setSolution, setPrevious (and the
    /// frozen scaling of the run that produced the point) continues a path
    /// exactly like the run that produced it: rows k+1 and k+2 of the recording
    /// \a ref. With \a pastLimit the window lies behind the limit point, where
    /// a solver that lost its history takes the first-step predictor, which
    /// points toward increasing lambda and lands on another point.
    template<class S>
    void facadeApalm(const T1Preset preset, const std::vector<T1Step> & ref, const T1Meta & meta,
                     const index_t k, const bool pastLimit)
    {
        const T1Params p = t1Params(preset, false, false);
        CHECK(ref.size() > static_cast<size_t>(k + 2));
        if (pastLimit)
        {
            CHECK(ref[k].L < ref[k-1].L);
            CHECK(ref[k+1].L < ref[k].L);
            CHECK(ref[k+2].L < ref[k+1].L);
        }

        gsVector<real_t> Uk, Ukm1;
        real_t Lk = 0, Lkm1 = 0, phi = 0;
        bool frozen = false;
        {
            T1Setup<S> A(p.ds, false, false, 1);
            for (index_t i = 0; i <= k; ++i)
            {
                CHECK(A.solver.step() == gsStatus::Success);
                if (i == k - 1)
                {
                    Ukm1 = A.solver.solutionU();
                    Lkm1 = A.solver.solutionL();
                }
            }
            Uk = A.solver.solutionU();
            Lk = A.solver.solutionL();
            CHECK_CLOSE(ref[k].L, Lk, 1e-8*math::max(math::abs(ref[k].L), real_t(1)));
            const gsALMBase<real_t> & a = A.solver;
            frozen = a.hasFrozenScaling();
            phi = a.frozenScaling();
            if (frozen)
                CHECK(phi > 0);
        }
        CHECK_EQUAL(2, Uk.size());
        CHECK_EQUAL(2, Ukm1.size());

        T1Setup<S> B(p.ds, false, false, 1);
        gsALMBase<real_t> & b = B.solver;
        b.setLength(p.ds);
        b.setSolution(Uk, Lk);
        b.setPrevious(Ukm1, Lkm1);
        if (frozen)
            b.setFrozenScaling(phi);
        real_t dL = 0;
        for (index_t j = 1; j <= 2; ++j)
        {
            const gsStatus st = b.step();
            facadeGateRow(ref[k + j], meta, st, b.solutionL(), b.solutionU().norm(), b.numIterations());
            dL = math::max(dL, math::abs(b.solutionL() - ref[k + j].L));
        }
        if (frozen)
        {
            // The imposed value is stored by the setter and never recomputed
            // while frozen.
            CHECK_EQUAL(phi, b.frozenScaling());
        }

        // Without the frozen scaling the restarted run freezes its own, taken at the
        // restart point, which differs from that of the run it continues
        real_t dLfree = 0;
        if (frozen)
        {
            T1Setup<S> C(p.ds, false, false, 1);
            gsALMBase<real_t> & c = C.solver;
            c.setLength(p.ds);
            c.setSolution(Uk, Lk);
            c.setPrevious(Ukm1, Lkm1);
            CHECK(c.step() == gsStatus::Success);
            CHECK(c.hasFrozenScaling());
            const real_t own = t1TangentPhi(C.truss, C.F, Uk);
            CHECK_CLOSE(own, c.frozenScaling(), 1e-10*own);
            CHECK(c.frozenScaling() != phi);
            dLfree = math::abs(c.solutionL() - ref[k + 1].L);
        }
        gsInfo << "Facade apalm preset " << int(preset) << " window " << k << ": max |lambda - reference| over 2 steps " << dL;
        if (frozen)
            gsInfo << ", first step without the frozen scaling " << dLfree;
        gsInfo << "\n";
    }
    } // anonymous namespace

    /// A fresh solver restarted with setLength, setSolution and setPrevious (and
    /// the frozen scaling of the run that produced the point) continues the
    /// recorded path for two rows. Without the frozen scaling, consistent
    /// Crisfield freezes its own scaling at the restart point, which differs
    /// (see facadeApalm). The restart window is k = 4 for load control and k = 22,
    /// behind the limit point, for the arc-length presets. The reference is rows
    /// k+1 and k+2 of the A0_Q0 recordings in gsStage0TrussReferences.h, gated
    /// by the row gate (1e-8 relative, as in t1Gate). The own scaling is
    /// compared with t1TangentPhi to 1e-10 phi: t1TangentPhi solves K u_t = F
    /// densely with partial-pivot LU, a different linear solve from the
    /// solver's, so the two agree to round-off times the conditioning of K at the
    /// restart point, and 1e-10 is a margin over that.
    TEST(Facade_apalm_sequence)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        facadeApalm<gsALMLoadControl<real_t> >(LoadControl, T1_LoadControl_A0_Q0, T1_LoadControl_A0_Q0_meta, 4, false);
        facadeApalm<gsALMRiks<real_t> >(Riks, T1_Riks_A0_Q0, T1_Riks_A0_Q0_meta, 22, true);
        facadeApalm<gsALMCrisfield<real_t> >(Crisfield, T1_Crisfield_A0_Q0, T1_Crisfield_A0_Q0_meta, 22, true);
        facadeApalm<gsALMConsistentCrisfield<real_t> >(ConsistentCrisfield, T1_ConsistentCrisfield_A0_Q0,
                                                       T1_ConsistentCrisfield_A0_Q0_meta, 22, true);
    }

    // ---- one factorization per Jacobian ---------------------------------

    namespace
    {
    /// A preset that exposes its driver
    template<class P>
    class FacadeProbe : public P
    {
    public:
        template<class A, class B, class V>
        FacadeProbe(A & J, B & R, V & F) : P(J, R, F) { }
        using P::driver;
    };

    /// On the preset path every Jacobian assembly is followed by exactly one
    /// factorization of the driver's tangent solver, also when the stability
    /// is evaluated, in full Newton and in Quasi mode. Only this solver is
    /// counted: a refactorization by another solver (the one behind
    /// computeStability(false) when no committed tangent is held) is not visible here.
    template<class S>
    void facadeFactorizations(const T1Preset preset, const index_t bif, const bool quasi)
    {
        const T1Params p = t1Params(preset, false, quasi);
        FacadeSetup<S> s(p.ds, quasi, bif);
        const index_t jac0 = s.count;
        const index_t fact0 = s.solver.driver().linearSolver().numFactorizations();
        index_t ok = 0;
        for (index_t k = 0; k < p.N; ++k)
        {
            if (s.solver.step() != gsStatus::Success)
                break;
            ++ok;
        }
        const index_t jac  = s.count - jac0;
        const index_t fact = s.solver.driver().linearSolver().numFactorizations() - fact0;
        CHECK(jac > 0);
        CHECK(ok >= 3);
        CHECK_EQUAL(jac, fact);
        gsInfo << "Facade factorizations preset " << int(preset) << (bif == 0 ? " Determinant" : " Eigenvalue")
               << (quasi ? " Quasi" : "") << ": " << ok << " steps, " << jac << " Jacobians, " << fact << " factorizations\n";
    }

    template<template<class> class W>
    void facadeFactorizationsAll()
    {
        for (index_t bif = 0; bif < 2; ++bif)
            for (index_t q = 0; q < 2; ++q)
            {
                facadeFactorizations<W<gsALMLoadControl<real_t> > >(LoadControl, bif, q == 1);
                facadeFactorizations<W<gsALMRiks<real_t> > >(Riks, bif, q == 1);
                facadeFactorizations<W<gsALMCrisfield<real_t> > >(Crisfield, bif, q == 1);
                facadeFactorizations<W<gsALMConsistentCrisfield<real_t> > >(ConsistentCrisfield, bif, q == 1);
            }
    }
    } // anonymous namespace

    /// Each Jacobian assembly is followed by exactly one factorization of the
    /// driver's tangent solver, for all four presets, both BifurcationMethods
    /// (Determinant, Eigenvalue) and full Newton and Quasi (see
    /// facadeFactorizations). The reference is a Jacobian functor that counts
    /// its calls (FacadeSetup) against the driver's numFactorizations(); the
    /// integer counts are compared exactly.
    TEST(Facade_one_factorization_per_jacobian)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        facadeFactorizationsAll<FacadeProbe>();
    }

    // ---- stability at the committed point -------------------------------

    namespace
    {
    /// After every accepted step the stored indicator and sign equal those of a
    /// fresh evaluation at the committed point, exactly. The stability of the
    /// last Newton iterate's tangent differs from it by ~1e-11 in full Newton
    /// and ~1e-2 in Quasi mode, so a tolerance would miss the first.
    template<class S>
    void facadeStoredFresh(const index_t bif, const bool quasi)
    {
        FacadeSetup<S> s(0.05, quasi, bif);
        gsALMBase<real_t> & base = s.solver;
        index_t ok = 0, nStable = 0, nUnstable = 0;
        real_t worst = 0;
        for (index_t k = 0; k < 40; ++k)
        {
            const gsStatus st = base.step();
            CHECK(st == gsStatus::Success);
            if (st != gsStatus::Success)
                break;
            ++ok;
            const real_t ind = base.indicator();
            const bool stable = base.isStable();
            CHECK(base.computeStability(true) == gsStatus::Success);
            // The stored indicator and the fresh evaluation run the same stability
            // computation at the same committed point, so the bits agree.
            CHECK_EQUAL(ind, base.indicator());
            CHECK_EQUAL(stable, base.isStable());
            worst = math::max(worst, math::abs(ind - base.indicator()));
            (stable ? nStable : nUnstable)++;
        }
        CHECK(ok >= 30);
        CHECK(nStable >= 3);
        CHECK(nUnstable >= 3);
        gsInfo << "Facade stored vs fresh" << (bif == 0 ? " Determinant" : " Eigenvalue") << (quasi ? " Quasi" : "")
               << ": " << ok << " steps, " << nStable << " stable, " << nUnstable << " unstable, max |stored - fresh| "
               << worst << "\n";
    }

    /// The tangent of an explicit stability or bifurcation evaluation is assembled
    /// at the committed point, load factor solutionL() and state solutionU(), not
    /// at the load factor of a trial increment. The legacy operators ignore the
    /// load factor, so this runs on a caller's problem that records it.
    template<class S>
    void facadeTangentLoadFactor()
    {
        FacadeTrussRig rig;
        S solver(rig.P, rig.space);
        gsOptionList opts = solver.options();
        opts.setReal("Length", 0.05);
        opts.setSwitch("AdaptiveLength", false);
        opts.setReal("TolF", T1_tol);
        opts.setReal("TolU", T1_tol);
        solver.setOptions(opts);
        solver.initialize();
        gsALMBase<real_t> & base = solver;

        real_t Lmax = 0;
        index_t evaluations = 0;
        for (index_t k = 0; k < 25; ++k)
        {
            CHECK(base.step() == gsStatus::Success);
            CHECK(base.solutionDL() != 0);
            Lmax = math::max(Lmax, base.solutionL());
            for (index_t pass = 0; pass < 2; ++pass)
            {
                rig.jacLambda.clear();
                rig.jacState.clear();
                if (pass == 0)
                    base.computeStability(true);
                else
                    base.isBifurcation(true);
                CHECK(!rig.jacLambda.empty());
                CHECK_EQUAL(rig.jacLambda.size(), rig.jacState.size());
                for (size_t i = 0; i < rig.jacLambda.size() && i < rig.jacState.size(); ++i)
                {
                    // The operators receive solutionL() and solutionU() themselves; the recorded
                    // values are copies with no arithmetic in between.
                    CHECK(rig.jacLambda[i] == base.solutionL());
                    CHECK_EQUAL(base.solutionU().size(), rig.jacState[i].size());
                    CHECK((rig.jacState[i] - base.solutionU()).norm() == 0);
                    ++evaluations;
                }
            }
        }
        CHECK(base.solutionL() < Lmax);
        gsInfo << "Facade tangent load factor: " << evaluations << " tangents at the committed point, lambda "
               << base.solutionL() << " behind the limit load " << Lmax << "\n";
    }
    } // anonymous namespace

    /// After every accepted step the stored stability indicator and sign equal a
    /// fresh evaluation at the committed point, exactly (see facadeStoredFresh:
    /// a tolerance would miss the difference of about 1e-11 to the last Newton
    /// iterate). An explicit stability or bifurcation evaluation assembles the
    /// tangent at (solutionL(), solutionU()) (see facadeTangentLoadFactor). The
    /// reference is the solver's own fresh evaluation, and the load factor and
    /// state recorded by FacadeTrussRig. The comparisons are exact by design.
    TEST(Facade_stability_at_committed_point)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        for (index_t bif = 0; bif < 2; ++bif)
            for (index_t q = 0; q < 2; ++q)
            {
                facadeStoredFresh<gsALMRiks<real_t> >(bif, q == 1);
                facadeStoredFresh<gsALMCrisfield<real_t> >(bif, q == 1);
            }
        facadeTangentLoadFactor<gsALMRiks<real_t> >();
    }

    // ---- stability after switchBranch and setSolution --------------------

    namespace
    {
    /// After a branch switch the stored stability is unknown: no change is
    /// reported right after the switch, nor by the first step after it, whose
    /// accepted value only seeds the stored one. The premises that make both
    /// checks able to fail are asserted: the step that finds the change leaves a
    /// stored pair (unstable, stable); the point of the switch is stable, so a
    /// previous stability taken from it would report a change; the first step
    /// after the switch ends unstable.
    template<class S>
    void facadeSwitchBranch(const index_t bif)
    {
        FacadeSetup<S> s(0.05, false, bif);
        gsALMBase<real_t> & base = s.solver;

        gsVector<real_t> Uold;
        real_t Lold = 0;
        bool found = false;
        for (index_t k = 0; k < 40 && !found; ++k)
        {
            Uold = base.solutionU();
            Lold = base.solutionL();
            const gsStatus st = base.step();
            CHECK(st == gsStatus::Success);
            if (st != gsStatus::Success)
                break;
            found = base.stabilityChange();
        }
        CHECK(found);
        // the step that found the change ended unstable, after a stable step
        CHECK(base.stabilityChange());
        CHECK(!base.isStable());

        // the branch switch needs the eigenvector estimate that isBifurcation(true) stores;
        // storing it leaves the reported change in place
        base.isBifurcation(true);
        CHECK(base.stabilityChange());

        base.computeSingularPoint(Uold, Lold, true, false, false);
        CHECK(!base.stabilityChange());
        CHECK(!base.isStable());

        // the point of the switch itself is stable: a previous stability taken from it
        // would report a change in the first step after the switch
        {
            FacadeSetup<S> f(0.05, false, bif);
            f.solver.setSolution(base.solutionU(), base.solutionL());
            CHECK(f.solver.isStable());
        }

        CHECK(base.step() == gsStatus::Success);
        // the first step after the switch ends unstable, so a change would be reported
        // if the previous stability were known
        CHECK(!base.isStable());
        CHECK(!base.stabilityChange());
        gsInfo << "Facade switchBranch" << (bif == 0 ? " Determinant" : " Eigenvalue")
               << ": premises hold, no change reported after the switch or in the first step after it\n";
    }

    /// setSolution on an initialized solver evaluates the stability once at
    /// the set point (one Jacobian assembly), stored as the previous stability of
    /// the next step: a job set to just before a stability change reports the
    /// change in its first step, also when the solver was beyond it before.
    template<class S>
    void facadeSetSolution(const index_t bif)
    {
        FacadeSetup<S> A(0.05, false, bif);
        gsALMBase<real_t> & a = A.solver;
        std::vector<gsVector<real_t> > Us;
        std::vector<real_t> Ls;
        Us.push_back(a.solutionU());
        Ls.push_back(a.solutionL());
        index_t j = -1;
        for (index_t k = 0; k < 40 && j < 0; ++k)
        {
            CHECK(a.step() == gsStatus::Success);
            Us.push_back(a.solutionU());
            Ls.push_back(a.solutionL());
            if (a.stabilityChange())
                j = k + 1;
        }
        CHECK(j >= 2);
        if (j < 2)
            return;
        for (index_t k = 0; k < 3; ++k)
        {
            CHECK(a.step() == gsStatus::Success);
            Us.push_back(a.solutionU());
            Ls.push_back(a.solutionL());
        }

        // (a) stored == fresh, with a single assembly
        {
            FacadeSetup<S> B(0.05, false, bif);
            gsALMBase<real_t> & b = B.solver;
            CHECK(b.isStable());
            const index_t c0 = B.count;
            b.setSolution(Us[j + 3], Ls[j + 3]);
            CHECK_EQUAL(1, B.count - c0);
            CHECK(!b.isStable());
            CHECK(!b.stabilityChange());
            const real_t ind = b.indicator();
            b.computeStability(true);
            // The stored indicator and the fresh evaluation run the same stability
            // computation at the same committed point, so the bits agree.
            CHECK_EQUAL(ind, b.indicator());
        }

        // (b) a solver beyond the change, set back to just before it
        CHECK(!a.isStable());
        a.setSolution(Us[j - 1], Ls[j - 1]);
        a.setPrevious(Us[j - 2], Ls[j - 2]);
        CHECK(a.isStable());
        CHECK(a.step() == gsStatus::Success);
        CHECK(a.stabilityChange());
        CHECK(!a.isStable());
        gsInfo << "Facade setSolution" << (bif == 0 ? " Determinant" : " Eigenvalue")
               << ": change found at step " << j << ", reported again by the first step of the restarted job\n";
    }
    } // anonymous namespace

    /// After a branch switch the stored stability is unknown: no change is
    /// reported right after the switch or by the first step after it. The
    /// premises that make the check able to fail are asserted (see
    /// facadeSwitchBranch). Run for Riks with BifurcationMethod 0
    /// (Determinant) and 1 (Eigenvalue). The expectations are behavioural and
    /// the premises come from the solver's own stability at the recorded
    /// points; there is no numerical tolerance.
    TEST(Facade_no_change_after_switchBranch)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        facadeSwitchBranch<gsALMRiks<real_t> >(0);
        facadeSwitchBranch<gsALMRiks<real_t> >(1);
    }

    /// setSolution evaluates the stability once at the set point, with one
    /// Jacobian assembly. A job set back to just before a stability change
    /// reports the change in its first step (see facadeSetSolution). Run for
    /// Riks with both BifurcationMethods. The change step is found by the same
    /// solver's own run; the comparisons are exact (one assembly, and the
    /// stored value equals a fresh one).
    TEST(Facade_setSolution_evaluates_stability)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        facadeSetSolution<gsALMRiks<real_t> >(0);
        facadeSetSolution<gsALMRiks<real_t> >(1);
    }

    // ---- frozen scaling of consistent Crisfield --------------------------

    namespace
    {
    /// initialize() starts a new run and forgets a frozen scaling, also one set
    /// before it, so the run freezes its own at its first step; the setter
    /// rejects values that are not positive and finite
    template<class S>
    void facadeFrozenScalingReset()
    {
        T1Setup<S> A(0.05, false, false, 1);
        gsALMBase<real_t> & b = A.solver;
        const real_t phi0 = t1TangentPhi(A.truss, A.F, gsVector<real_t>::Zero(2));
        const real_t q = real_t(1.5)*phi0;
        b.setFrozenScaling(q);
        b.applyOptions();
        CHECK(b.hasFrozenScaling());
        // applyOptions() does not reset the frozen scaling, so the getter
        // returns the stored setter value.
        CHECK_EQUAL(q, b.frozenScaling());
        b.initialize();
        CHECK(!b.hasFrozenScaling());
        // initialize() resets the frozen scaling to the literal 0.
        CHECK_EQUAL(real_t(0), b.frozenScaling());
        CHECK(b.step() == gsStatus::Success);
        CHECK_CLOSE(phi0, b.frozenScaling(), 1e-10*phi0);

        T1Setup<S> B(0.05, false, false, 1);
        gsALMBase<real_t> & c = B.solver;
        c.setFrozenScaling(q);
        c.initialize();
        CHECK(!c.hasFrozenScaling());

        CHECK_THROW(c.setFrozenScaling(0), std::runtime_error);
        CHECK_THROW(c.setFrozenScaling(-1), std::runtime_error);
        CHECK_THROW(c.setFrozenScaling(std::numeric_limits<real_t>::quiet_NaN()), std::runtime_error);
        CHECK_THROW(c.setFrozenScaling(std::numeric_limits<real_t>::infinity()), std::runtime_error);
        CHECK(!c.hasFrozenScaling());
    }
    } // anonymous namespace

    /// applyOptions() keeps an imposed frozen scaling and initialize() drops it
    /// (also one set before it), so the run freezes its own at the first step;
    /// the setter rejects values that are zero, negative or non-finite (see
    /// facadeFrozenScalingReset). The reference for the own scaling is
    /// t1TangentPhi at U = 0 (the dense tangent ratio |K^-1 F|/|F|), compared to
    /// 1e-10 phi0: a margin over round-off times the conditioning of K, since
    /// t1TangentPhi uses a different linear solve from the solver's.
    TEST(Facade_CC_frozen_scaling_reset_and_guards)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        facadeFrozenScalingReset<gsALMConsistentCrisfield<real_t> >();
    }

    // ---- fallback roots of the Crisfield constraint ----------------------

    namespace
    {
    /// Crisfield preset that exposes the root counters of its constraint
    class FacadeCris : public gsALMCrisfield<real_t>
    {
    public:
        template<class A, class B, class V>
        FacadeCris(A & J, B & R, V & F) : gsALMCrisfield<real_t>(J, R, F) { }
        index_t numModified()   const { return this->m_cris->numModifiedRoots(); }
        index_t numSimplified() const { return this->m_cris->numSimplifiedRoots(); }
        gsCrisfieldConstraint<real_t>::Root lastRoot() const { return this->m_cris->lastRoot(); }
    };

    /// The Crisfield constraint on the driver directly, with the acceptance gate
    /// and the settings the preset maps its options to
    struct FacadeDirectCris
    {
        FacadeTrussRig rig;
        memory::shared_ptr<gsCrisfieldConstraint<real_t> > cris;
        gsContinuationDriver<real_t> drv;

        FacadeDirectCris(real_t ds, real_t scaling, real_t tol)
        : rig(), cris(new gsCrisfieldConstraint<real_t>()), drv(rig.P, rig.space)
        {
            cris->setScaling(scaling);
            cris->setAngleMethod(0);
            cris->setRelaxation(1);
            drv.setConstraint(cris);
            drv.setTest(gsConvergenceTest<real_t>::makeArcLengthGate(tol, tol, 1e-6, 100));
            drv.controller().setLength(ds);
            drv.controller().setAdaptive(false, 4);
            drv.corrector().setQuasi(false, -1);
            drv.corrector().setRelaxation(1);
            drv.linearSolver().setSolver("SimplicialLDLT");
            drv.setup();
        }
    };

    /// |g|/s^2 of the accepted increment of the last step
    real_t facadeConstraintResidual(gsALMBase<real_t> & b)
    {
        const real_t s = b.getLength();
        const real_t d = b.distance(b.solutionDU(), b.solutionDL());
        return math::abs(d*d - s*s)/(s*s);
    }

    /// Steps the preset and the constraint run directly on the driver in
    /// parallel, at most \a n steps, until the preset has taken the fallback root
    /// \a modified (modified eta) or simplified for the first time; their trajectories,
    /// iteration counts and root counters agree bitwise. Returns the index of that
    /// step (-1 if none), with the preset left on it.
    template<class S>
    index_t facadeCrisfieldRoots(S & solver, FacadeDirectCris & direct, const index_t n, const bool modified)
    {
        index_t first = -1;
        for (index_t k = 0; k < n && first < 0; ++k)
        {
            const index_t before = modified ? solver.numModified() : solver.numSimplified();
            const gsStatus st = solver.step();
            const gsStatus sd = direct.drv.step();
            CHECK(st == gsStatus::Success);
            CHECK(sd == st);
            CHECK_EQUAL(direct.drv.numIterations(), solver.numIterations());
            // The preset runs the same driver, constraint, gate and linear solver
            // with the same settings on the same input, so the operations, and
            // hence the bits, are identical.
            CHECK_EQUAL(direct.drv.lambda(), solver.solutionL());
            CHECK_EQUAL(solver.solutionU().size(), direct.rig.space.committed().size());
            CHECK((solver.solutionU() - direct.rig.space.committed()).norm() == 0);
            CHECK_EQUAL(direct.cris->numModifiedRoots(), solver.numModified());
            CHECK_EQUAL(direct.cris->numSimplifiedRoots(), solver.numSimplified());
            if ((modified ? solver.numModified() : solver.numSimplified()) > before)
                first = k;
        }
        return first;
    }

    /// Scaling 2 with a long first step makes the discriminant of the corrector
    /// quadratic negative, and the modified-eta double root (Lam and Morley) is
    /// taken; the step still converges onto the arc.
    template<class S>
    void facadeCrisfieldModifiedRoot()
    {
        const real_t ds = 1.2;
        FacadeSetup<S> s(ds, false, 1, T1_tol, [](gsOptionList & o) { o.setReal("Scaling", 2); });
        FacadeDirectCris direct(ds, 2, T1_tol);
        const index_t step = facadeCrisfieldRoots(s.solver, direct, 1, true);
        CHECK_EQUAL(0, step);
        CHECK(s.solver.numModified() > 0);
        CHECK_EQUAL(0, s.solver.numSimplified());
        CHECK(s.solver.numIterations() > 1);
        const real_t g = facadeConstraintResidual(s.solver);
        CHECK(g <= 1e-6);
        gsInfo << "Facade Crisfield modified root: " << s.solver.numModified() << " modified root(s) in "
               << s.solver.numIterations() << " iterations, |g|/s^2 of the end point " << g << "\n";
    }

    /// Automatic scaling, a step of 1.6 and acceptance tolerances of 10: the
    /// step is accepted after the first corrector update, whose negative
    /// discriminant (no modified eta exists) makes the simplified rescaling of
    /// the Newton point onto the arc the last correction, so the end point lies
    /// on the arc to round-off.
    template<class S>
    void facadeCrisfieldSimplifiedRoot()
    {
        const real_t ds = 1.6;
        FacadeSetup<S> s(ds, false, 1, 10);
        FacadeDirectCris direct(ds, -1, 10);
        const index_t step = facadeCrisfieldRoots(s.solver, direct, 8, false);
        CHECK(step >= 0);
        CHECK_EQUAL(1, s.solver.numSimplified());
        CHECK_EQUAL(0, s.solver.numModified());
        CHECK_EQUAL(1, s.solver.numIterations());
        CHECK(s.solver.lastRoot() == gsCrisfieldConstraint<real_t>::Root::Simplified);
        const real_t g = facadeConstraintResidual(s.solver);
        CHECK(g <= 1e-12);
        gsInfo << "Facade Crisfield simplified root: step " << step << ", " << s.solver.numSimplified()
               << " simplified root(s), |g|/s^2 of the end point " << g << "\n";
    }
    } // anonymous namespace

    /// Scaling 2 with a first step of 1.2 makes the discriminant of the
    /// corrector quadratic negative, so the modified-eta double root is taken.
    /// The preset agrees bitwise with gsCrisfieldConstraint run directly on
    /// gsContinuationDriver, and the end point lies on the arc (see
    /// facadeCrisfieldModifiedRoot and facadeCrisfieldRoots). The reference is
    /// FacadeDirectCris, which uses the same constraint, acceptance gate and
    /// solver settings the preset maps its options to, so equality is bitwise
    /// by the same code path. The bound g <= 1e-6 is the ConstraintTol of the
    /// acceptance gate (makeArcLengthGate(tol, tol, 1e-6, 100) in
    /// FacadeDirectCris).
    TEST(Facade_Crisfield_modified_root)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        facadeCrisfieldModifiedRoot<FacadeCris>();
    }

    /// Automatic scaling, a step of 1.6 and acceptance tolerances of 10: the
    /// first corrector update has a negative discriminant with no modified eta,
    /// so the simplified rescaling onto the arc is the last correction (see
    /// facadeCrisfieldSimplifiedRoot). The reference is FacadeDirectCris as for
    /// the modified root. The bound g <= 1e-12 is a margin: the simplified
    /// rescaling projects onto the arc, so only round-off remains.
    TEST(Facade_Crisfield_simplified_root)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        facadeCrisfieldSimplifiedRoot<FacadeCris>();
    }

    // ------------------------------------------------------------------
    // State spaces whose exported vector is not the plain state.
    // ------------------------------------------------------------------

    namespace
    {
    /// The marker of the augmented export: a nonlinear function of the state, so
    /// that an affine combination (1-t) Ua + t Ub of two exported vectors, whose
    /// marker entry is the same combination of the markers, differs from the
    /// marker of the combined state by t(1-t)(a0-b0)(a1-b1)
    real_t augMarker(const gsVector<real_t> & u)
    {
        return real_t(7) + u(0)*u(1);
    }

    /// The exported vector [u; augMarker(u)] of the state u
    gsVector<real_t> augExport(const gsVector<real_t> & u)
    {
        gsVector<real_t> U(3);
        U.head(2) = u;
        U(2) = augMarker(u);
        return U;
    }

    /// True iff U has the layout of an exported vector: size 3 and a marker
    /// that is exactly the one of its head
    bool augValid(const gsVector<real_t> & U)
    {
        return U.size() == 3 && U(2) == augMarker(U.head(2));
    }

    /// The state space of a plain vector space \a in with an augmented export
    /// [u; augMarker(u)]: state operations are forwarded, and import and
    /// difference accept only vectors with a consistent marker. The space is not
    /// vector-like, so a facade that does arithmetic on exported vectors is caught
    /// by the validation instead of passing silently.
    gsFunctionalStateSpace<real_t> augSpace(gsVectorStateSpace<real_t> & in)
    {
        typedef gsVector<real_t> Vec;
        return gsStateSpace<real_t>::fromOps(2,
            [&in](const Vec & d, real_t s) { return in.apply(d, s); },
            [&in]() { return in.commit(); },
            [&in]() { return in.rollback(); },
            [&in](Vec & U) { Vec u; in.exportWorking(u); U = augExport(u); return true; },
            [&in](const Vec & U)
            {
                if (!augValid(U)) return false;
                const Vec h = U.head(2);
                return in.importCommitted(h);
            },
            [&in](Vec & x) { return in.magnitude(x); },
            false,
            [](const Vec &, gsSparseMatrix<real_t> &) { return true; },
            [](const Vec & a, const Vec & b, Vec & d)
            {
                if (!augValid(a) || !augValid(b)) return false;
                d = a.head(2) - b.head(2);
                return true;
            });
    }

    /// Two trusses with the same solver S: A on a plain vector space, B behind
    /// the augmented space. Both get the same options (fixed arc length 0.1,
    /// TolF = TolU = T1_tol) and are initialized.
    template<class S>
    struct AugPair
    {
        FacadeTrussRig rigA, rigB;
        gsFunctionalStateSpace<real_t> augB;
        S A, B;

        AugPair()
        : rigA(), rigB(), augB(augSpace(rigB.space)), A(rigA.P, rigA.space), B(rigB.P, augB)
        {
            gsALMBase<real_t> * both[2] = { &A, &B };
            for (index_t i = 0; i < 2; ++i)
            {
                gsOptionList opts = both[i]->options();
                opts.setReal("Length", 0.1);
                opts.setSwitch("AdaptiveLength", false);
                opts.setReal("TolF", T1_tol);
                opts.setReal("TolU", T1_tol);
                both[i]->setOptions(opts);
                both[i]->initialize();
            }
        }
    };

    /// B's state is the state of A bitwise, B's exported vector is a valid
    /// augmented one, and load factor and iteration count agree exactly
    bool augSame(const gsALMBase<real_t> & A, const gsALMBase<real_t> & B)
    {
        const gsVector<real_t> ua = A.solutionU();
        const gsVector<real_t> ub = B.solutionU();
        return ua.size() == 2 && augValid(ub)
            && ua(0) == ub(0) && ua(1) == ub(1)
            && A.solutionL() == B.solutionL()
            && A.numIterations() == B.numIterations();
    }

    /// Four ALM steps agree between the plain and the augmented space: same
    /// status, same state, load factor and iteration count, after every step
    template<class S>
    void augSteps()
    {
        AugPair<S> p;
        CHECK(augSame(p.A, p.B));
        for (index_t k = 0; k < 4; ++k)
        {
            const gsStatus sa = p.A.step();
            const gsStatus sb = p.B.step();
            CHECK(sa == gsStatus::Success);
            CHECK(sa == sb);
            CHECK(augSame(p.A, p.B));
        }
    }

    /// Restarting from a point and its predecessor (setSolution, setPrevious,
    /// setLength) and from an initial guess (setInitialGuess) gives the same
    /// continuation on both spaces
    template<class S>
    void augRestartAndGuess()
    {
        AugPair<S> p;
        for (index_t k = 0; k < 3; ++k) { p.A.step(); p.B.step(); }
        const gsVector<real_t> Us[2] = { p.A.solutionU(), p.B.solutionU() };
        const real_t L = p.A.solutionL();

        // the previous point is the one after the first step of a fresh pair
        gsVector<real_t> Uprev[2];
        real_t Lprev = 0;
        {
            AugPair<S> q;
            q.A.step(); q.B.step();
            Uprev[0] = q.A.solutionU(); Uprev[1] = q.B.solutionU(); Lprev = q.A.solutionL();
        }
        CHECK(augValid(Uprev[1]));

        gsALMBase<real_t> * both[2] = { &p.A, &p.B };
        for (index_t i = 0; i < 2; ++i)
        {
            both[i]->setLength(0.05);
            both[i]->setSolution(Us[i], L);
            both[i]->setPrevious(Uprev[i], Lprev);
        }
        CHECK(augSame(p.A, p.B));
        CHECK(p.A.step() == gsStatus::Success);
        CHECK(p.B.step() == gsStatus::Success);
        CHECK(augSame(p.A, p.B));

        // the guess is the fifth point of a third run, ahead of the current one
        AugPair<S> r;
        for (index_t k = 0; k < 5; ++k) { r.A.step(); r.B.step(); }
        const gsVector<real_t> Ug[2] = { r.A.solutionU(), r.B.solutionU() };
        const real_t Lg = r.A.solutionL();
        for (index_t i = 0; i < 2; ++i)
            both[i]->setInitialGuess(Ug[i], Lg);
        CHECK(p.A.step() == gsStatus::Success);
        CHECK(p.B.step() == gsStatus::Success);
        CHECK(augSame(p.A, p.B));
    }

    /// After a few steps the bifurcation test gives the same answer and a branch
    /// switch lands on the same point; the next step agrees as well
    template<class S>
    void augBifurcationSwitch()
    {
        AugPair<S> p;
        for (index_t k = 0; k < 3; ++k) { p.A.step(); p.B.step(); }
        const bool ba = p.A.isBifurcation(true);
        const bool bb = p.B.isBifurcation(true);
        CHECK_EQUAL(ba, bb);
        p.A.switchBranch();
        p.B.switchBranch();
        const gsVector<real_t> ua = p.A.solutionU(), ub = p.B.solutionU();
        CHECK(ua.allFinite());
        // A and B run the same operations on the same inputs (the augmented space only
        // wraps the state vector), so the bits agree.
        CHECK(ua(0) == ub(0) && ua(1) == ub(1) && augValid(ub));
        CHECK(p.A.solutionL() == p.B.solutionL());
        const gsStatus sa = p.A.step();
        const gsStatus sb = p.B.step();
        CHECK(sa == sb);
        CHECK(augSame(p.A, p.B));
    }

    /// Serial gsAPALM (two levels, two sub-intervals) on the plain and on the
    /// augmented space returns the same flat solutions and times; every
    /// exported vector of B carries a valid marker
    template<class S>
    void augApalm()
    {
        AugPair<S> p;
        typedef std::pair<gsVector<real_t>, real_t> sol_t;
        gsAPALMData<real_t, sol_t> dataA, dataB;
        dataA.options().setInt("MaxLevel", 1); dataA.options().setInt("Verbose", 0);
        dataB.options().setInt("MaxLevel", 1); dataB.options().setInt("Verbose", 0);
        gsAPALM<real_t> apA(&p.A, dataA), apB(&p.B, dataB);
        apA.options().setInt("SubIntervals", 2);
        apB.options().setInt("SubIntervals", 2);
        apA.initialize();
        apB.initialize();
        apA.solve(6);
        apB.solve(6);
        const std::vector<sol_t> sa = apA.getFlatSolutions();
        const std::vector<sol_t> sb = apB.getFlatSolutions();
        const std::vector<real_t> ta = apA.getFlatTimes();
        const std::vector<real_t> tb = apB.getFlatTimes();
        CHECK(sa.size() > 1);
        CHECK_EQUAL(sa.size(), sb.size());
        CHECK_EQUAL(ta.size(), tb.size());
        for (size_t i = 0; i < sa.size() && i < sb.size(); ++i)
        {
            CHECK_EQUAL(2, sa[i].first.size());
            CHECK(augValid(sb[i].first));
            // Plain and augmented space run the same operations on the same inputs, so
            // the flat solutions and their load factors agree bitwise.
            if (sa[i].first.size() == 2 && sb[i].first.size() == 3)
                CHECK(sa[i].first(0) == sb[i].first(0) && sa[i].first(1) == sb[i].first(1));
            CHECK(sa[i].second == sb[i].second);
        }
        // The times come from the same operations on both spaces, so the bits agree.
        for (size_t i = 0; i < ta.size() && i < tb.size(); ++i)
            CHECK(ta[i] == tb[i]);
        gsInfo << "Augmented-space apalm: " << sa.size() << " flat solutions, last time " << ta.back() << "\n";
    }
    } // anonymous namespace

    /// The plain space and the augmented space step identically: the facade only
    /// hands exported vectors only to the space's own import and difference
    TEST(Facade_augmented_space_steps)
    {
        augSteps<gsALMCrisfield<real_t> >();
        augSteps<gsALMRiks<real_t> >();
    }

    /// setSolution, setPrevious, setLength and setInitialGuess given exported
    /// vectors of the augmented space continue the path exactly as on the plain space
    TEST(Facade_augmented_space_restart_and_guess)
    {
        augRestartAndGuess<gsALMCrisfield<real_t> >();
        augRestartAndGuess<gsALMRiks<real_t> >();
    }

    /// solutionDifference forwards to the space's difference: on the augmented
    /// space it equals the plain difference of the heads, and it refuses vectors
    /// that are not exports of that space (a plain 2-vector) without touching
    /// the output. The difference of two identical (finite) states is exactly
    /// zero (gsALMBase::solutionDifference); the vectors compared here differ.
    TEST(Facade_augmented_space_solutionDifference)
    {
        AugPair<gsALMCrisfield<real_t> > p;
        for (index_t k = 0; k < 3; ++k) { p.A.step(); p.B.step(); }
        const gsVector<real_t> a = p.A.solutionU(), b = gsVector<real_t>::Random(2);
        gsVector<real_t> dA, dB;
        CHECK(p.A.solutionDifference(a, b, dA));
        CHECK(p.B.solutionDifference(augExport(a), augExport(b), dB));
        // dA is the plain difference a - b, dB the same subtraction forwarded through
        // the space, so the bits agree.
        CHECK(dA == dB);
        CHECK(dA == a - b);
        const gsVector<real_t> sentinel = gsVector<real_t>::Constant(2, 3.0);
        gsVector<real_t> d = sentinel;
        CHECK(!p.B.solutionDifference(a, b, d));
        // A refused call leaves the output untouched, so d still holds the literal
        // sentinel it was initialised with.
        CHECK(d == sentinel);
    }

    /// The bifurcation test and switchBranch, which move the state by an
    /// eigenvector estimate and a predictor, agree on both spaces
    TEST(Facade_augmented_space_bifurcation_switch)
    {
        augBifurcationSwitch<gsALMCrisfield<real_t> >();
        augBifurcationSwitch<gsALMRiks<real_t> >();
    }

    /// Serial APALM on both spaces gives bitwise equal flat solutions and times
    TEST(Facade_augmented_space_apalm_serial)
    {
        UNITTEST_TIME_CONSTRAINT(800);
        augApalm<gsALMCrisfield<real_t> >();
        augApalm<gsALMRiks<real_t> >();
    }

    /// The marker of the augmented space is nonlinear, so the midpoint of two
    /// distinct exported vectors (an affine combination, as a facade computing
    /// (1-t) Ua + t Ub would form) has a marker that differs from the marker of
    /// its head by (a0-b0)(a1-b1)/4. Both import and difference must refuse it;
    /// with a constant marker they would accept it.
    TEST(Facade_augmented_space_marker_rejects_affine_combination)
    {
        AugPair<gsALMCrisfield<real_t> > p;
        p.A.step(); p.B.step();
        const gsVector<real_t> Ua = p.B.solutionU();
        p.A.step(); p.B.step();
        const gsVector<real_t> Ub = p.B.solutionU();
        CHECK(augValid(Ua));
        CHECK(augValid(Ub));
        // both state components move between the two points, so the marker error is non-zero
        CHECK((Ua(0) - Ub(0))*(Ua(1) - Ub(1)) != 0);

        const gsVector<real_t> M = 0.5*(Ua + Ub);
        CHECK(!augValid(M));
        const gsVector<real_t> before = p.B.solutionU();
        CHECK(!p.augB.importCommitted(M));
        gsVector<real_t> d;
        CHECK(!p.augB.difference(M, Ub, d));
        // an exact export is accepted and the refused import left the state untouched
        CHECK(p.B.solutionU() == before);
        CHECK(p.augB.difference(Ua, Ub, d));
        // The space subtracts the two heads, the same operation as the reference.
        CHECK(d == Ua.head(2) - Ub.head(2));
    }

    // ------------------------------------------------------------------
    // Singular points: computeSingularPoint on the truss limit point.
    // ------------------------------------------------------------------

    namespace
    {
    /// The extended system of the additive formulation that solves for
    /// (U, lambda, V) by block elimination, with the finite-difference point
    /// (U + DeltaU) + eps (V + DeltaV) of a fixed absolute step eps. It is the
    /// bitwise reference for the stock extended iteration on a vector space
    /// when the bordered solve, the relative step and the divergence guard are
    /// switched off.
    template<class S>
    class LegacySingularPoint : public S
    {
    public:
        using S::S;

    protected:
        void _computeSingularPoint(const gsVector<real_t> & U, const real_t & L, bool switchBranch, bool jacobian, bool testPoint) override
        {
            bool test = (testPoint) ? this->_testSingularPoint(jacobian) : true;

            this->m_U = U;
            this->m_L = L;
            if (test)
            {
                bool converged = false;
                if (this->m_SPCompTolB != 0)
                    this->_bisectionSolve(this->m_U, this->m_L, this->m_SPCompTolB);

                converged = this->_extendedSystemSolve(this->m_U, this->m_L, this->m_SPCompTolE);

                if (switchBranch && (converged || this->m_SPfail==1))
                {
                    this->switchBranch();
                    return;
                }

                this->m_stability = this->m_stabilityPrev;
            }
        }

        bool _extendedSystemSolve(const gsVector<real_t> & U, const real_t L, const real_t tol) override
        {
            this->m_numExtendedIterations = 0;
            this->m_U = U;
            this->m_L = L;
            gsInfo<<"Extended iterations --- Starting with U.norm = "<<this->m_U.norm()<<" and L = "<<this->m_L<<"\n";

            this->m_jacMat = this->_computeJacobianAt(this->m_U, this->m_deltaU, this->m_L);
            this->factorizeMatrix(this->m_jacMat);
            this->m_basisResidualKTPhi = (this->m_jacMat*this->m_V).norm();

            this->m_DeltaV = gsVector<real_t>::Zero(this->m_numDof);
            this->m_DeltaU.setZero();
            this->m_DeltaL = 0.0;

            this->m_deltaV = gsVector<real_t>::Zero(this->m_numDof);
            this->m_deltaU.setZero();
            this->m_deltaL = 0.0;
            if (this->m_verbose)
                this->_initOutputExtended();
            for (index_t k = 0; k < this->m_maxIterations; ++k)
            {
                this->m_numExtendedIterations = k + 1;
                this->_extendedSystemIteration();
                this->m_DeltaU += this->m_deltaU;
                this->m_DeltaL += this->m_deltaL;
                this->m_DeltaV += this->m_deltaV;

                this->m_jacMat = this->computeJacobian(this->m_U+this->m_DeltaU, this->m_deltaU);
                this->factorizeMatrix(this->m_jacMat);
                this->m_residueKTPhi = (this->m_jacMat*(this->m_V+this->m_DeltaV)).norm();
                this->m_resVec = this->computeResidual(this->m_U+this->m_DeltaU, this->m_L+this->m_DeltaL);
                this->computeResidualNorms(k == 0);
                if (this->m_verbose)
                    this->_stepOutputExtended();

                if ( this->m_residueKTPhi< tol )
                {
                    this->m_U += this->m_DeltaU;
                    this->m_L += this->m_DeltaL;
                    gsInfo<<"Iterations finished. U.norm() = "<<this->m_U.norm()<<"\t L = "<<this->m_L<<"\n";
                    break;
                }
                if (k == this->m_maxIterations-1)
                {
                    gsInfo<<"Warning: Extended iterations did not converge! \n";
                    if (this->m_SPfail==1)
                    {
                        this->m_U += this->m_DeltaU;
                        this->m_L += this->m_DeltaL;
                        gsInfo<<"Iterations finished; continuing with last solution U.norm() = "<<this->m_U.norm()<<"\t L = "<<this->m_L<<"\n";
                    }
                    else
                    {
                        this->m_DeltaV = gsVector<real_t>::Zero(this->m_numDof);
                        this->m_DeltaU.setZero();
                        this->m_DeltaL = 0.0;

                        this->m_deltaV = gsVector<real_t>::Zero(this->m_numDof);
                        this->m_deltaU.setZero();
                        this->m_deltaL = 0.0;
                        gsInfo<<"Iterations finished. continuing with original solution U.norm() = "<<this->m_U.norm()<<"\t L = "<<this->m_L<<"\n";
                    }
                    return false;
                }
            }
            return true;
        }

        void _extendedSystemIteration() override
        {
            this->m_resVec = this->computeResidual(this->m_U+this->m_DeltaU, this->m_L+this->m_DeltaL);
            this->m_jacMat = this->computeJacobian(this->m_U+this->m_DeltaU, this->m_deltaU);
            this->factorizeMatrix(this->m_jacMat);

            this->m_deltaUt = this->solveSystem(this->m_forcing);
            this->m_deltaUbar = this->solveSystem(-this->m_resVec);

            real_t eps = 1e-8;
            gsSparseMatrix<real_t> jacMatEps = this->computeJacobian((this->m_U+this->m_DeltaU) + eps*(this->m_V+this->m_DeltaV));
            this->m_note += "J";
            gsVector<real_t> h1 = 1/eps * ( jacMatEps * this->m_deltaUt ) - 1/eps * this->m_forcing;
            gsVector<real_t> h2 = this->m_jacMat * (this->m_V+this->m_DeltaV) + 1/eps * ( jacMatEps * this->m_deltaUbar + this->m_resVec );

            this->factorizeMatrix(this->m_jacMat);

            this->m_deltaVt = this->solveSystem(-h1);
            this->m_deltaVbar = this->solveSystem(-h2);

            this->m_deltaL = -( ( (this->m_V+this->m_DeltaV)/(this->m_V+this->m_DeltaV).norm() ).dot(this->m_deltaVbar)  + (this->m_V+this->m_DeltaV).norm() - 1) / ( (this->m_V+this->m_DeltaV)/(this->m_V+this->m_DeltaV).norm() ).dot( this->m_deltaVt );

            this->m_deltaU = this->m_deltaL * this->m_deltaUt + this->m_deltaUbar;

            this->m_deltaV = this->m_deltaL * this->m_deltaVt + this->m_deltaVbar;
        }
    };

    /// True if the two vectors have the same length and the same bytes
    /// (a bitwise comparison: it separates -0 from +0 and compares NaN payloads)
    bool singularBitEqual(const gsVector<real_t> & a, const gsVector<real_t> & b)
    {
        return a.size() == b.size()
            && (a.size() == 0 || std::memcmp(a.data(), b.data(), sizeof(real_t)*static_cast<size_t>(a.size())) == 0);
    }

    /// Steps \a base until the stability changes (at most 40 steps), keeping the
    /// state before the step that finds the change: the point from which
    /// computeSingularPoint locates the limit point of the truss
    bool singularMarch(gsALMBase<real_t> & base, gsVector<real_t> & Uold, real_t & Lold)
    {
        for (index_t k = 0; k < 40; ++k)
        {
            Uold = base.solutionU();
            Lold = base.solutionL();
            const gsStatus st = base.step();
            CHECK(st == gsStatus::Success);
            if (st != gsStatus::Success)
                return false;
            if (base.stabilityChange())
                return true;
        }
        return false;
    }

    /// Truss, a solver of type S in the configuration of FacadeSetup and the
    /// evaluation points of the Jacobian and of the residual, recorded while
    /// \a rec is set. With \a legacy the four options of the extended system
    /// are at the values that reproduce the block-elimination iteration of
    /// LegacySingularPoint; otherwise they are the defaults. With \a nanAfter
    /// >= 0 the residual turns NaN in its first entry from the
    /// (\a nanAfter+1)-th recorded evaluation on.
    template<class S>
    struct SingularRig
    {
        typedef typename gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef typename gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;

        gsStage0Truss<real_t> truss;
        bool                  rec;
        index_t               armedCalls;
        index_t               nanAfter;
        std::vector<gsVector<real_t> >                         jacPts;
        std::vector<std::pair<gsVector<real_t>, real_t> >      resPts;
        Jacobian_t            J;
        ALResidual_t          R;
        gsVector<real_t>      F;
        S                     solver;

        SingularRig(index_t bif, bool legacy, index_t nanAfterCalls = -1)
        : truss(), rec(false), armedCalls(0), nanAfter(nanAfterCalls),
          J([this](gsVector<real_t> const & U, gsSparseMatrix<real_t> & K) -> bool
            {
                if (rec)
                    jacPts.push_back(U);
                return truss.jacobianMatrix(U, K);
            }),
          R([this](gsVector<real_t> const & U, const real_t L, gsVector<real_t> & Rv) -> bool
            {
                if (rec)
                    resPts.push_back(std::make_pair(U, L));
                const bool ok = truss.residual(U, L, Rv);
                if (rec && nanAfter >= 0 && ++armedCalls > nanAfter)
                    Rv(0) = std::numeric_limits<real_t>::quiet_NaN();
                return ok;
            }),
          F(truss.force()), solver(J, R, F)
        {
            gsOptionList opts = solver.options();
            opts.setReal("Length", 0.05);
            opts.setSwitch("AdaptiveLength", false);
            opts.setInt("AdaptiveIterations", 4);
            opts.setSwitch("Quasi", false);
            opts.setReal("TolF", T1_tol);
            opts.setReal("TolU", T1_tol);
            opts.setInt("BifurcationMethod", bif);
            if (legacy)
            {
                opts.setSwitch("SingularPointBordered", false);
                opts.setReal("SingularPointFDStepRelative", 0);
                opts.setReal("SingularPointFDStep", 1e-8);
                opts.setSwitch("SingularPointDivergenceGuard", false);
            }
            solver.setOptions(opts);
            solver.initialize();
        }
    private:
        SingularRig(const SingularRig &);
        SingularRig & operator=(const SingularRig &);
    };
    } // anonymous namespace

    /// With the bordered solve, the relative step and the divergence guard
    /// switched off, the stock extended iteration evaluates the Jacobian and
    /// the residual at bitwise the same points, in the same order, as the
    /// block-elimination iteration of LegacySingularPoint, and returns bitwise
    /// the same point, eigenvector estimate, switched state and next step.
    /// Both runs start from one march, so the premises (same start, a real
    /// limit point, more than one iteration, finite-difference points
    /// among the recorded Jacobian points) are checked.
    /// The switched states and the next steps agree only because the stock
    /// solver classifies the singular point of the truss as a fold (limit
    /// point) and therefore takes the legacy switch, as the probe always does:
    /// the probe overrides _computeSingularPoint and never sets the located
    /// flag. Were the normal-form switch to apply there, the comparison would
    /// no longer hold.
    TEST(Facade_singular_point_legacy_oracle)
    {
        for (index_t bif = 0; bif < 2; ++bif)
        {
            SingularRig<gsALMRiks<real_t> >                         A(bif, true);
            SingularRig<LegacySingularPoint<gsALMRiks<real_t> > >   B(bif, true);

            gsVector<real_t> UA, UB;
            real_t LA = 0, LB = 0;
            CHECK(singularMarch(A.solver, UA, LA));
            CHECK(singularMarch(B.solver, UB, LB));
            CHECK(singularBitEqual(UA, UB));
            // The march runs before computeSingularPoint, whose stock and legacy versions
            // are the only difference between A and B, so the marches are the same
            // operations on the same input and the load factors agree bitwise.
            CHECK(LA == LB);

            // the eigenvector estimate that computeSingularPoint starts from
            CHECK_EQUAL(A.solver.isBifurcation(true), B.solver.isBifurcation(true));

            A.rec = true;
            B.rec = true;
            const gsStatus stA = A.solver.computeSingularPoint(UA, LA, false, false, false);
            const gsStatus stB = B.solver.computeSingularPoint(UB, LB, false, false, false);
            A.rec = false;
            B.rec = false;

            CHECK(stA == stB);
            CHECK_EQUAL(A.solver.numExtendedIterations(), B.solver.numExtendedIterations());
            // at row 0 the increments vanish, so both finite-difference orderings coincide;
            // the comparison only sees a difference from row 1 on
            CHECK(A.solver.numExtendedIterations() >= 3);
            const index_t rows = A.solver.numExtendedIterations();
            // every row evaluates the Jacobian twice (tangent and finite-difference point) and
            // the residual at least once
            CHECK(static_cast<index_t>(A.jacPts.size()) > rows);
            CHECK(static_cast<index_t>(A.resPts.size()) >= rows);

            CHECK_EQUAL(A.jacPts.size(), B.jacPts.size());
            for (size_t k = 0; k < A.jacPts.size() && k < B.jacPts.size(); ++k)
                CHECK(singularBitEqual(A.jacPts[k], B.jacPts[k]));
            CHECK_EQUAL(A.resPts.size(), B.resPts.size());
            for (size_t k = 0; k < A.resPts.size() && k < B.resPts.size(); ++k)
            {
                CHECK(singularBitEqual(A.resPts[k].first, B.resPts[k].first));
                // Both iterations evaluate the residual at bitwise the same points, so the
                // load factor stored with each recorded point is the same value.
                CHECK(A.resPts[k].second == B.resPts[k].second);
            }

            CHECK(singularBitEqual(A.solver.solutionU(), B.solver.solutionU()));
            // With the bordered solve, the relative step and the guard off, the
            // stock iteration repeats the legacy oracle's operations in the same
            // order, so the result is bitwise equal.
            CHECK(A.solver.solutionL() == B.solver.solutionL());
            CHECK(singularBitEqual(A.solver.solutionV(), B.solver.solutionV()));
            // the located point is not the start
            CHECK(A.solver.solutionL() != LA);

            std::ostringstream os;
            os << "Facade singular point legacy oracle, bif " << bif << ": rows = " << rows
               << ", lambda = " << std::setprecision(17) << A.solver.solutionL()
               << ", Jacobian records = " << A.jacPts.size()
               << ", residual records = " << A.resPts.size() << "\n";
            gsInfo << os.str();

            A.solver.switchBranch();
            B.solver.switchBranch();
            CHECK(singularBitEqual(A.solver.solutionU(), B.solver.solutionU()));
            // switchBranch applies the same operations to the bitwise equal states checked
            // above, so the load factors agree exactly.
            CHECK(A.solver.solutionL() == B.solver.solutionL());

            CHECK(A.solver.step() == B.solver.step());
            CHECK(singularBitEqual(A.solver.solutionU(), B.solver.solutionU()));
            // The next step starts from bitwise equal states and runs the same operations,
            // so the load factors agree exactly.
            CHECK(A.solver.solutionL() == B.solver.solutionL());
        }
    }

    /// At the default options the extended iteration finds the limit point of
    /// the truss, whose load factor lambda_max is known in closed form
    /// (gsStage0Truss::lambdaMax), in three rows of the Newton iteration on
    /// the extended system.
    TEST(Facade_singular_point_truss_defaults)
    {
        for (index_t bif = 0; bif < 2; ++bif)
        {
            FacadeSetup<gsALMRiks<real_t> > s(0.05, false, bif);
            gsALMBase<real_t> & b = s.solver;
            gsVector<real_t> Uold;
            real_t Lold = 0;
            CHECK(singularMarch(b, Uold, Lold));
            b.isBifurcation(true);

            const gsStatus st = b.computeSingularPoint(Uold, Lold, false, false, false);
            CHECK(st == gsStatus::Success);
            CHECK(b.numExtendedIterations() <= 3);

            // the exact limit load, and the residual of the equilibrium equations at the result
            CHECK_CLOSE(s.truss.lambdaMax(), b.solutionL(), 1e-9);
            gsVector<real_t> Rv;
            CHECK(s.truss.residual(b.solutionU(), b.solutionL(), Rv));
            CHECK(Rv.norm() <= 1e-10);

            std::ostringstream os;
            os << "Facade singular point truss, bif " << bif << ": rows = " << b.numExtendedIterations()
               << ", lambda = " << std::setprecision(17) << b.solutionL()
               << ", |U| = " << b.solutionU().norm()
               << ", |w - wLimit| = " << math::abs(b.solutionU()[0] - s.truss.wLimit()) << "\n";
            gsInfo << os.str();
        }
    }

    /// computeSingularPoint reports its own iteration count and leaves the
    /// corrector count of the last step alone: with bisection off,
    /// numIterations() read after it is the value it had after the last step(),
    /// and numExtendedIterations() is the number of extended iterations of
    /// the solve. (1) At the defaults the solve converges; the extended count
    /// differs from the step count, so the two cannot be one shared counter.
    /// (2) With MaxIter 2 the extended loop runs its two rows and stops, count 2
    /// (the same count as in Facade_singular_point_failure_modes).
    TEST(Facade_singular_point_keeps_step_iterations)
    {
        // (1) converging solve
        {
            FacadeSetup<gsALMRiks<real_t> > s(0.05, false, 1);
            gsALMBase<real_t> & b = s.solver;
            gsVector<real_t> Uold;
            real_t Lold = 0;
            CHECK(singularMarch(b, Uold, Lold));
            const index_t n = b.numIterations();
            b.isBifurcation(true);
            CHECK_EQUAL(n, b.numIterations());

            const gsStatus st = b.computeSingularPoint(Uold, Lold, false, false, false);
            CHECK(st == gsStatus::Success);
            // The step count survives the extended solve
            CHECK_EQUAL(n, b.numIterations());
            // Three rows at most, as in Facade_singular_point_truss_defaults
            CHECK(b.numExtendedIterations() <= 3);
            // Premise: the two counts differ, so one shared counter would be caught above
            CHECK(b.numExtendedIterations() != n);
            gsInfo << "Facade singular point keeps step iterations: step count " << n
                   << ", extended count " << b.numExtendedIterations() << "\n";
        }

        // (2) the extended loop stops at its row limit
        {
            FacadeSetup<gsALMRiks<real_t> > s(0.05, false, 1);
            gsALMBase<real_t> & b = s.solver;
            gsVector<real_t> Uold;
            real_t Lold = 0;
            CHECK(singularMarch(b, Uold, Lold));
            const index_t n = b.numIterations();
            b.isBifurcation(true);

            // The march needs the default MaxIter, so the limit is set after it
            b.options().setInt("MaxIter", 2);
            b.options().setInt("SingularPointFailure", 0);
            b.applyOptions();
            const gsStatus st = b.computeSingularPoint(Uold, Lold, false, false, false);
            CHECK(st == gsStatus::NotConverged);
            CHECK_EQUAL(2, b.numExtendedIterations());
            CHECK_EQUAL(n, b.numIterations());
            gsInfo << "Facade singular point keeps step iterations, MaxIter 2: step count " << n
                   << ", extended count " << b.numExtendedIterations() << "\n";
        }
    }

    namespace
    {
    /// The preset S, counting the rows of the extended system that are executed.
    /// The count is made by an override of the row itself, so it is independent
    /// of the counter of the solver that the tests compare it with. When \a throwAtRow is the
    /// number of the row being entered (counted from 1; 0 never matches), the row throws before
    /// it does any work.
    template<class S>
    class ExtendedRowProbe : public S
    {
    public:
        using S::S;
        index_t rows = 0;
        index_t throwAtRow = 0;
    protected:
        void _extendedSystemIteration() override
        {
            ++rows;
            if (rows == throwAtRow)
                throw 3;
            S::_extendedSystemIteration();
        }
    };

    /// Truss whose tangent assembly fails while \a failJacobian is set; solver of type S on it
    /// in the configuration of FacadeSetup (arc length 0.05, bifurcation method 1)
    template<class S>
    struct FlagJacobianRig
    {
        typedef typename gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef typename gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;

        gsStage0Truss<real_t> truss;
        bool                  failJacobian;
        Jacobian_t            J;
        ALResidual_t          R;
        gsVector<real_t>      F;
        S                     solver;

        FlagJacobianRig()
        : truss(), failJacobian(false),
          J([this](gsVector<real_t> const & U, gsSparseMatrix<real_t> & K) -> bool
            { return !failJacobian && truss.jacobianMatrix(U, K); }),
          R(truss.alResidual()), F(truss.force()), solver(J, R, F)
        {
            gsOptionList opts = solver.options();
            opts.setReal("Length", 0.05);
            opts.setSwitch("AdaptiveLength", false);
            opts.setInt("AdaptiveIterations", 4);
            opts.setSwitch("Quasi", false);
            opts.setReal("TolF", T1_tol);
            opts.setReal("TolU", T1_tol);
            opts.setInt("BifurcationMethod", 1);
            solver.setOptions(opts);
            solver.initialize();
        }
    private:
        FlagJacobianRig(const FlagJacobianRig &);
        FlagJacobianRig & operator=(const FlagJacobianRig &);
    };
    } // anonymous namespace

    /// numExtendedIterations() is the number of rows of the extended system that
    /// were executed, counted independently by a probe that overrides the row:
    /// 0 before any solve, the number of rows when the solve converges (several
    /// rows at the defaults, exactly one with a tolerance so large that the first
    /// row converges), the row limit when the solve stops there, and 0 again on
    /// entry to a solve that fails before its first row (the previous count must
    /// not survive).
    TEST(Facade_extended_iteration_count_is_rows_executed)
    {
        typedef ExtendedRowProbe<gsALMRiks<real_t> > Probe;

        // (1) before any solve, also after the plain steps of the march
        {
            FacadeSetup<Probe> s(0.05, false, 1);
            CHECK_EQUAL(0, s.solver.numExtendedIterations());
            gsVector<real_t> Uold;
            real_t Lold = 0;
            CHECK(singularMarch(s.solver, Uold, Lold));
            CHECK_EQUAL(0, s.solver.numExtendedIterations());
            CHECK_EQUAL(0, s.solver.rows);
        }

        // (2) defaults: the solve converges after a few rows; the count is the rows executed
        {
            FacadeSetup<Probe> s(0.05, false, 1);
            gsVector<real_t> Uold;
            real_t Lold = 0;
            CHECK(singularMarch(s.solver, Uold, Lold));
            s.solver.isBifurcation(true);
            const gsStatus st = s.solver.computeSingularPoint(Uold, Lold, false, false, false);
            CHECK(st == gsStatus::Success);
            // The truss limit point needs more than one row at the defaults (three at most, see
            // Facade_singular_point_truss_defaults), so a count of 1 would be a different quantity.
            CHECK(s.solver.rows >= 2);
            CHECK_EQUAL(s.solver.rows, s.solver.numExtendedIterations());
            gsInfo << "Facade extended count, defaults: rows " << s.solver.rows << ", count "
                   << s.solver.numExtendedIterations() << "\n";
        }

        // (3) a tolerance of 1e10 on the residual of the eigenvalue equation is met in the first row
        {
            FacadeSetup<Probe> s(0.05, false, 1);
            gsVector<real_t> Uold;
            real_t Lold = 0;
            CHECK(singularMarch(s.solver, Uold, Lold));
            s.solver.isBifurcation(true);
            s.solver.options().setReal("SingularPointComputeTolE", 1e10);
            s.solver.applyOptions();
            const gsStatus st = s.solver.computeSingularPoint(Uold, Lold, false, false, false);
            CHECK(st == gsStatus::Success);
            CHECK_EQUAL(1, s.solver.rows);
            CHECK_EQUAL(1, s.solver.numExtendedIterations());
        }

        // (4) the row limit: two rows, no convergence
        {
            FacadeSetup<Probe> s(0.05, false, 1);
            gsVector<real_t> Uold;
            real_t Lold = 0;
            CHECK(singularMarch(s.solver, Uold, Lold));
            s.solver.isBifurcation(true);
            s.solver.options().setInt("MaxIter", 2);
            s.solver.options().setInt("SingularPointFailure", 0);
            s.solver.applyOptions();
            const gsStatus st = s.solver.computeSingularPoint(Uold, Lold, false, false, false);
            CHECK(st == gsStatus::NotConverged);
            CHECK_EQUAL(2, s.solver.rows);
            CHECK_EQUAL(2, s.solver.numExtendedIterations());
        }

        // (5) reset on entry: after a converging solve the count is positive; a second solve whose
        // first tangent assembly fails (status AssemblyError) executes no row and leaves count 0
        {
            FlagJacobianRig<Probe> s;
            gsVector<real_t> Uold;
            real_t Lold = 0;
            CHECK(singularMarch(s.solver, Uold, Lold));
            s.solver.isBifurcation(true);
            CHECK(s.solver.computeSingularPoint(Uold, Lold, false, false, false) == gsStatus::Success);
            const index_t rowsFirst = s.solver.rows;
            CHECK(rowsFirst >= 2);
            CHECK_EQUAL(rowsFirst, s.solver.numExtendedIterations());

            s.failJacobian = true;
            const gsStatus st = s.solver.computeSingularPoint(Uold, Lold, false, false, false);
            CHECK(st == gsStatus::AssemblyError);
            CHECK_EQUAL(rowsFirst, s.solver.rows);
            CHECK_EQUAL(0, s.solver.numExtendedIterations());
        }
    }

    /// A row of the extended system that is entered and then throws is counted:
    /// numExtendedIterations() is the number of rows entered, not the number completed. The probe
    /// throws on entering its second row; the truss limit point needs at least two rows at the
    /// defaults (block (2) of Facade_extended_iteration_count_is_rows_executed), so the second
    /// row exists, and the exception ends the solve with status SolverError (the code 3 thrown
    /// is caught by computeSingularPoint). The probe's own count of rows entered is the
    /// reference; both are integers, compared exactly.
    TEST(Facade_extended_iteration_count_counts_interrupted_row)
    {
        typedef ExtendedRowProbe<gsALMRiks<real_t> > Probe;
        // march to the limit point: Uold, Lold are the state before the step that finds it
        FacadeSetup<Probe> s(0.05, false, 1);
        gsVector<real_t> Uold;
        real_t Lold = 0;
        CHECK(singularMarch(s.solver, Uold, Lold));
        // the probe throws on entering its second row; the solve ends with SolverError
        s.solver.isBifurcation(true);
        s.solver.throwAtRow = 2;
        const gsStatus st = s.solver.computeSingularPoint(Uold, Lold, false, false, false);
        CHECK(st == gsStatus::SolverError);
        // the row that threw is counted, by the probe and by the solver alike
        CHECK_EQUAL(2, s.solver.rows);
        CHECK_EQUAL(2, s.solver.numExtendedIterations());
        gsInfo << "Facade extended count, interrupted row: rows entered " << s.solver.rows << ", count "
               << s.solver.numExtendedIterations() << ", status " << t1StatusName(st) << "\n";
    }

    namespace
    {
    /// The outcome of computeSingularPoint on the truss limit point after a
    /// march, with an iteration limit that is too small for the extended
    /// iteration to converge
    struct SingularRun
    {
        gsStatus         status;
        gsVector<real_t> U, Uold;
        real_t           L, Lold;
        index_t          its;
    };

    /// Marches to the limit point, then limits the extended iteration to \a maxIter rows with
    /// SingularPointFailure \a fail, switches the divergence guard off if \a guardOff (it is on by
    /// default) and calls computeSingularPoint, switching the branch if \a sw
    SingularRun singularLimitedRun(const index_t maxIter, const index_t fail, const bool guardOff, const bool sw)
    {
        FacadeSetup<gsALMRiks<real_t> > s(0.05, false, 1);
        gsALMBase<real_t> & b = s.solver;
        SingularRun r;
        CHECK(singularMarch(b, r.Uold, r.Lold));
        b.isBifurcation(true);

        // the options are applied after the march, whose corrector needs the default MaxIter
        const gsVector<real_t> U0 = b.solutionU(), V0 = b.solutionV();
        const real_t L0 = b.solutionL();
        b.options().setInt("MaxIter", maxIter);
        b.options().setInt("SingularPointFailure", fail);
        if (guardOff)
            b.options().setSwitch("SingularPointDivergenceGuard", false);
        b.applyOptions();
        CHECK(singularBitEqual(b.solutionU(), U0));
        // applyOptions() leaves the state alone, so lambda is the stored value read
        // back with no arithmetic.
        CHECK(b.solutionL() == L0);
        CHECK(singularBitEqual(b.solutionV(), V0));

        r.status = b.computeSingularPoint(r.Uold, r.Lold, sw, false, false);
        r.U   = b.solutionU();
        r.L   = b.solutionL();
        r.its = b.numExtendedIterations();
        return r;
    }
    } // anonymous namespace

    /// With two rows the extended iteration stops at its limit with the
    /// residual still decreasing, so the guard does not fire. What
    /// SingularPointFailure keeps then (0: the start, 1: the last iterate), that
    /// the status reports the failure even after a requested branch switch (which
    /// moves the state by 1e-3 along the eigenvector estimate), and that with
    /// the guard off the status is that of the last step, are checked on one start.
    TEST(Facade_singular_point_failure_modes)
    {
        // V1: guard on, keep the start
        const SingularRun v1 = singularLimitedRun(2, 0, false, false);
        CHECK(v1.status == gsStatus::NotConverged);
        CHECK(v1.its == 2);
        CHECK(singularBitEqual(v1.U, v1.Uold));
        // SingularPointFailure 0 restores the start, so lambda is the stored copy of
        // Lold.
        CHECK(v1.L == v1.Lold);

        // V2: guard on, keep the last iterate
        const SingularRun v2 = singularLimitedRun(2, 1, false, false);
        CHECK(v2.status == gsStatus::NotConverged);
        CHECK(v2.its == 2);
        CHECK(!singularBitEqual(v2.U, v2.Uold));
        CHECK(v2.L != v2.Lold);

        // V3: as V2 and a branch switch, which moves U by 1e-3 and leaves lambda
        const SingularRun v3 = singularLimitedRun(2, 1, false, true);
        CHECK(v3.status == gsStatus::NotConverged);
        CHECK(v3.its == 2);
        // The branch switch moves U only; both runs execute the same extended
        // iteration on the same start, so lambda is the same bits.
        CHECK(v3.L == v2.L);
        CHECK_CLOSE(1e-3, (v3.U - v2.U).norm(), 1e-12);

        // V4: guard off, the extended solve does not set the status, so it is the last step's
        const SingularRun v4 = singularLimitedRun(2, 1, true, false);
        CHECK(v4.status == gsStatus::Success);
        CHECK(v4.its == 2);
        CHECK(singularBitEqual(v4.U, v2.U));
        // The guard only changes the status; the extended iteration is the same
        // operations on the same start, so lambda is the same bits.
        CHECK(v4.L == v2.L);
    }

    /// A residual that turns NaN inside the extended iteration is a divergence:
    /// the start is restored, the failure is reported, and the requested
    /// branch switch is not taken (it would move the state by 1e-3).
    TEST(Facade_singular_point_guard_nonfinite)
    {
        SingularRig<gsALMRiks<real_t> > rig(1, false, 2);
        gsVector<real_t> Uold;
        real_t Lold = 0;
        CHECK(singularMarch(rig.solver, Uold, Lold));
        rig.solver.isBifurcation(true);

        rig.rec = true;
        const gsStatus st = rig.solver.computeSingularPoint(Uold, Lold, true, false, false);
        rig.rec = false;

        // the NaN was reached inside the extended solve
        CHECK(rig.armedCalls > rig.nanAfter);
        CHECK(st == gsStatus::NotConverged);
        CHECK(singularBitEqual(rig.solver.solutionU(), Uold));
        // The restored start is the stored copy of Lold.
        CHECK(rig.solver.solutionL() == Lold);
        gsInfo << "Facade singular point non-finite residual: status "
               << static_cast<int>(st) << ", armed residual calls = " << rig.armedCalls << "\n";
    }

    // ---- initial guess --------------------------------------------------

    namespace
    {
    /// Counts the calls of applyInitialGuess of the preset S, so that "the guess
    /// was applied" is observed directly instead of inferred from the result
    template<class S>
    class GuessCountProbe : public S
    {
    public:
        using S::S;
        index_t applied = 0;
    protected:
        void applyInitialGuess(const gsVector<real_t> & Ug, real_t Lg) override
        {
            ++applied;
            S::applyInitialGuess(Ug, Lg);
        }
    };

    /// Two identical solvers of the preset S (arc length 0.05, non-adaptive,
    /// Newton) after three plain steps: the guided one G and the reference N.
    /// U, L are the point after step 3, Uprev, Lprev the point after step 2.
    /// Both twins run the same code on the same data, so, unless a guess acts
    /// on G, their results are bitwise equal.
    template<class S>
    struct GuessTwins
    {
        T1Setup<GuessCountProbe<S> > G, N;
        gsVector<real_t> Uprev, U;
        real_t           Lprev, L;

        GuessTwins()
        : G(0.05, false, false, 1), N(0.05, false, false, 1), Lprev(0), L(0)
        {
            for (index_t k = 0; k < 3; ++k)
            {
                if (k == 2)
                {
                    Uprev = G.solver.solutionU();
                    Lprev = G.solver.solutionL();
                }
                CHECK(G.solver.step() == gsStatus::Success);
                CHECK(N.solver.step() == gsStatus::Success);
            }
            U = G.solver.solutionU();
            L = G.solver.solutionL();
        }
    private:
        GuessTwins(const GuessTwins &);
        GuessTwins & operator=(const GuessTwins &);
    };

    /// Steps both twins once and checks that G ended exactly where N did: the
    /// same status, the same load factor and the same displacement bytes (the
    /// two solvers run the same code on the same data, so a rounding-level
    /// deviation can only come from a guess acting on G). Returns the status of G.
    template<class S>
    gsStatus guessStepBoth(GuessTwins<S> & t, const char * name, const char * tag)
    {
        const gsStatus sg = t.G.solver.step();
        const gsStatus sn = t.N.solver.step();
        CHECK(sg == sn);
        CHECK(t.G.solver.solutionL() == t.N.solver.solutionL());
        CHECK(singularBitEqual(t.G.solver.solutionU(), t.N.solver.solutionU()));
        std::ostringstream os;
        os << name << " " << tag << ": status G " << t1StatusName(sg) << ", N " << t1StatusName(sn)
           << ", iterations G " << t.G.solver.numIterations() << ", N " << t.N.solver.numIterations()
           << ", lambda G " << std::setprecision(10) << t.G.solver.solutionL()
           << ", N " << t.N.solver.solutionL() << "\n";
        gsInfo << os.str();
        return sg;
    }

    /// The guess (Ug, Lg) that differs from the point (U, L) of the twins only in lambda
    /// (\a lambdaOnly) or only in U. The guess is chosen so that applying it moves the step
    /// macroscopically: a point behind the path for the presets that take the guess as
    /// the previous increment (Riks, consistent Crisfield) or as the load increment (load
    /// control), and a point ahead of the path for Crisfield, which stores the negated
    /// increment (gsALMCrisfield::applyInitialGuess).
    template<class S>
    void guessOf(const T1Preset preset, const bool lambdaOnly, const GuessTwins<S> & t,
                 gsVector<real_t> & Ug, real_t & Lg)
    {
        Ug = t.U;
        Lg = t.L;
        if (lambdaOnly)
        {
            if (preset == LoadControl)
                Lg = t.L + real_t(0.5) * real_t(0.05);   // half the load step
            else if (preset == Crisfield)
                Lg = 2 * t.L - t.Lprev;
            else
                Lg = t.L + real_t(0.03);
        }
        else
            Ug = (preset == Crisfield) ? gsVector<real_t>(2 * t.U - t.Uprev) : t.Uprev;
    }

    /// What an applied guess does to the step of one of the arc-length presets, after the guided
    /// step sg of G and the plain step sn of N (the twins of \a t). The sign convention is the
    /// one of the class overviews: Riks and consistent Crisfield take the guess as the previous
    /// increment (Ug - U, Lg - L), Crisfield stores the negated guess.
    /// - Riks and consistent Crisfield with the U-only guess Ug = Uprev: the previous increment
    ///   points back along the path, and, both constraints having a constant metric and the same
    ///   length as before, the step lands on the previous point, to 1e-6 (the solver tolerance
    ///   T1_tol is 1e-10, so this is loose).
    /// - Crisfield (a guess ahead of the path is stored negated): the step turns around, lambda
    ///   below the current one. The scaling differs from step to step, so no landing point is
    ///   asserted, only that G stays on the path of the truss, lambda = lambdaOf(w) to 1e-8.
    /// - Every case: G ends below the current lambda by more than 0.02 and N above it by more than
    ///   0.02. The increments of this path are 0.06 to 0.08, so the guess has a macroscopic effect
    ///   of the documented sign; a guess that was applied but changed nothing, or whose sign was
    ///   reversed, fails here.
    template<class S>
    void guessTurnsStepAround(const T1Preset preset, const bool lambdaOnly, GuessTwins<S> & t,
                              const gsStatus sg, const gsStatus sn)
    {
        const real_t LG = t.G.solver.solutionL(), LN = t.N.solver.solutionL();
        CHECK(sg == gsStatus::Success);
        CHECK(sn == gsStatus::Success);
        CHECK(t.L - LG > real_t(0.02));
        CHECK(LN - t.L > real_t(0.02));
        if (preset == Crisfield)
        {
            CHECK(math::abs(LG - t.G.truss.lambdaOf(t.G.solver.solutionU()(0))) <= 1e-8);
        }
        else if (!lambdaOnly)
        {
            CHECK_CLOSE(t.Lprev, LG, 1e-6);
            CHECK((t.G.solver.solutionU() - t.Uprev).norm() <= 1e-6);
        }
    }

    /// The guess semantics of one preset, in four sub-checks on fresh twins:
    /// (a) a guess equal to the current point is skipped; (b) a guess that
    /// differs only in lambda is applied (Crisfield, load control) or
    /// discarded (Riks, consistent Crisfield); (c) a guess that differs only
    /// in U is applied (Riks, Crisfield, consistent Crisfield) or discarded
    /// (load control); (d) a guess is used once. Where a guess is applied by an
    /// arc-length preset, its effect is checked in guessTurnsStepAround: the step
    /// ends on the side of the current point that the sign convention of the
    /// guess prescribes, by a macroscopic amount; the load-control step is
    /// checked against its prescribed load increment.
    template<class S>
    void almGuessSemantics(const T1Preset preset, const char * name)
    {
        const bool discardsLambdaOnly = (preset == Riks || preset == ConsistentCrisfield);
        const bool discardsUOnly      = (preset == LoadControl);
        gsVector<real_t> Ug;
        real_t Lg = 0;

        // (a) The gate skips a guess equal to the point: one step, G == N, apply never called.
        // A skipped guess is not cleared, so a second step would see it as different from the
        // moved point; one step is the whole check.
        {
            GuessTwins<S> t;
            t.G.solver.setInitialGuess(t.U, t.L);
            guessStepBoth(t, name, "(a) equal guess");
            CHECK_EQUAL(0, t.G.solver.applied);
        }

        // (b) a guess that differs from the point only in lambda
        {
            GuessTwins<S> t;
            guessOf(preset, true, t, Ug, Lg);
            t.G.solver.setInitialGuess(Ug, Lg);
            if (discardsLambdaOnly)
            {
                // The secant predictor of a lambda-only history has dU = 0, which the relative
                // update test cannot converge against; the guess is dropped and the following
                // steps stay on the unguided path (G == N, all Success).
                for (index_t k = 0; k < 3; ++k)
                    CHECK(guessStepBoth(t, name, "(b) lambda-only guess, discarded") == gsStatus::Success);
            }
            else
            {
                const gsStatus sg = t.G.solver.step();
                const gsStatus sn = t.N.solver.step();
                CHECK_EQUAL(1, t.G.solver.applied);
                CHECK(math::isfinite(t.G.solver.solutionL()));
                CHECK(t.G.solver.solutionU().allFinite());
                if (preset == Crisfield)
                    guessTurnsStepAround(preset, true, t, sg, sn);
                if (preset == LoadControl)
                {
                    // The load constraint prescribes the increment Lg - L (half the plain step) and
                    // the corrector keeps it, so lambda ends at Lg up to rounding (10*T1_tol is a
                    // loose bound); N ends a whole step on, 0.025 further, which 0.01 separates
                    CHECK(sg == gsStatus::Success);
                    CHECK_CLOSE(Lg, t.G.solver.solutionL(), 10 * T1_tol);
                    CHECK(math::abs(t.G.solver.solutionL() - t.N.solver.solutionL()) > real_t(0.01));
                }
                std::ostringstream os;
                os << name << " (b) lambda-only guess, applied: status G " << t1StatusName(sg) << ", N " << t1StatusName(sn)
                   << ", lambda G " << std::setprecision(10) << t.G.solver.solutionL()
                   << ", N " << t.N.solver.solutionL() << "\n";
                gsInfo << os.str();
            }
        }

        // (c) a guess that differs from the point only in U
        {
            GuessTwins<S> t;
            guessOf(preset, false, t, Ug, Lg);
            t.G.solver.setInitialGuess(Ug, Lg);
            if (discardsUOnly)
            {
                // The load increment of the guess is zero, so the guess is dropped. A guess that is
                // skipped but not cleared would fire at the next step: two steps are checked.
                for (index_t k = 0; k < 2; ++k)
                    CHECK(guessStepBoth(t, name, "(c) U-only guess, discarded") == gsStatus::Success);
            }
            else
            {
                const gsStatus sg = t.G.solver.step();
                const gsStatus sn = t.N.solver.step();
                CHECK_EQUAL(1, t.G.solver.applied);
                CHECK(math::isfinite(t.G.solver.solutionL()));
                CHECK(t.G.solver.solutionU().allFinite());
                guessTurnsStepAround(preset, false, t, sg, sn);
                std::ostringstream os;
                os << name << " (c) U-only guess, applied: status G " << t1StatusName(sg) << ", N " << t1StatusName(sn)
                   << ", lambda G " << std::setprecision(10) << t.G.solver.solutionL()
                   << ", N " << t.N.solver.solutionL() << "\n";
                gsInfo << os.str();
            }
        }

        // (d) a guess is used once. Both twins take the same guess, a point three steps ahead on
        // the path (it differs from the current point in both parts, by far more than rounding);
        // N then forgets the guess explicitly and G must have done the same by itself: G and N
        // agree on the next step, and G applied the guess exactly once.
        {
            GuessTwins<S> t;
            T1Setup<S> ahead(0.05, false, false, 1);
            for (index_t k = 0; k < 6; ++k)
                CHECK(ahead.solver.step() == gsStatus::Success);
            t.G.solver.setInitialGuess(ahead.solver.solutionU(), ahead.solver.solutionL());
            t.N.solver.setInitialGuess(ahead.solver.solutionU(), ahead.solver.solutionL());
            CHECK(guessStepBoth(t, name, "(d) guided step") == gsStatus::Success);
            t.N.solver.setInitialGuess(gsVector<real_t>(), 0);
            guessStepBoth(t, name, "(d) step after the guided one");
            CHECK_EQUAL(1, t.G.solver.applied);
            CHECK_EQUAL(1, t.N.solver.applied);
        }
    }
    } // anonymous namespace

    /// The initial guess of Riks: (a) a guess equal to the point is skipped; (b)
    /// a guess that differs only in lambda is discarded (a lambda-only secant
    /// history has dU = 0 and the relative update test never converges against it),
    /// so three steps stay on the unguided path; (c) a guess that differs only in U
    /// is applied once and is the previous increment, pointing back: the step
    /// lands on the previous point; (d) a guess is used once. The reference of
    /// every comparison is a twin solver without the guess, the premise of the
    /// bitwise equalities being identical code paths.
    TEST(ALMGuess_Riks)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        almGuessSemantics<gsALMRiks<real_t> >(Riks, "ALMGuess_Riks");
    }

    /// The initial guess of Crisfield: (a) a guess equal to the point is skipped;
    /// (b), (c) a guess that differs only in lambda, or only in U, is applied
    /// (once); the guess lies ahead of the path and Crisfield stores it negated,
    /// so the step turns around: lambda ends below the current one, on the path,
    /// while the twin without the guess ends above it (guessTurnsStepAround);
    /// (d) a guess is used once. The reference of the comparisons is a twin
    /// solver without the guess.
    TEST(ALMGuess_Crisfield)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        almGuessSemantics<gsALMCrisfield<real_t> >(Crisfield, "ALMGuess_Crisfield");
    }

    /// The initial guess of consistent Crisfield: as Riks (a lambda-only guess is
    /// discarded, a U-only guess is applied once, is the previous increment and
    /// the step lands on the previous point), and (d) the guess is cleared
    /// by the step that uses it. The reference of the comparisons is a twin
    /// solver without the guess.
    TEST(ALMGuess_ConsistentCrisfield)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        almGuessSemantics<gsALMConsistentCrisfield<real_t> >(ConsistentCrisfield, "ALMGuess_ConsistentCrisfield");
    }

    /// The initial guess of load control: (a) a guess equal to the point is
    /// skipped; (b) a guess that differs only in lambda is applied as the load
    /// increment of one step, so the step ends at the guess load (half the plain
    /// load step); (c) a guess that differs only in U carries no load increment
    /// and is discarded, so two steps stay on the unguided path; (d) a guess is
    /// used once. The reference of the comparisons is a twin solver without the guess.
    TEST(ALMGuess_LoadControl)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        almGuessSemantics<gsALMLoadControl<real_t> >(LoadControl, "ALMGuess_LoadControl");
    }

    namespace
    {
    /// A guess that the state space refuses is not applied, and stays pending. On the
    /// augmented space, B steps with a guess of the right size whose marker is not that of its
    /// head, and A, the plain-space twin, steps without a guess. The guess lies ahead of the
    /// path and differs from the state in lambda as well, so only the refusal of the state-space
    /// difference can keep the gate from applying it: the guess is not applied, in both of two
    /// consecutive steps, and B stays bitwise on the path of A.
    template<class S>
    void augIncomparableGuess(const char * name)
    {
        AugPair<GuessCountProbe<S> > p;
        for (index_t k = 0; k < 3; ++k)
        {
            CHECK(p.A.step() == gsStatus::Success);
            CHECK(p.B.step() == gsStatus::Success);
        }
        CHECK(augSame(p.A, p.B));

        // a point ahead of the path (the doubled head of the present state), with a marker
        // that is not the one of its head
        const gsVector<real_t> Ub = p.B.solutionU();
        const gsVector<real_t> head = 2 * Ub.head(2);
        gsVector<real_t> Ug(3);
        Ug.head(2) = head;
        Ug(2) = augMarker(head) + 1;
        const real_t Lg = p.B.solutionL() + real_t(0.03);
        // Premises: the size is that of an export (the size test of the gate passes), the
        // vector is not a valid export, and the state space refuses it
        CHECK_EQUAL(Ub.size(), Ug.size());
        CHECK(!augValid(Ug));
        gsVector<real_t> d;
        CHECK(!p.augB.difference(Ug, Ub, d));
        CHECK(p.B.solutionL() != Lg);

        p.B.setInitialGuess(Ug, Lg);
        for (index_t k = 0; k < 2; ++k)
        {
            const gsStatus sa = p.A.step();
            const gsStatus sb = p.B.step();
            CHECK(sa == gsStatus::Success);
            CHECK(sb == gsStatus::Success);
            // The guess is skipped, not cleared: it is refused again at the second step
            CHECK_EQUAL(0, p.B.applied);
            // A and B run the same operations on the same data (the augmented space only
            // wraps the state), so the states agree bitwise
            CHECK(augSame(p.A, p.B));
        }
        gsInfo << name << ": incomparable guess refused in two steps, lambda " << std::setprecision(10)
               << p.B.solutionL() << "\n";
    }
    } // anonymous namespace

    /// A guess whose vector the state space cannot compare with the state (right size,
    /// wrong marker, so the difference is refused) is not applied by Riks and Crisfield, and
    /// the steps equal those of the solver without the guess. The reference is the twin on the
    /// plain space; the lambda of the guess differs from the state's, so the refusal is the only
    /// reason the guess is skipped.
    TEST(ALMGuess_incomparable_guess_is_not_applied)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        augIncomparableGuess<gsALMRiks<real_t> >("ALMGuess_incomparable Riks");
        augIncomparableGuess<gsALMCrisfield<real_t> >("ALMGuess_incomparable Crisfield");
    }

    namespace
    {
    /// Truss whose residual fails for load factors above \a limit, and a load-control solver
    /// that counts the applications of its guess (arc length 0.05, as T1Setup(0.05, false, false, 1))
    struct LimitedLoadRig
    {
        typedef gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;

        gsStage0Truss<real_t>               truss;
        Jacobian_t                          J;
        ALResidual_t                        R;
        gsVector<real_t>                    F;
        GuessCountProbe<gsALMLoadControl<real_t> > solver;

        explicit LimitedLoadRig(const real_t limit)
        : truss(),
          J(truss.jacobian()),
          R([this, limit](gsVector<real_t> const & U, const real_t L, gsVector<real_t> & r) -> bool
            { return L <= limit && truss.residual(U, L, r); }),
          F(truss.force()), solver(J, R, F)
        {
            gsOptionList opts = solver.options();
            opts.setReal("Length", 0.05);
            opts.setSwitch("AdaptiveLength", false);
            opts.setInt("AdaptiveIterations", 4);
            opts.setSwitch("Quasi", false);
            opts.setReal("TolF", T1_tol);
            opts.setReal("TolU", T1_tol);
            solver.setOptions(opts);
            solver.initialize();
        }
    private:
        LimitedLoadRig(const LimitedLoadRig &);
        LimitedLoadRig & operator=(const LimitedLoadRig &);
    };
    } // anonymous namespace

    /// A load-control step with a guess that fails drops the guess: the retry after
    /// reduceLength() is a plain step. The truss refuses the residual at lambda above
    /// 1.2, and the lambda-only guess 1.5 is the load of the step, whose predictor
    /// evaluation the operator refuses (status AssemblyError, deterministic: no Newton
    /// iteration is involved, which could jump to the far branch). The failed step
    /// leaves the committed point and the length alone; the guess was applied once and
    /// is gone: after halving the length, the step goes to L + 0.025 like the twin
    /// that never had a guess.
    TEST(ALMGuess_LoadControl_failed_step_drops_guess)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        LimitedLoadRig G(real_t(1.2)), N(real_t(1.2));
        for (index_t k = 0; k < 3; ++k)
        {
            CHECK(G.solver.step() == gsStatus::Success);
            CHECK(N.solver.step() == gsStatus::Success);
        }
        const gsVector<real_t> U = G.solver.solutionU();
        const real_t L = G.solver.solutionL();
        // premise: the point is far below the refused load, and the twins agree
        CHECK(L < 1.2);
        CHECK(singularBitEqual(U, N.solver.solutionU()) && L == N.solver.solutionL());

        G.solver.setInitialGuess(U, real_t(1.5));
        const gsStatus sg = G.solver.step();
        CHECK(sg == gsStatus::AssemblyError);
        CHECK_EQUAL(1, G.solver.applied);
        // the failed step is rolled back, so the committed point is the stored copy
        CHECK(G.solver.solutionL() == L);
        CHECK(singularBitEqual(G.solver.solutionU(), U));
        // the length is the value of the option, which accepted steps leave alone (no adaptivity), and
        // the guided step puts back the copy of the controller made before the guess
        CHECK(G.solver.getLength() == real_t(0.05));

        G.solver.reduceLength();
        N.solver.reduceLength();
        const gsStatus sg2 = G.solver.step();
        const gsStatus sn2 = N.solver.step();
        CHECK(sg2 == gsStatus::Success);
        CHECK(sn2 == gsStatus::Success);
        // the guess is gone: no second application
        CHECK_EQUAL(1, G.solver.applied);
        // the plain load step is half of 0.05; 10*T1_tol covers the corrector tolerance
        CHECK_CLOSE(L + real_t(0.025), G.solver.solutionL(), 10 * T1_tol);
        // G and N run the same operations on the same data
        CHECK(G.solver.solutionL() == N.solver.solutionL());
        CHECK(singularBitEqual(G.solver.solutionU(), N.solver.solutionU()));
        gsInfo << "ALMGuess_LoadControl failed step: status " << t1StatusName(sg) << ", retry lambda "
               << std::setprecision(10) << G.solver.solutionL() << "\n";
    }

    namespace
    {
    /// Two decoupled cubic springs, unknowns (u, v), F = (1, 0), residual F_int - lambda F with
    /// F_int = (u + u^3, v + v^3) and tangent diag(1 + 3u^2, 1 + 3v^2); the path through the origin
    /// is v = 0, lambda = u + u^3. A solver of type S on it with arc length 0.1, no adaptivity,
    /// full Newton (the default), TolF = TolU = T1_tol and at most 30 iterations, and the
    /// BifurcationMethod \a bifMethod (1, the library default, keeps the committed tangent
    /// factorization after a step; -1 keeps none, so that the next predictor assembles its own).
    /// While \a throwing is set, the residual throws; while \a refusing is set, it returns false;
    /// while \a failJacobian is set, the tangent assembly returns false. \a jacPoints holds the
    /// points at which the tangent was evaluated, in call order.
    template<class S>
    struct CubicSpringRig
    {
        typedef typename gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef typename gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;

        bool                            throwing;
        bool                            refusing;
        bool                            failJacobian;
        std::vector<gsVector<real_t> >  jacPoints;
        Jacobian_t                      J;
        ALResidual_t                    R;
        gsVector<real_t>                F;
        S                               solver;

        explicit CubicSpringRig(const index_t bifMethod = 1)
        : throwing(false), refusing(false), failJacobian(false),
          J([this](gsVector<real_t> const & x, gsSparseMatrix<real_t> & K) -> bool
            {
                jacPoints.push_back(x);
                if (failJacobian)
                    return false;
                K.resize(2, 2);
                K.setZero();
                K.insert(0, 0) = 1 + 3 * x(0) * x(0);
                K.insert(1, 1) = 1 + 3 * x(1) * x(1);
                return true;
            }),
          R([this](gsVector<real_t> const & x, const real_t L, gsVector<real_t> & r) -> bool
            {
                if (throwing)
                    throw 7;
                if (refusing)
                    return false;
                r.resize(2);
                r(0) = x(0) + x(0) * x(0) * x(0) - L;
                r(1) = x(1) + x(1) * x(1) * x(1);
                return true;
            }),
          F((gsVector<real_t>(2) << 1, 0).finished()),
          solver(J, R, F)
        {
            gsOptionList opts = solver.options();
            opts.setReal("Length", 0.1);
            opts.setSwitch("AdaptiveLength", false);
            opts.setReal("TolF", T1_tol);
            opts.setReal("TolU", T1_tol);
            opts.setInt("MaxIter", 30);
            opts.setInt("BifurcationMethod", bifMethod);
            solver.setOptions(opts);
            solver.initialize();
        }
    private:
        CubicSpringRig(const CubicSpringRig &);
        CubicSpringRig & operator=(const CubicSpringRig &);
    };

    /// Steps the solver of \a G once with no guess pending and the twin \a N once, and checks that
    /// both succeed and that G ended where N did, bit for bit, after as many iterations, and
    /// further than 0.01 from the load \a Lbefore (a step was made). The guess of G was applied
    /// exactly once, in the step before. Returns the status of G.
    template<class Rig>
    gsStatus recoveredStepEqualsTwin(Rig & G, Rig & N, const real_t Lbefore, const char * tag)
    {
        const gsStatus sg = G.solver.step();
        const gsStatus sn = N.solver.step();
        CHECK(sg == gsStatus::Success);
        CHECK(sn == gsStatus::Success);
        CHECK_EQUAL(1, G.solver.applied);
        CHECK(G.solver.solutionL() == N.solver.solutionL());
        CHECK(singularBitEqual(G.solver.solutionU(), N.solver.solutionU()));
        CHECK_EQUAL(N.solver.numIterations(), G.solver.numIterations());
        // a step was made, not a rolled-back one (the load increments of the steps tested here are
        // 0.07 to 0.12)
        CHECK(math::abs(G.solver.solutionL() - Lbefore) > real_t(0.01));
        std::ostringstream os;
        os << tag << ": status G " << t1StatusName(sg) << ", N " << t1StatusName(sn)
           << ", iterations G " << G.solver.numIterations() << ", N " << N.solver.numIterations()
           << ", lambda G " << std::setprecision(17) << G.solver.solutionL()
           << ", N " << N.solver.solutionL() << "\n";
        gsInfo << os.str();
        return sg;
    }

    /// How the guided step of G is made to fail, besides what the guess itself does
    enum class SpringFailure
    {
        None,             ///< the operators are left alone
        ResidualThrows,   ///< the residual throws during the guided step
        ResidualRefused,  ///< the residual returns false during the guided step
        JacobianFails     ///< the tangent assembly returns false during the guided step
    };

    /// Three plain steps on both twins (all Success, twins bitwise equal), the guess
    /// (U + (du, dv), L + dL) on G, and the guided step of G, which must fail, in the way \a how
    /// where that is not None, and leave the committed point as it was. Returns the load before
    /// the guided step.
    template<class Rig>
    real_t guidedStepOnCubicSprings(Rig & G, Rig & N, const real_t du, const real_t dv,
                                    const real_t dL, const SpringFailure how, const char * name)
    {
        for (index_t k = 0; k < 3; ++k)
        {
            CHECK(G.solver.step() == gsStatus::Success);
            CHECK(N.solver.step() == gsStatus::Success);
        }
        const gsVector<real_t> U = G.solver.solutionU();
        const real_t L = G.solver.solutionL();
        // premises: the twins agree and sit on the path v = 0, lambda = u + u^3
        CHECK(L == N.solver.solutionL());
        CHECK(singularBitEqual(U, N.solver.solutionU()));
        // v starts at 0 and its residual, hence its update, is exactly 0 at every iterate
        CHECK(U(1) == 0);
        CHECK(math::abs(L - (U(0) + U(0) * U(0) * U(0))) <= 1e-8);

        gsVector<real_t> Ug = U;
        Ug(0) += du;
        Ug(1) += dv;
        G.solver.setInitialGuess(Ug, L + dL);
        G.throwing     = (how == SpringFailure::ResidualThrows);
        G.refusing     = (how == SpringFailure::ResidualRefused);
        G.failJacobian = (how == SpringFailure::JacobianFails);
        const gsStatus sg = G.solver.step();
        G.throwing     = false;
        G.refusing     = false;
        G.failJacobian = false;
        // the guess is applied once; the failed step leaves the committed point and the load
        CHECK(sg != gsStatus::Success);
        CHECK_EQUAL(1, G.solver.applied);
        CHECK(G.solver.solutionL() == L);
        CHECK(singularBitEqual(G.solver.solutionU(), U));
        gsInfo << name << " guided step: status " << t1StatusName(sg) << ", iterations "
               << G.solver.numIterations() << "\n";
        return L;
    }

    /// The step after a failed guided step on the cubic springs, for the preset S: the guided
    /// step fails (the guess is orthogonal to the load tangent), and the following steps equal
    /// those of the twin that never had a guess.
    template<class S>
    void orthogonalGuessOnCubicSprings(const char * name)
    {
        CubicSpringRig<GuessCountProbe<S> > G, N;
        const real_t L = guidedStepOnCubicSprings(G, N, 0, real_t(0.05), 0, SpringFailure::None, name);
        // After the failed step the committed state (rolled back to the stored copy), lambda, the
        // step history (the copy taken before the guess was applied is put back), the controller
        // and the frozen scaling are those of the twin. With a valid history neither predictor
        // needs a tangent, the corrector assembles and factorizes from scratch at every update,
        // and the quantities of the failed attempt are reset at the start of an attempt. The next
        // step therefore runs the twin's operations on the twin's data: equality is bitwise,
        // without a tolerance (a difference at rounding level would be a finding).
        recoveredStepEqualsTwin(G, N, L, name);
        // The on-path check is on the step made after the failure: lambda = u + u^3 to the
        // residual level TolF = 1e-10 with a margin of 100, and v stays exactly 0 because its
        // residual and update are exactly 0.
        const gsVector<real_t> & U = G.solver.solutionU();
        CHECK(math::abs(G.solver.solutionL() - (U(0) + U(0) * U(0) * U(0))) <= 1e-8);
        CHECK(U(1) == 0);
        const real_t L2 = G.solver.solutionL();
        // the step after it: the history written by the recovered step is the twin's too
        recoveredStepEqualsTwin(G, N, L2, name);
        const gsVector<real_t> & U2 = G.solver.solutionU();
        CHECK(math::abs(G.solver.solutionL() - (U2(0) + U2(0) * U2(0) * U2(0))) <= 1e-8);
        CHECK(U2(1) == 0);
    }
    } // anonymous namespace

    /// A guess that differs from the point only in U and is orthogonal to the load tangent
    /// K^{-1}F at the predicted point (here the direction (0, 1) of the decoupled springs; K is
    /// diagonal and F = (1, 0), so K^{-1}F points along u at every point, whatever v is) leaves
    /// the corrector of the arc-length constraint with a zero denominator, so the step that uses
    /// the guess fails. What is checked is what follows: the failed step leaves the
    /// committed point and the load as they were, and the next step with no guess equals, bit
    /// for bit, the step of a twin that was never given a guess, for Riks and for consistent
    /// Crisfield. The expected values are the twin's, an independent run of the same solver.
    TEST(ALMGuess_U_only_guess_orthogonal_to_load_tangent)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        orthogonalGuessOnCubicSprings<gsALMRiks<real_t> >("Orthogonal Riks");
        orthogonalGuessOnCubicSprings<gsALMConsistentCrisfield<real_t> >("Orthogonal ConsistentCrisfield");
    }

    /// A guess that differs from the point in U only by 1e-12 and in lambda by 0.03 is not the
    /// discarded exact lambda-only guess, so consistent Crisfield applies it. Its predictor is a
    /// nearly lambda-only increment whose displacement part is about 1e-12; that part is the
    /// basis of the relative update test of the corrector, which therefore cannot be met at the
    /// library tolerances (TolF 1e-3, TolU 1e-6) and the step runs to MaxIter and fails. The
    /// failed step leaves the committed point and the load as they were, and the following
    /// steps with no guess equal, bit for bit, those of the twin that never had a guess.
    TEST(ALMGuess_nearly_lambda_only_guess)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        typedef T1Setup<GuessCountProbe<gsALMConsistentCrisfield<real_t> > > Rig;
        Rig G(0.05, false, false, 1), N(0.05, false, false, 1);
        // the tolerances of the case in which the failure was observed (the library defaults)
        gsOptionList opts = G.solver.options();
        opts.setReal("TolF", 1e-3);
        opts.setReal("TolU", 1e-6);
        G.solver.setOptions(opts);
        G.solver.initialize();
        N.solver.setOptions(opts);
        N.solver.initialize();
        for (index_t k = 0; k < 3; ++k)
        {
            CHECK(G.solver.step() == gsStatus::Success);
            CHECK(N.solver.step() == gsStatus::Success);
        }
        const gsVector<real_t> U = G.solver.solutionU();
        const real_t L = G.solver.solutionL();
        CHECK(L == N.solver.solutionL());
        CHECK(singularBitEqual(U, N.solver.solutionU()));

        gsVector<real_t> Ug = U;
        Ug(0) += real_t(1e-12);
        Ug(1) += real_t(1e-12);
        // premise: the guess is not the exact lambda-only one, which would be discarded
        gsVector<real_t> d;
        CHECK(G.solver.solutionDifference(Ug, U, d));
        CHECK(d.norm() > 0);

        G.solver.setInitialGuess(Ug, L + real_t(0.03));
        // the guess is applied, the step fails, and the committed point is the stored copy
        const gsStatus sg = G.solver.step();
        CHECK(sg != gsStatus::Success);
        CHECK_EQUAL(1, G.solver.applied);
        CHECK(G.solver.solutionL() == L);
        CHECK(singularBitEqual(G.solver.solutionU(), U));
        {
            std::ostringstream os;
            os << "Nearly lambda-only guided step: status " << t1StatusName(sg) << ", iterations "
               << G.solver.numIterations() << "\n";
            gsInfo << os.str();
        }
        // after the failure, with no guess pending, the next two steps are the twin's, bitwise
        // for the reason given in orthogonalGuessOnCubicSprings
        const gsStatus s1 = recoveredStepEqualsTwin(G, N, L, "Nearly lambda-only next step");
        CHECK(s1 == gsStatus::Success);
        const real_t L2 = G.solver.solutionL();
        // a step was made: the load increments of this path are about 0.075
        CHECK(math::abs(L2 - L) > real_t(0.02));
        // one more step on both, the same
        recoveredStepEqualsTwin(G, N, L2, "Nearly lambda-only second step");
        CHECK(math::abs(G.solver.solutionL() - L2) > real_t(0.02));
    }

    /// A guided step that throws in the residual leaves no trace either: the committed point and
    /// the load are those from before the step, and, after the exception is gone, the next step
    /// with no guess equals the step of the twin that never had a guess, bit for bit. The guess
    /// (U - (0.02, 0), L - 0.03) lies behind the path, so a guess history left in place would
    /// turn the next step around: the expected step of the twin goes forwards (the load grows)
    /// and so does that of the guided solver. Equality is bitwise for the reason given in
    /// orthogonalGuessOnCubicSprings.
    TEST(ALMGuess_throwing_guided_step_keeps_history)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        CubicSpringRig<GuessCountProbe<gsALMRiks<real_t> > > G, N;
        const real_t L = guidedStepOnCubicSprings(G, N, real_t(-0.02), 0, real_t(-0.03),
                                                  SpringFailure::ResidualThrows, "Throwing Riks");
        recoveredStepEqualsTwin(G, N, L, "Throwing Riks next step");
        // the next step goes forwards along the path
        CHECK(G.solver.solutionL() > L);
    }

    /// The same for plain Crisfield, whose guess history is stored negated (-(Uguess - U,
    /// Lguess - L)), so the guess lies ahead of the path, (U + (0.02, 0), L + 0.03): a guess history
    /// left in place would point backwards and turn the next step around, whereas the history of
    /// before the guess, which is the twin's, goes forwards. A guess behind the path would leave a
    /// forward history and the test could not fail. The residual throws in the guided step; after
    /// it the next step equals the twin's. Equality is bitwise, for a reason other than in
    /// orthogonalGuessOnCubicSprings (there neither predictor needs a tangent), which does not
    /// apply to Crisfield: the exception leaves the residual of the predictor point, after
    /// predict() consumed the scaling request, and the committed tangent, if one is held, is that
    /// of the twin, so the twin's operations run on the twin's data.
    TEST(ALMGuess_Crisfield_throwing_guided_step_keeps_history)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        CubicSpringRig<GuessCountProbe<gsALMCrisfield<real_t> > > G, N;
        // three plain steps on both, then the guess ahead of the path: the guided step of G
        // throws in the residual and leaves the committed point and the load as they were
        const real_t L = guidedStepOnCubicSprings(G, N, real_t(0.02), 0, real_t(0.03),
                                                  SpringFailure::ResidualThrows, "Throwing Crisfield");
        // the next step, with no guess pending, equals the twin's bit for bit
        recoveredStepEqualsTwin(G, N, L, "Throwing Crisfield next step");
        // the next step goes forwards along the path
        CHECK(G.solver.solutionL() > L);
    }

    /// A guided Crisfield step whose tangent assembly fails before the predictor is formed
    /// leaves the choice of the scaling as it was before the guess. The guess requests the tangent
    /// ratio |u_t|/|F| = 1/(1 + 3u^2) for the first step it is used in, in place of the secant
    /// ratio |U|/(|lambda||F|) = 1/(1 + u^2) of the automatic scaling; the request is consumed
    /// by predict(), which the failed attempt never reaches (BifurcationMethod -1 holds no
    /// committed tangent, so predict() waits for the tangent that fails). A request that stayed
    /// would give the next, unguided step the tangent ratio, and the step would differ from the
    /// twin's. The two ratios differ by about 0.07 at the point of the test (premise), so the
    /// choice is observable. The state, lambda, length and history after the failure are the twin's
    /// and predict() recomputes the automatic scaling from the secant ratio at every step, so
    /// the next steps equal the twin's bit for bit.
    TEST(ALMGuess_Crisfield_failed_tangent_drops_tangent_scaling)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        CubicSpringRig<GuessCountProbe<gsALMCrisfield<real_t> > > G(-1), N(-1);
        const real_t L = guidedStepOnCubicSprings(G, N, real_t(0.02), 0, real_t(0.03),
                                                  SpringFailure::JacobianFails, "Failed tangent Crisfield");
        // premises: the attempt ended on the failed tangent assembly, before the predictor was
        // formed (the increments are zeroed at the start of an attempt, so DeltaL is exactly 0
        // and no iteration ran) ...
        CHECK(G.solver.status() == gsStatus::AssemblyError);
        CHECK_EQUAL(0, G.solver.numIterations());
        CHECK(G.solver.solutionDL() == 0);
        // ... and the two scaling ratios differ at the committed point
        const real_t u = G.solver.solutionU()(0);
        CHECK(math::abs(1 / (1 + u * u) - 1 / (1 + 3 * u * u)) > real_t(0.05));
        gsInfo << "Failed tangent Crisfield: u " << u << ", ratio difference "
               << math::abs(1 / (1 + u * u) - 1 / (1 + 3 * u * u)) << "\n";
        recoveredStepEqualsTwin(G, N, L, "Failed tangent Crisfield next step");
        const real_t L2 = G.solver.solutionL();
        recoveredStepEqualsTwin(G, N, L2, "Failed tangent Crisfield second step");
    }

    /// A failed load-control step leaves the load secant predictor disarmed, as an unguided
    /// failed step does, so the step after it starts with the tangent predictor. The secant
    /// predictor is switched on (setSecantPredictor); in the step guided by the guess
    /// (lambda + 0.03) the residual returns false (AssemblyError), the secant attempt is repeated
    /// with the tangent predictor and fails again, and the failure clears the secant flag. The
    /// twin fails the same way with no guess. The observable is where the first tangent is
    /// evaluated in the next step: the committed point for the tangent predictor, the
    /// predicted point (elsewhere) for a secant attempt. With BifurcationMethod -1 no committed
    /// factorization is held, so the first tangent evaluation belongs to the predictor. After a
    /// successful step the secant predictor is armed again, and the first evaluation of the
    /// following step moves away from the committed point (premise that the observable
    /// discriminates). The guided solver restores the history of before the guess only if
    /// it changed, because restoring re-arms the secant predictor.
    TEST(ALMGuess_LoadControl_failed_step_keeps_secant_disarmed)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        typedef GuessCountProbe<FacadeProbe<gsALMLoadControl<real_t> > > S;
        CubicSpringRig<S> G(-1), N(-1);
        // setSecantPredictor invalidates the driver set-up; applyOptions marks it dirty so that
        // the next step sets it up again
        G.solver.driver().setSecantPredictor(true);
        G.solver.applyOptions();
        N.solver.driver().setSecantPredictor(true);
        N.solver.applyOptions();

        const real_t L = guidedStepOnCubicSprings(G, N, 0, 0, real_t(0.03), SpringFailure::ResidualRefused,
                                                  "Refused load control");
        CHECK(G.solver.status() == gsStatus::AssemblyError);
        // the twin fails the same way, with no guess
        N.refusing = true;
        CHECK(N.solver.step() == gsStatus::AssemblyError);
        N.refusing = false;

        // the committed point; the first tangent evaluation of the next step is at it if the
        // predictor is the tangent one
        const gsVector<real_t> U = G.solver.solutionU();
        G.jacPoints.clear();
        N.jacPoints.clear();
        recoveredStepEqualsTwin(G, N, L, "Refused load control next step");
        CHECK(!G.jacPoints.empty());
        CHECK(!N.jacPoints.empty());
        if (!G.jacPoints.empty() && !N.jacPoints.empty())
        {
            // the committed state is a stored copy of the point, so the comparison is exact
            CHECK(singularBitEqual(G.jacPoints.front(), U));
            CHECK(singularBitEqual(N.jacPoints.front(), U));
        }
        CHECK_EQUAL(N.jacPoints.size(), G.jacPoints.size());

        // the successful step has armed the secant predictor: the first evaluation of the next
        // step is not at the committed point
        const gsVector<real_t> U2 = G.solver.solutionU();
        G.jacPoints.clear();
        N.jacPoints.clear();
        recoveredStepEqualsTwin(G, N, G.solver.solutionL(), "Refused load control second step");
        CHECK(!G.jacPoints.empty());
        CHECK(!N.jacPoints.empty());
        if (!G.jacPoints.empty() && !N.jacPoints.empty())
        {
            CHECK(!singularBitEqual(G.jacPoints.front(), U2));
            CHECK(!singularBitEqual(N.jacPoints.front(), U2));
        }
    }

    namespace
    {
    /// Two-dof toys with a symmetric tangent, F = (1, 0), F_int = (u - v^2/2, g), driven by Riks and
    /// wrapped by a serial APALM; the fundamental branch is v = 0, u = lambda, critical at lambda = 1.
    /// Kind 0 is the supercritical pitchfork g = v - u v + v^3 (new branch u = 1 + v^2,
    /// lambda = 1 + v^2/2), kind 1 the subcritical one g = v - u v - v^3 (u = 1 - v^2,
    /// lambda = 1 - 1.5 v^2), kind 2 the symmetric transcritical one g = v - u v + v^2
    /// (u = 1 + v, lambda = 1 + v - v^2/2). The first bifurcation point spawns a second branch
    /// when "SingularPoint" is on; legacySwitch picks the legacy branch switch. With the legacy
    /// switch, or without followAll, only one half of the new branch is followed; with the
    /// normal-form switch and followAll both halves are, which makes three branches in total.
    struct PitchforkApalm
    {
        typedef gsStructuralAnalysisOps<real_t>::Jacobian_t   Jacobian_t;
        typedef gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual_t;
        typedef std::pair<gsVector<real_t>, real_t>           sol_t;

        Jacobian_t               J;
        ALResidual_t             R;
        gsVector<real_t>         F;
        gsALMRiks<real_t>        alm;   // must outlive ap, which keeps a pointer to it
        gsAPALMData<real_t,sol_t> data;
        gsAPALM<real_t>          ap;

        /// APALM data with the given MaxLevel and no output
        static gsAPALMData<real_t,sol_t> makeData(index_t maxLevel)
        {
            gsAPALMData<real_t,sol_t> d;
            d.options().setInt("MaxLevel", maxLevel);
            d.options().setInt("Verbose", 0);
            return d;
        }

        /// Tangent of the toy of the given kind (0, 1, 2); the fundamental branch is v = 0, u = lambda
        static Jacobian_t jacobian(index_t kind)
        {
            return [kind](gsVector<real_t> const & x, gsSparseMatrix<real_t> & K) -> bool
            {
                const real_t u = x(0), v = x(1);
                K.resize(2, 2);
                K.setZero();
                K.insert(0, 0) = 1;
                K.insert(0, 1) = -v;
                K.insert(1, 0) = -v;
                K.insert(1, 1) = (kind == 2) ? 1 - u + 2 * v : 1 - u + (kind == 1 ? -3 : 3) * v * v;
                return true;
            };
        }

        /// Residual F_int - lambda F of the toy of the given kind (0, 1, 2)
        static ALResidual_t residual(index_t kind)
        {
            return [kind](gsVector<real_t> const & x, const real_t L, gsVector<real_t> & r) -> bool
            {
                const real_t u = x(0), v = x(1);
                r.resize(2);
                r(0) = u - v * v / 2 - L;
                r(1) = (kind == 2) ? v - u * v + v * v : v - u * v + (kind == 1 ? -1 : 1) * v * v * v;
                return true;
            };
        }

        /// Builds the toy of the given kind, the ALM and the APALM with the given
        /// MaxLevel; singular points are traced only if requested. The branch
        /// switch is the legacy one if legacySwitch, else the normal-form switch
        /// at its default options; unless followAll, only the first half of a new
        /// branch is followed.
        PitchforkApalm(index_t maxLevel, bool singularPoint, index_t kind = 0,
                       bool legacySwitch = true, bool followAll = true)
        : J(jacobian(kind)),
          R(residual(kind)),
          F((gsVector<real_t>(2) << 1, 0).finished()),
          alm(J, R, F),
          data(makeData(maxLevel)),
          ap(&alm, data)
        {
            gsOptionList & o = alm.options();
            o.setReal("Length", 0.07);
            o.setSwitch("AdaptiveLength", false);
            o.setReal("TolF", 1e-10);
            o.setReal("TolU", 1e-10);
            o.setInt("MaxIter", 30);
            o.setString("Solver", "LU");
            o.setInt("BifurcationMethod", 1);
            o.setReal("SingularPointComputeTolE", 1e-10);
            if (legacySwitch)
                o.setSwitch("BranchSwitchNormalForm", false);
            alm.applyOptions();
            alm.initialize();

            ap.options().setSwitch("SingularPoint", singularPoint);
            ap.options().setReal("BifLengthMultiplier", 1);
            if (!followAll)
                ap.options().setSwitch("FollowAllBranches", false);
            ap.initialize();
        }
    };

    /// For every branch of a finished APALM run, the per-level views hold each
    /// flat solution and time exactly once, in the bucket of its level and in
    /// flat order, and at least minBranches branches exist
    void apalmFinalizeCheck(gsAPALM<real_t> & ap, index_t minBranches)
    {
        typedef std::pair<gsVector<real_t>, real_t> sol_t;
        const index_t nb = ap.getHierarchy().nBranches();
        CHECK(nb >= minBranches);

        bool anyLong = false;
        for (index_t b = 0; b < nb; ++b)
        {
            const std::vector<sol_t>   sols   = ap.getFlatSolutions(b);
            const std::vector<real_t>  times  = ap.getFlatTimes(b);
            const std::vector<index_t> levels = ap.getFlatLevels(b);
            const std::vector<std::vector<sol_t> >  lvlSols  = ap.getSolutionsPerLevel(b);
            const std::vector<std::vector<real_t> > lvlTimes = ap.getTimesPerLevel(b);
            gsInfo << "APALM finalize: branch " << b << " of " << nb << ", "
                   << sols.size() << " flat solutions, " << lvlSols.size() << " levels\n";

            CHECK_EQUAL(sols.size(), times.size());
            CHECK_EQUAL(sols.size(), levels.size());
            CHECK_EQUAL(lvlSols.size(), lvlTimes.size());
            if (sols.size() != times.size() || sols.size() != levels.size())
                continue;
            if (sols.size() >= 2)
                anyLong = true;

            // every stored level has a bucket
            bool levelsFit = true;
            for (size_t k = 0; k < levels.size(); ++k)
                if (levels[k] < 0 || static_cast<size_t>(levels[k]) >= lvlSols.size()
                    || lvlSols.size() != lvlTimes.size())
                    levelsFit = false;
            CHECK(levelsFit);

            // the buckets together hold every flat entry exactly once
            size_t nSols = 0, nTimes = 0;
            for (size_t l = 0; l < lvlSols.size(); ++l)
                nSols += lvlSols[l].size();
            for (size_t l = 0; l < lvlTimes.size(); ++l)
                nTimes += lvlTimes[l].size();
            CHECK_EQUAL(sols.size(), nSols);
            CHECK_EQUAL(sols.size(), nTimes);
            if (!levelsFit)
                continue;

            // bucket l is the flat entries of level l, in flat order
            for (size_t l = 0; l < lvlSols.size(); ++l)
            {
                size_t i = 0;
                for (size_t k = 0; k < levels.size(); ++k)
                {
                    if (static_cast<size_t>(levels[k]) != l)
                        continue;
                    const bool inRange = i < lvlSols[l].size() && i < lvlTimes[l].size();
                    CHECK(inRange);
                    if (inRange)
                    {
                        // The per-level views hold copies of the flat entries, with no arithmetic in
                        // between, so times and load factors compare exactly.
                        CHECK(lvlTimes[l][i] == times[k]);
                        CHECK(lvlSols[l][i].second == sols[k].second);
                        const bool sameSize = lvlSols[l][i].first.size() == sols[k].first.size();
                        CHECK(sameSize);
                        // The displacement vectors are copies as well.
                        if (sameSize)
                            CHECK(lvlSols[l][i].first == sols[k].first);
                    }
                    ++i;
                }
                CHECK_EQUAL(i, lvlSols[l].size());
                CHECK_EQUAL(i, lvlTimes[l].size());
            }
        }
        CHECK(anyLong);
    }
    } // anonymous namespace

    /// With one branch, the level views hold all flat solutions for MaxLevel 1,
    /// and also for MaxLevel 0, where the interval after each initiation step is
    /// still queued on level 1
    TEST(APALM_finalize_one_branch_levels)
    {
        for (index_t maxLevel = 0; maxLevel <= 1; ++maxLevel)
        {
            PitchforkApalm p(maxLevel, false);
            p.ap.solve(25);
            gsInfo << "APALM finalize, one branch, MaxLevel " << maxLevel << "\n";
            apalmFinalizeCheck(p.ap, 1);
        }
    }

    /// With the bifurcation point traced, two branches exist; the level views
    /// of both are complete (MaxLevel 0, stored levels exceed it), and a second
    /// finalization by parallelSolve rebuilds them without stale entries
    TEST(APALM_finalize_two_branches)
    {
        PitchforkApalm p(0, true);
        p.ap.solve(25);
        gsInfo << "APALM finalize, singular point on, after solve\n";
        apalmFinalizeCheck(p.ap, 2);

        p.ap.parallelSolve();
        gsInfo << "APALM finalize, singular point on, after parallelSolve\n";
        apalmFinalizeCheck(p.ap, 2);
    }

    namespace
    {
    typedef std::pair<gsVector<real_t>, real_t> ToySol;

    /// u and lambda of the exact new branch of the toy of the given kind (see PitchforkApalm) at
    /// the lateral deflection v
    void toyExactBranch(index_t kind, real_t v, real_t & u, real_t & L)
    {
        if (kind == 0)
        {
            u = 1 + v * v;
            L = 1 + v * v / 2;
        }
        else if (kind == 1)
        {
            u = 1 - v * v;
            L = 1 - real_t(1.5) * v * v;
        }
        else
        {
            u = 1 + v;
            L = 1 + v - v * v / 2;
        }
    }

    /// Largest deviation of the point (U, L) from the exact new branch of the toy of the given kind
    real_t toyBranchError(index_t kind, const gsVector<real_t> & U, real_t L)
    {
        if (U.size() != 2)
            return std::numeric_limits<real_t>::infinity();
        real_t u, Lex;
        toyExactBranch(kind, U(1), u, Lex);
        return math::max(math::abs(U(0) - u), math::abs(L - Lex));
    }

    /// The point as text with full precision
    std::string toyPoint(const ToySol & s)
    {
        std::ostringstream os;
        os << std::setprecision(17) << "(";
        for (index_t i = 0; i < s.first.size(); ++i)
            os << s.first(i) << ", ";
        os << s.second << ")";
        return os.str();
    }

    /// Every point of the fundamental branch of a toy has v = 0 and u = lambda to 1e-8
    void toyFundamentalGates(const std::vector<ToySol> & flat)
    {
        CHECK(!flat.empty());
        bool onBranch = true;
        for (size_t k = 0; k < flat.size(); ++k)
            onBranch = onBranch && flat[k].first.size() == 2
                       && math::abs(flat[k].first(1)) <= 1e-8
                       && math::abs(flat[k].first(0) - flat[k].second) <= 1e-8;
        CHECK(onBranch);
    }

    /// Gates of one half of the new branch of a toy: every flat point is on the exact branch of its
    /// kind to 1e-8, v is nonzero and of one sign; if \a monotone, |v| strictly increases and lambda
    /// strictly increases (kind 0) or decreases (kind 1) along the flat order. Returns the sign of v,
    /// or 0 if the half is empty or has mixed signs.
    index_t toyNewBranchGates(index_t kind, const std::vector<ToySol> & flat, bool monotone)
    {
        CHECK(!flat.empty());
        if (flat.empty() || flat[0].first.size() != 2)
            return 0;
        const index_t sign = flat[0].first(1) > 0 ? 1 : -1;
        bool sized = true, nonzero = true, oneSign = true, onBranch = true, grows = true;
        real_t worst = 0;
        for (size_t k = 0; k < flat.size(); ++k)
        {
            sized = sized && flat[k].first.size() == 2;
            if (!sized)
                break;
            const real_t v = flat[k].first(1);
            nonzero = nonzero && v != 0;
            oneSign = oneSign && ((v > 0 ? 1 : -1) == sign);
            worst = math::max(worst, toyBranchError(kind, flat[k].first, flat[k].second));
            if (monotone && k > 0)
            {
                const ToySol & q = flat[k - 1];
                grows = grows && math::abs(v) > math::abs(q.first(1))
                        && (kind == 0 ? flat[k].second > q.second : flat[k].second < q.second);
            }
        }
        onBranch = worst <= 1e-8;
        gsInfo << "  half with " << flat.size() << " points, v sign " << sign << ", largest distance from the exact branch "
               << worst << "\n";
        CHECK(sized);
        CHECK(nonzero);
        CHECK(oneSign);
        CHECK(onBranch);
        if (monotone)
        {
            CHECK(grows);
        }
        return (sized && nonzero && oneSign) ? sign : 0;
    }
    } // anonymous namespace

    /// With the normal-form switch a bifurcation point of a pitchfork starts both halves of the new branch,
    /// one on each side of the fundamental branch, each on the exact branch of its toy
    TEST(APALM_bifurcation_splits_both_sides)
    {
        for (index_t kind = 0; kind <= 1; ++kind)
        {
            PitchforkApalm p(0, true, kind, false);
            p.ap.solve(25);
            const index_t nb = p.ap.getHierarchy().nBranches();
            gsInfo << "APALM bifurcation, kind " << kind << ": " << nb << " branches\n";
            CHECK(nb == 3);
            if (nb != 3)
                continue;
            const std::vector<ToySol> b0 = p.ap.getFlatSolutions(0);
            const std::vector<ToySol> b1 = p.ap.getFlatSolutions(1);
            const std::vector<ToySol> b2 = p.ap.getFlatSolutions(2);
            toyFundamentalGates(b0);
            const index_t s1 = toyNewBranchGates(kind, b1, true);
            const index_t s2 = toyNewBranchGates(kind, b2, true);
            CHECK(s1 != 0);
            CHECK(s2 != 0);
            CHECK(s1 * s2 < 0);
            if (!b1.empty() && !b2.empty())
                gsInfo << "  first points " << toyPoint(b1[0]) << " and " << toyPoint(b2[0]) << "\n";
        }
    }

    /// Without FollowAllBranches only the first half of the new branch is followed; it is the same
    /// half as the first half of the run that follows both
    TEST(APALM_bifurcation_follow_one_side)
    {
        PitchforkApalm all(0, true, 1, false);
        PitchforkApalm one(0, true, 1, false, false);
        all.ap.solve(25);
        one.ap.solve(25);
        const index_t nb = one.ap.getHierarchy().nBranches();
        gsInfo << "APALM bifurcation, one side followed: " << nb << " branches\n";
        CHECK(nb == 2);
        CHECK(all.ap.getHierarchy().nBranches() == 3);
        if (nb != 2 || all.ap.getHierarchy().nBranches() != 3)
            return;
        const std::vector<ToySol> bOne = one.ap.getFlatSolutions(1);
        const std::vector<ToySol> bAll = all.ap.getFlatSolutions(1);
        // the sign of v follows the located eigenvector, so it is not gated
        CHECK(toyNewBranchGates(1, bOne, true) != 0);
        CHECK(!bOne.empty());
        CHECK(!bAll.empty());
        if (bOne.empty() || bAll.empty())
            return;
        const bool sameSize = bOne[0].first.size() == bAll[0].first.size();
        CHECK(sameSize);
        if (!sameSize)
            return;
        const real_t gap = (bOne[0].first - bAll[0].first).norm() + math::abs(bOne[0].second - bAll[0].second);
        gsInfo << "  first point " << toyPoint(bOne[0]) << " against " << toyPoint(bAll[0]) << ", gap " << gap
               << ", bitwise equal " << (bOne[0].first == bAll[0].first && bOne[0].second == bAll[0].second) << "\n";
        CHECK(gap <= 1e-12);
    }

    /// The legacy switch splits the bifurcation point into one new branch whose first point is the point
    /// kicked by (1/Perturbation) times the null vector, 1e-3 away from the bifurcation point
    TEST(APALM_bifurcation_legacy_two_branches)
    {
        PitchforkApalm p(0, true);
        p.ap.solve(25);
        const index_t nb = p.ap.getHierarchy().nBranches();
        gsInfo << "APALM bifurcation, legacy switch: " << nb << " branches\n";
        CHECK(nb == 2);
        if (nb != 2)
            return;
        const std::vector<ToySol> b0 = p.ap.getFlatSolutions(0);
        const std::vector<ToySol> b1 = p.ap.getFlatSolutions(1);
        toyFundamentalGates(b0);
        CHECK(!b0.empty());
        CHECK(!b1.empty());
        if (b0.empty() || b1.empty() || b0.back().first.size() != 2 || b1[0].first.size() != 2)
            return;
        // the fundamental branch ends at the bifurcation point
        const gsVector<real_t> & Ustar = b0.back().first;
        const real_t Lstar = b0.back().second;
        CHECK(math::abs(Lstar - 1) <= 1e-8);
        const real_t kick = (b1[0].first - Ustar).norm();
        gsInfo << "  bifurcation point " << toyPoint(b0.back()) << ", first point of the new branch " << toyPoint(b1[0])
               << ", kick " << kick << "\n";
        CHECK(math::abs(kick - 1e-3) <= 1e-12);
        CHECK(math::abs(b1[0].second - Lstar) <= 1e-14);
    }

    /// A start point added with the point before it keeps both: the first job of the branch starts at
    /// the start point with the previous point as its history, and the call without a previous point
    /// uses the start point for both
    TEST(APALMData_start_point_with_previous)
    {
        typedef std::pair<gsVector<real_t>, real_t> sol_t;
        const sol_t start((gsVector<real_t>(2) << 1.0, 0.25).finished(), 1.5);
        const sol_t prev((gsVector<real_t>(2) << 0.75, -0.5).finished(), 1.25);

        gsAPALMData<real_t, sol_t> d;
        d.options().setInt("Verbose", 0);
        d.addStartPoint(real_t(0), start, prev);
        CHECK(!d.empty());
        const std::tuple<index_t, real_t, sol_t, sol_t> job = d.pop();
        CHECK(std::get<2>(job).first.size() == 2);
        CHECK(std::get<3>(job).first.size() == 2);
        if (std::get<2>(job).first.size() == 2 && std::get<3>(job).first.size() == 2)
        {
            // addStartPoint stores start and prev as given and pop() returns them, so the
            // values are copies.
            CHECK(std::get<2>(job).first == start.first);
            CHECK(std::get<2>(job).second == start.second);
            CHECK(std::get<3>(job).first == prev.first);
            CHECK(std::get<3>(job).second == prev.second);
        }

        gsAPALMData<real_t, sol_t> d2;
        d2.options().setInt("Verbose", 0);
        d2.addStartPoint(real_t(0), start);
        const std::tuple<index_t, real_t, sol_t, sol_t> job2 = d2.pop();
        CHECK(std::get<3>(job2).first.size() == 2);
        if (std::get<3>(job2).first.size() == 2)
        {
            // Without a previous point the start itself is stored again, a copy.
            CHECK(std::get<3>(job2).first == start.first);
            CHECK(std::get<3>(job2).second == start.second);
        }
    }

    namespace
    {
    /// gsAPALM with read access to its queue of start points
    class ApalmStartProbe : public gsAPALM<real_t>
    {
    public:
        using gsAPALM<real_t>::gsAPALM;
        size_t numStarts() const { return m_starts.size(); }
        const std::tuple<solution_t, real_t, bool, solution_t> & front() const { return m_starts.front(); }
    };
    } // anonymous namespace

    /// initialize() on a solver that stands at a converged point with a nonzero
    /// load factor queues exactly one start: the pair (solutionU(), solutionL())
    /// of that point, the arc length of the solver, no bifurcation flag, and the
    /// start itself as the previous point. The reference is the state of the
    /// solver read through its own accessors before the call.
    TEST(APALM_initialize_start_at_nonzero_load)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        // Truss T1 with the Riks preset, arc length 0.05, non-adaptive, plain Newton. Three
        // steps bring it to a converged point away from the unloaded origin, which the premise
        // below needs.
        T1Setup<gsALMRiks<real_t> > s(0.05, false, false, 1);
        for (index_t k = 0; k < 3; ++k)
            CHECK(s.solver.step() == gsStatus::Success);
        // Premise: the start load is not the default 0 that a hard-wired start would give
        CHECK(s.solver.solutionL() != 0);

        // The call under test: initialize() reads solutionU(), solutionL() and getLength() of
        // the solver and queues a start only if none is queued. The probe is built on this
        // solver and has no start of its own; no solve is run, so the queue is read as
        // initialize() left it.
        typedef std::pair<gsVector<real_t>, real_t> sol_t;
        gsAPALMData<real_t, sol_t> data;
        data.options().setInt("MaxLevel", 1);
        data.options().setInt("Verbose", 0);
        ApalmStartProbe ap(&s.solver, data);
        ap.initialize();

        CHECK_EQUAL(1u, ap.numStarts());
        if (ap.numStarts() == 1)
        {
            const std::tuple<sol_t, real_t, bool, sol_t> & st = ap.front();
            // The start is a copy of the solver state, so the comparisons are exact
            CHECK(singularBitEqual(std::get<0>(st).first, s.solver.solutionU()));
            CHECK(std::get<0>(st).second == s.solver.solutionL());
            CHECK(std::get<1>(st) == s.solver.getLength());
            CHECK(!std::get<2>(st));
            // The previous point of an initial start is the start itself (a copy)
            CHECK(singularBitEqual(std::get<3>(st).first, std::get<0>(st).first));
            CHECK(std::get<3>(st).second == std::get<0>(st).second);
        }
    }

    namespace
    {
    typedef std::pair<gsVector<real_t>, real_t> TagSol;

    /// True iff U is an export of the tag space: two state entries and a tag +1 or -1
    bool tagValid(const gsVector<real_t> & U)
    {
        return U.size() == 3 && (U(2) == 1 || U(2) == -1);
    }

    /// The state space of a plain vector space \a in with the export [u; +1]. The last
    /// entry is a sign tag, redundant as the sign of a quaternion: import accepts the tag
    /// +1 and -1 and drops it, and the difference of two exports is the difference of their
    /// states, so two exports that differ only in the tag have the difference zero. Anything of
    /// another size or with another tag is refused.
    gsFunctionalStateSpace<real_t> tagSpace(gsVectorStateSpace<real_t> & in)
    {
        typedef gsVector<real_t> Vec;
        return gsStateSpace<real_t>::fromOps(2,
            [&in](const Vec & d, real_t s) { return in.apply(d, s); },
            [&in]() { return in.commit(); },
            [&in]() { return in.rollback(); },
            [&in](Vec & U)
            {
                Vec u;
                in.exportWorking(u);
                U.resize(3);
                U.head(2) = u;
                U(2) = 1;
                return true;
            },
            [&in](const Vec & U)
            {
                if (!tagValid(U)) return false;
                const Vec h = U.head(2);
                return in.importCommitted(h);
            },
            [&in](Vec & x) { return in.magnitude(x); },
            false,
            [](const Vec &, gsSparseMatrix<real_t> &) { return true; },
            [](const Vec & a, const Vec & b, Vec & d)
            {
                if (!tagValid(a) || !tagValid(b)) return false;
                d = a.head(2) - b.head(2);
                return true;
            });
    }

    /// gsAPALM that can be given its start points, and reads the first job of its first branch
    class ApalmPushProbe : public ApalmStartProbe
    {
    public:
        using ApalmStartProbe::ApalmStartProbe;
        void pushStart(const TagSol & start, const real_t length, const bool bisected, const TagSol & previous)
        {
            m_starts.push(std::make_tuple(start, length, bisected, previous));
        }
    };

    /// The truss on the tag space, three plain steps, and a serial APALM that continues from a
    /// start point given by the test with a previous point. After serialSolve(4) the first job of the
    /// branch holds the previous point of the first computed solution.
    struct TagApalmRig
    {
        FacadeTrussRig                  rig;
        gsFunctionalStateSpace<real_t>  space;
        gsALMRiks<real_t>               alm;
        gsAPALMData<real_t, TagSol>     data;
        ApalmPushProbe                  ap;
        TagSol                          start;     ///< the point after three steps
        TagSol                          previous;  ///< the point after two steps

        static gsAPALMData<real_t, TagSol> makeData()
        {
            gsAPALMData<real_t, TagSol> d;
            d.options().setInt("MaxLevel", 1);
            d.options().setInt("Verbose", 0);
            return d;
        }

        TagApalmRig()
        : rig(), space(tagSpace(rig.space)), alm(rig.P, space), data(makeData()), ap(&alm, data)
        {
            gsOptionList opts = alm.options();
            opts.setReal("Length", 0.05);
            opts.setSwitch("AdaptiveLength", false);
            opts.setReal("TolF", T1_tol);
            opts.setReal("TolU", T1_tol);
            alm.setOptions(opts);
            alm.initialize();
            ap.options().setSwitch("SingularPoint", false);
            ap.options().setReal("BifLengthMultiplier", 1);
            for (index_t k = 0; k < 3; ++k)
            {
                if (k == 2)
                    previous = TagSol(alm.solutionU(), alm.solutionL());
                CHECK(alm.step() == gsStatus::Success);
            }
            start = TagSol(alm.solutionU(), alm.solutionL());
        }

        /// Starts a branch at \a start with the previous point \a prev and returns the first job of
        /// its data set (ID, length, start, previous) after serialSolve(4), which makes three steps
        std::tuple<index_t, real_t, TagSol, TagSol> firstJob(const TagSol & prev)
        {
            ap.pushStart(start, alm.getLength(), true, prev);
            ap.initialize();
            ap.serialSolve(4);
            // three steps, and a bisected start is not stored: three solutions
            CHECK_EQUAL(3, ap.getFlatSolutions(0).size());
            return ap.getHierarchy().branch(0).pop();
        }
    private:
        TagApalmRig(const TagApalmRig &);
        TagApalmRig & operator=(const TagApalmRig &);
    };
    } // anonymous namespace

    /// A new branch has a previous point of its own only if it differs from the start in the state
    /// space: serial gsAPALM compares them through solutionDifference. The tag space makes the
    /// vector comparison and the state-space comparison disagree: a previous point equal to the
    /// start in everything but the sign tag differs as a vector (premise) but not as a state
    /// (premise: the difference is exactly zero), so the first solution of the branch has no previous
    /// point of its own (its previous point is itself). With a previous point that differs in the state,
    /// the previous point of the first solution is the start of the branch, which is not stored
    /// as a solution itself (control, same load).
    TEST(APALM_start_compared_in_state_space)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        // (i) the previous point is the start with the other tag
        {
            TagApalmRig r;
            gsVector<real_t> Uflip = r.start.first;
            Uflip(2) = -1;
            // premises: different vectors, zero difference in the state space
            CHECK(!(Uflip == r.start.first));
            gsVector<real_t> d;
            CHECK(r.alm.solutionDifference(Uflip, r.start.first, d));
            CHECK(d == gsVector<real_t>::Zero(2));
            const std::tuple<index_t, real_t, TagSol, TagSol> job = r.firstJob(TagSol(Uflip, r.start.second));
            const TagSol & st = std::get<2>(job);
            const TagSol & pv = std::get<3>(job);
            // the previous point of the first solution is that solution itself, a copy
            CHECK(singularBitEqual(pv.first, st.first));
            CHECK(pv.second == st.second);
        }
        // (ii) control: the previous converged point, with the load of the start
        {
            TagApalmRig r;
            gsVector<real_t> d;
            // premise: the state differs, so solutionDifference is not zero
            CHECK(r.alm.solutionDifference(r.previous.first, r.start.first, d));
            CHECK(d.norm() > 0);
            const std::tuple<index_t, real_t, TagSol, TagSol> job
                = r.firstJob(TagSol(r.previous.first, r.start.second));
            const TagSol & st = std::get<2>(job);
            const TagSol & pv = std::get<3>(job);
            // the previous point of the first solution is the start of the branch, a copy
            CHECK(singularBitEqual(pv.first, r.start.first));
            CHECK(pv.second == r.start.second);
            CHECK(!singularBitEqual(pv.first, st.first));
        }
    }

    /// A previous point that the state space cannot compare with the start counts as different:
    /// the branch keeps the start as the previous point of its first solution. The tag 0 is not an
    /// export of the tag space, so solutionDifference refuses (premise).
    TEST(APALM_incomparable_previous_counts_as_different)
    {
        UNITTEST_TIME_CONSTRAINT(1000);
        TagApalmRig r;
        gsVector<real_t> Ubad = r.start.first;
        Ubad(2) = 0;
        gsVector<real_t> d;
        CHECK(!r.alm.solutionDifference(Ubad, r.start.first, d));
        const std::tuple<index_t, real_t, TagSol, TagSol> job = r.firstJob(TagSol(Ubad, r.start.second));
        const TagSol & pv = std::get<3>(job);
        CHECK(singularBitEqual(pv.first, r.start.first));
        CHECK(pv.second == r.start.second);
    }

    namespace
    {
    /// Reads the classification stored by the branch switch of an ALM preset
    template <class S>
    struct BranchSwitchProbe : S
    {
        using S::S;
        index_t bsType()    const { return this->m_BSType; }
        real_t  bsB11u()    const { return this->m_BSb11u; }
        real_t  bsStepLen() const { return this->m_BSStepLen; }
        bool    bsLocated() const { return this->m_SPLocated; }
    };

    /// A toy of the given kind whose singular point is located from a start off the fundamental branch
    /// (lambda = 1 - 1e-4, v = 1e-3, previous point 0.05 earlier), ready for switchBranch. The branch switch
    /// is the normal-form one at its default options unless legacySwitch.
    template <class ALM>
    std::unique_ptr<BranchSwitchProbe<ALM> > locatedToy(index_t kind, bool legacySwitch = false)
    {
        gsVector<real_t> F = (gsVector<real_t>(2) << 1, 0).finished();
        PitchforkApalm::Jacobian_t J = PitchforkApalm::jacobian(kind);
        PitchforkApalm::ALResidual_t R = PitchforkApalm::residual(kind);
        // the solver keeps copies of the operators and of the force
        std::unique_ptr<BranchSwitchProbe<ALM> > alm(new BranchSwitchProbe<ALM>(J, R, F));
        gsOptionList & o = alm->options();
        o.setReal("Length", 0.07);
        o.setSwitch("AdaptiveLength", false);
        o.setReal("TolF", 1e-10);
        o.setReal("TolU", 1e-10);
        o.setInt("MaxIter", 30);
        o.setString("Solver", "LU");
        o.setInt("BifurcationMethod", 1);
        o.setReal("SingularPointComputeTolE", 1e-10);
        if (legacySwitch)
            o.setSwitch("BranchSwitchNormalForm", false);
        alm->applyOptions();
        alm->initialize();
        const real_t l0 = 1 - 1e-4;
        const gsVector<real_t> U0 = (gsVector<real_t>(2) << l0, 1e-3).finished();
        const gsVector<real_t> Up = (gsVector<real_t>(2) << l0 - 0.05, 0).finished();
        alm->setSolution(U0, l0);
        alm->setPrevious(Up, l0 - 0.05);
        alm->isBifurcation(true);
        const gsStatus st = alm->computeSingularPoint(U0, l0, false, false, false);
        CHECK(st == gsStatus::Success);
        CHECK(alm->bsLocated());
        return alm;
    }
    } // anonymous namespace

    /// The other half of the new branch of a pitchfork is reached from the same bifurcation point by
    /// switchBranchSide: the located state is recommitted and the second step leaves on the opposite side,
    /// on the exact branch; the legacy switch has no halves
    TEST(Facade_switchBranchSide_toyP)
    {
        for (index_t kind = 0; kind <= 1; ++kind)
        {
            std::unique_ptr<BranchSwitchProbe<gsALMRiks<real_t> > > alm = locatedToy<gsALMRiks<real_t> >(kind);
            const gsVector<real_t> Uloc = alm->solutionU();
            const real_t Lloc = alm->solutionL();
            alm->switchBranch();
            CHECK(alm->branchSwitchPending());
            CHECK(alm->bsType() == 1);
            const index_t side1 = alm->branchSwitchSide();
            CHECK(alm->step() == gsStatus::Success);
            CHECK(alm->branchSwitchCheck() == 1);
            const gsVector<real_t> U1 = alm->solutionU();
            const real_t L1 = alm->solutionL();

            CHECK(alm->switchBranchSide(-side1));
            CHECK(alm->branchSwitchSide() == -side1);
            CHECK(alm->branchSwitchPending());
            // the bifurcation point is committed again before the second half starts
            CHECK(alm->solutionU().size() == Uloc.size());
            // The located state is recommitted from its stored copy, so U and lambda equal
            // Uloc and Lloc exactly.
            if (alm->solutionU().size() == Uloc.size())
                CHECK(alm->solutionU() == Uloc);
            CHECK(alm->solutionL() == Lloc);
            CHECK(alm->step() == gsStatus::Success);
            const gsVector<real_t> U2 = alm->solutionU();
            const real_t L2 = alm->solutionL();
            const real_t err = toyBranchError(kind, U2, L2);
            gsInfo << "switchBranchSide, kind " << kind << ": first half v " << U1(1) << " lambda " << L1
                   << ", second half v " << U2(1) << " lambda " << L2 << ", distance from the exact branch " << err
                   << ", check " << alm->branchSwitchCheck() << "\n";
            CHECK(err <= 1e-8);
            CHECK(U2(1) * U1(1) < 0);
            CHECK((L2 - Lloc) * (L1 - Lloc) > 0);
            CHECK(kind == 0 ? L2 > Lloc : L2 < Lloc);
            CHECK(alm->branchSwitchCheck() == 1);
            CHECK(!alm->switchBranchSide(2));
            CHECK(!alm->switchBranchSide(0));
        }

        std::unique_ptr<BranchSwitchProbe<gsALMRiks<real_t> > > leg = locatedToy<gsALMRiks<real_t> >(0, true);
        leg->switchBranch();
        CHECK(leg->bsType() == 0);
        CHECK(!leg->switchBranchSide(1));
        CHECK(!leg->switchBranchSide(-1));
        CHECK(!leg->branchSwitchPending());
    }

    namespace
    {
    /// Result of locating the fold of a fold toy and switching the branch there
    struct FoldRun
    {
        bool ok, located, locatedAfter, pending;
        index_t type, check;
        real_t lstar, b11u, stepLen;
        FoldRun() : ok(false), located(false), locatedAfter(true), pending(true), type(9), check(9),
                    lstar(0), b11u(0), stepLen(0) { }
    };

    /// Fold toys with a fold at u = 1, lambda = 2/3, F = e_0: kind 0 is F_int = (u - u^3/3, v - S), decoupled;
    /// kind 1 is F_int = (u - u^3/3, v - u^2/2, w - S), whose lateral dofs respond to u. The march from
    /// lambda = 0 stops at the stability change, the singular point is located and the branch switched.
    FoldRun foldToy(index_t kind, real_t len, real_t S)
    {
        FoldRun r;
        const index_t n = (kind == 0) ? 2 : 3;
        gsVector<real_t> F = gsVector<real_t>::Zero(n);
        F(0) = 1;
        PitchforkApalm::Jacobian_t J = [kind, n](const gsVector<real_t> & x, gsSparseMatrix<real_t> & K) -> bool
        {
            const real_t u = x(0);
            K.resize(n, n);
            K.setZero();
            K.insert(0, 0) = 1 - u * u;
            K.insert(1, 1) = 1;
            if (kind == 1)
            {
                K.insert(1, 0) = -u;
                K.insert(2, 2) = 1;
            }
            return true;
        };
        PitchforkApalm::ALResidual_t Res = [kind, S](const gsVector<real_t> & x, const real_t L, gsVector<real_t> & R) -> bool
        {
            const real_t u = x(0);
            R.resize(kind == 0 ? 2 : 3);
            R(0) = u - u * u * u / 3 - L;
            if (kind == 0)
                R(1) = x(1) - S;
            else
            {
                R(1) = x(1) - u * u / 2;
                R(2) = x(2) - S;
            }
            return true;
        };
        BranchSwitchProbe<gsALMRiks<real_t> > alm(J, Res, F);
        gsOptionList & o = alm.options();
        o.setReal("Length", len);
        o.setSwitch("AdaptiveLength", false);
        o.setReal("TolF", 1e-10);
        o.setReal("TolU", 1e-10);
        o.setInt("MaxIter", 30);
        o.setString("Solver", "LU");
        o.setInt("BifurcationMethod", 1);
        o.setReal("SingularPointComputeTolE", 1e-10);
        alm.applyOptions();
        alm.initialize();
        gsVector<real_t> U0 = gsVector<real_t>::Zero(n);
        U0(n - 1) = S;
        alm.setSolution(U0, 0);
        gsVector<real_t> Uold;
        real_t Lold = 0;
        bool found = false;
        for (index_t k = 0; k < 100000 && !found; ++k)
        {
            Uold = alm.solutionU();
            Lold = alm.solutionL();
            if (alm.step() != gsStatus::Success)
                break;
            found = alm.stabilityChange();
        }
        CHECK(found);
        if (!found)
            return r;
        alm.isBifurcation(true);
        const gsStatus sp = alm.computeSingularPoint(Uold, Lold, false, false, false);
        r.located = alm.bsLocated() && sp == gsStatus::Success;
        alm.switchBranch();
        r.ok = true;
        r.locatedAfter = alm.bsLocated();
        r.pending = alm.branchSwitchPending();
        r.type = alm.bsType();
        r.check = alm.branchSwitchCheck();
        r.b11u = alm.bsB11u();
        r.stepLen = alm.bsStepLen();
        r.lstar = alm.solutionL();
        return r;
    }
    } // anonymous namespace

    /// At a fold the normal-form switch does not apply: the classification (offset of the located point
    /// along the force against the last increment, BranchSwitchFoldTol) sends it to the legacy switch,
    /// which has no pending seed. The coupled toy has b11u of order one, so there the fold test, not the
    /// degenerate case b11u = 0, decides.
    TEST(Facade_fold_takes_legacy_switch)
    {
        const index_t kinds[11]  = {0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1};
        const real_t  lens[11]   = {0.1, 0.05, 0.01, 0.002, 0.0005, 0.01, 0.05, 0.05, 0.05, 0.05, 0.05};
        const real_t  shifts[11] = {0, 0, 0, 0, 0, 10, 100, 0, 10, 100, 1000};
        for (index_t c = 0; c < 11; ++c)
        {
            const FoldRun r = foldToy(kinds[c], lens[c], shifts[c]);
            CHECK(r.ok);
            if (!r.ok)
                continue;
            gsInfo << "fold toy " << kinds[c] << ", length " << lens[c] << ", S " << shifts[c] << ": located " << r.located
                   << ", lambda* " << r.lstar << ", b11u " << r.b11u << ", last increment " << r.stepLen
                   << ", type " << r.type << ", check " << r.check << "\n";
            CHECK(r.located);
            CHECK(!r.locatedAfter);
            CHECK(r.type == 0);
            CHECK(r.check == 0);
            CHECK(!r.pending);
            if (kinds[c] == 1)
            {
                // the fold test was reached with a nonzero projection of the force
                CHECK(math::abs(r.b11u) >= 0.5);
            }
        }
    }

    namespace
    {
    /// A located point off the fundamental branch of a pitchfork takes the normal-form switch with every
    /// path constraint, since its offset from the fundamental branch is small against the last increment;
    /// the new branch is then followed on the exact branch with |v| growing
    template <class ALM>
    void offBranchSwitch(const char * name)
    {
        std::unique_ptr<BranchSwitchProbe<ALM> > alm = locatedToy<ALM>(0);
        alm->switchBranch();
        gsInfo << "off-branch switch, " << name << ": b11u " << alm->bsB11u() << ", last increment " << alm->bsStepLen() << "\n";
        CHECK(alm->branchSwitchPending());
        CHECK(alm->bsType() == 1);
        real_t vOld = alm->solutionU().size() == 2 ? math::abs(alm->solutionU()(1)) : 0;
        for (index_t k = 0; k < 6; ++k)
        {
            CHECK(alm->step() == gsStatus::Success);
            if (k == 0)
            {
                CHECK(alm->branchSwitchCheck() == 1);
            }
            const gsVector<real_t> U = alm->solutionU();
            CHECK(U.size() == 2);
            if (U.size() != 2)
                return;
            const real_t err = toyBranchError(0, U, alm->solutionL());
            gsInfo << "  step " << k + 1 << ": v " << U(1) << " lambda " << alm->solutionL() << ", distance from the exact branch "
                   << err << "\n";
            CHECK(err <= 1e-8);
            CHECK(math::abs(U(1)) > vOld);
            vOld = math::abs(U(1));
        }
    }
    } // anonymous namespace

    /// The off-branch located point of the supercritical pitchfork takes the normal-form switch with Riks,
    /// Crisfield, consistent Crisfield and load control
    TEST(Facade_branch_switch_off_branch_point)
    {
        offBranchSwitch<gsALMRiks<real_t> >("Riks");
        offBranchSwitch<gsALMCrisfield<real_t> >("Crisfield");
        offBranchSwitch<gsALMConsistentCrisfield<real_t> >("consistent Crisfield");
        offBranchSwitch<gsALMLoadControl<real_t> >("load control");
    }

    /// The transcritical toy has an asymmetric new branch u = 1 + v, lambda = 1 + v - v^2/2: its bifurcation point
    /// splits into two halves on opposite sides, the first with the load rising and the second with it falling
    TEST(APALM_bifurcation_transcritical_splits)
    {
        PitchforkApalm p(0, true, 2, false);
        p.ap.solve(25);
        const index_t nb = p.ap.getHierarchy().nBranches();
        gsInfo << "APALM bifurcation, transcritical: " << nb << " branches\n";
        CHECK(nb == 3);
        if (nb != 3)
            return;
        const std::vector<ToySol> b0 = p.ap.getFlatSolutions(0);
        const std::vector<ToySol> b1 = p.ap.getFlatSolutions(1);
        const std::vector<ToySol> b2 = p.ap.getFlatSolutions(2);
        toyFundamentalGates(b0);
        // the first half passes its own fold, so there is no monotonicity gate
        const index_t s1 = toyNewBranchGates(2, b1, false);
        const index_t s2 = toyNewBranchGates(2, b2, false);
        CHECK(s1 != 0);
        CHECK(s2 != 0);
        CHECK(s1 * s2 < 0);
        CHECK(!b1.empty());
        CHECK(!b2.empty());
        if (b1.empty() || b2.empty())
            return;
        gsInfo << "  first points " << toyPoint(b1[0]) << " and " << toyPoint(b2[0]) << "\n";
        CHECK(b1[0].second > 1);
        CHECK(b2[0].second < 1);
    }
}
