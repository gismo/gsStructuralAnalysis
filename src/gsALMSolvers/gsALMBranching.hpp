 /** @file gsALMBranching.hpp

    @brief Stateless branch-point kernel, classification and finite-difference derivative kit for
    the arc-length method.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)
*/

#pragma once

#include <limits>
// Includes its own declarations so that this file is a self-contained translation unit; a no-op
// under #pragma once on both inclusion paths (header-only via the bottom of gsALMBranching.h, and
// library build via gsALM_.cpp).
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMBranching.h>

namespace gismo
{

/// max(‖K‖_1,‖K‖_∞) in one O(nnz) pass over the nonzeros: column sums give ‖K‖_1, row sums
/// (accumulated alongside) give ‖K‖_∞. RAW value, 0 for the zero matrix -- callers that need a
/// non-degenerate scale (gsALMBorderedSolver's border scale) floor it themselves; a kernel
/// residual (gsALMBranching::computeKernel's normK) must NOT be floored, since normK == 0 is the
/// signal that every residual is exactly 0 (e.g. the two-cylinder point, whose Jacobian is the
/// zero matrix at (0,0;1)). Free function template (not a class member): shared, unchanged, by
/// both gsALMBorderedSolver::compute and gsALMBranching::computeKernel.
template <class T>
T normInf1(const gsSparseMatrix<T> & K)
{
    const index_t n = K.rows();
    gsVector<T> rowSums = gsVector<T>::Zero(n);
    T colMax = 0;
    for (index_t k = 0; k != K.outerSize(); ++k)
    {
        T colSum = 0;
        for (typename gsSparseMatrix<T>::InnerIterator it(K,k); it; ++it)
        {
            const T v = math::abs(it.value());
            colSum += v;
            rowSums[it.row()] += v;
        }
        colMax = math::max(colMax, colSum);
    }
    const T rowMax = (n > 0) ? rowSums.maxCoeff() : T(0);
    return math::max(colMax, rowMax);
}

// ============================================================================================
// gsALMBorderedSolver
// ============================================================================================

template <class T>
gsALMBorderedSolver<T>::gsALMBorderedSolver()
: m_n(0), m_m(0), m_scale(1)
{}

template <class T>
bool gsALMBorderedSolver<T>::compute(const gsSparseMatrix<T> & K, const gsMatrix<T> & PhiLeft, const gsMatrix<T> & Phi)
{
    m_n = 0; m_m = 0; m_lu.reset();

    const index_t n = K.rows();
    if (n == 0 || K.cols() != n)
        return false;
    const index_t m = Phi.cols();
    if (m == 0 || Phi.rows() != n || PhiLeft.rows() != n || PhiLeft.cols() != m)
        return false;
    if (!Phi.allFinite() || !PhiLeft.allFinite())
        return false;

    const T raw = normInf1(K);
    const T s   = (raw > T(0)) ? raw : T(1);

    gsSparseEntries<T> entries;
    entries.reserve(static_cast<size_t>(K.nonZeros()) + 2*static_cast<size_t>(n)*static_cast<size_t>(m));

    for (index_t k = 0; k != n; ++k)
        for (typename gsSparseMatrix<T>::InnerIterator it(K,k); it; ++it)
            entries.add(it.row(), it.col(), it.value());

    for (index_t j = 0; j != m; ++j)
        for (index_t i = 0; i != n; ++i)
        {
            entries.add(i,   n+j, s*PhiLeft(i,j));
            entries.add(n+j, i,   s*Phi(i,j));
        }

    gsSparseMatrix<T> B(n+m, n+m);
    B.setFrom(entries);

    m_lu = typename gsSparseSolver<T>::uPtr(new typename gsSparseSolver<T>::LU());
    m_lu->compute(B);
    if (m_lu->info() != gsEigen::Success)
    {
        m_lu.reset();
        return false;
    }
    m_n = n; m_m = m; m_scale = s;
    return true;
}

template <class T>
bool gsALMBorderedSolver<T>::solve(const gsVector<T> & rhs, gsVector<T> & v, gsVector<T> & c) const
{
    if (!m_lu || rhs.size() != m_n)
        return false;

    gsMatrix<T> rhsAug(m_n + m_m, 1);
    rhsAug.topRows(m_n)    = rhs;
    rhsAug.bottomRows(m_m).setZero();

    const gsMatrix<T> sol = m_lu->solve(rhsAug);
    if (!sol.allFinite())
        return false;

    v = sol.topRows(m_n).col(0);
    c = m_scale * sol.bottomRows(m_m).col(0);
    return true;
}

template <class T>
index_t gsALMBorderedSolver<T>::size() const { return m_n; }

template <class T>
index_t gsALMBorderedSolver<T>::kernelDim() const { return m_m; }

// ============================================================================================
// gsALMBranching
// ============================================================================================

template <class T>
gsALMBranching<T>::gsALMBranching(const BranchJacobian_t & jac, const ALForce_t & forcing, const std::string & solver)
: m_jac(jac), m_forcing(forcing), m_Force(), m_solverName(solver), m_options(defaultOptions())
{}

template <class T>
gsALMBranching<T>::gsALMBranching(const BranchJacobian_t & jac, const gsVector<T> & Force, const std::string & solver)
: m_jac(jac), m_forcing(), m_Force(Force), m_solverName(solver), m_options(defaultOptions())
{}

/**
    @brief The option set with its documented defaults -- see the Options table in
    gsALMBranching's class documentation; read at call time by every method, never cached.

    FDStep and FDStep3 balance truncation against roundoff:
    - a CENTRAL FIRST difference (Fmumu, FpsiMu, Fpsipsi) has truncation error
      \f$O(\varepsilon^2)\|D^3\|\f$ and roundoff error \f$O(\mathrm{eps}\|K\|/\varepsilon)\f$, so the
      truncation+roundoff sum is minimised at \f$\varepsilon\sim\mathrm{eps}^{1/3}\f$ (Wouters (2019) (5.2)-(5.5),
      p. 110). The same balance is derived in Allgower & Georg, Introduction to Numerical Continuation Methods,
      (10.3.24)-(10.3.27), p. 110: a cancellation error \f$2C\delta/(2\varepsilon)\f$, with \f$\delta\f$ the
      relative machine error and C a typical magnitude of the function, against a truncation error
      \f$|\psi^{(3)}(0)|\varepsilon^2/6\f$, minimised up to O(1) factors at
      \f$\varepsilon\approx\delta^{1/3}\f$;
    - a SECOND difference (D3F, the 4-point polarised form) has truncation \f$O(\varepsilon^2)\f$
      and roundoff \f$O(\mathrm{eps}\|K\|/\varepsilon^2)\f$, minimised at
      \f$\varepsilon\sim\mathrm{eps}^{1/4}\f$ (Wouters (2019) p. 111, after (5.8)).
      Home-made (derived below): with truncation \f$C_1\varepsilon^2\f$ against roundoff
      \f$C_2\delta/\varepsilon^2\f$, \f$\mathrm{d}/\mathrm{d}\varepsilon(C_1\varepsilon^2 + C_2\delta/\varepsilon^2)
      = 2C_1\varepsilon - 2C_2\delta/\varepsilon^3 = 0\f$ gives \f$\varepsilon^4 = C_2\delta/C_1\f$, i.e.
      \f$\varepsilon\sim\delta^{1/4}\f$ with \f$\delta=\mathrm{eps}\f$. The rule is stated in Wouters (2019)
      p. 111, which cites Kelley (1995), where it is not stated; no textbook source for the fourth-root rule
      was found. The book cited above uses the cube root also for second differences (p. 90).
    Both steps are ABSOLUTE, in the units of U (and of L for the λ-derivatives) -- the same
    convention as gsALMBase's BranchTangentPerturbation -- until multiplied by the state-scale
    factors s_U = max(‖U‖₂,FDScaleFloor), s_L = max(|L|,FDScaleFloor): with FDScaleFloor = 1 and
    ‖U‖₂,|L| ≤ 1 (s_U = s_L = 1) every step is bit-identical to the unscaled form; otherwise the
    perturbation is RELATIVE to the state, ≈ FDStep (resp. FDStep3) per entry.
    Analogous state scaling: Trilinos LOCA `LOCA_DerivUtils.C` (epsVector, epsScalar), whose
    floor is additive rather than a max().

    Reference: M. Wouters, Automatic exploration techniques for the numerical continuation of large-scale nonlinear systems, PhD thesis, Universiteit Antwerpen, 19 Sep 2019, https://repository.uantwerpen.be/docman/irua/dbe220/161765.pdf
*/
template <class T>
gsOptionList gsALMBranching<T>::defaultOptions()
{
    gsOptionList opt;
    opt.addInt ("MaxKernelDim", "Requested branch-point multiplicity; the iteration block has "
      "size p = min(MaxKernelDim+1,n), one extra column measuring the gap", 2);
    opt.addInt ("KernelMaxIt", "Maximum number of block (subspace) inverse-iteration sweeps", 50);
    opt.addReal("KernelIterTol", "Block sweep stops once EITHER the rotation-blind full-block "
      "subspace change drops to this, OR both the certified-kernel-span change and the trailing "
      "singular values' relative change drop to this", 1e-8);
    opt.addReal("KernelTol", "Residual sigma_i/normK below which phi_i counts as a kernel vector. "
      "Must exceed the location error of (U*,L*): at a bisected point sigma ~= |dlambda/dL|*|L-L*|", 1e-6);
    opt.addReal("RangeTol", "The Ratio fallback's threshold: rangeResidual <= this decides F_mu in "
      "R(F_psi) only when the incoming tangent is inconclusive and F_mu is above the ZeroForceTol "
      "noise floor. Same quantity and default as gsALMBase's cosine test SingularPointTestTol", 1e-4);
    opt.addReal("LoadShareTol", "The incoming tangent's Euclidean load share, "
      "share = |Ldot|/sqrt(|Udot|^2+Ldot^2); share > LoadShareTol selects the Tangent rule, under "
      "which F_mu in R(F_psi) exactly (curve argument, see analyse()), whatever rangeResidual says. "
      "Same default as gsALMBase's BranchTangentTol. Meaningful only when U and L are commensurately "
      "scaled; under a secant of arclength ds at a fold, share ~= kappa*ds/2 (kappa = d^2L/ds^2)",
      1e-2);
    opt.addReal("ZeroForceTol", "The NoiseFloor rule, applied only when the tangent is inconclusive: "
      "|F_mu|_2 <= ZeroForceTol*normK*max(|U|_2,1) counts F_mu as round-off, i.e. 0, in every range. "
      "normK*|U| has the units of a force; for |U|<1 (e.g. the trivial branch U=0) the floor falls "
      "back to ZeroForceTol*normK, the units of K. F_mu is a sum of element contributions, each up "
      "to about |K|*|U| in magnitude, so its round-off is about c*eps*|K|*|U| with c the number of "
      "summed contributions per entry (c <~ 100 for FEM) and eps the machine epsilon; the default "
      "1e-12 ~= 4500*eps leaves a margin of ~50x over that round-off", 1e-12);
    opt.addReal("FDStep", "State-scaled step (units of U, or of L for the lambda-derivatives, "
      "times s_U resp. s_L -- see FDScaleFloor) for the first-difference FD kit (Fmumu, FpsiMu, "
      "Fpsipsi). A central first difference has truncation O(eps_step^2) and roundoff "
      "O(machineEps/eps_step), so the optimum is eps_step ~ machineEps^(1/3) (Allgower & Georg, "
      "Introduction to Numerical Continuation Methods, (10.3.24)-(10.3.27), p. 110)",
      math::pow(std::numeric_limits<T>::epsilon(), T(1)/T(3)));
    opt.addReal("FDStep3", "State-scaled step (times s_U -- see FDScaleFloor) for D3F and "
      "D3FMixed. A second difference has O(eps_step^2) "
      "truncation and O(machineEps/eps_step^2) roundoff, so the optimum is eps_step ~ machineEps^(1/4) "
      "(Wouters (2019) p. 111, after (5.8))", math::pow(std::numeric_limits<T>::epsilon(), T(1)/T(4)));
    opt.addReal("FDScaleFloor", "State-scale floor for the whole FD kit: s_U = max(|U|_2,FDScaleFloor), "
      "s_L = max(|L|,FDScaleFloor); FDStep and FDStep3 are multiplied by s_U (displacement "
      "steps) or s_L (load steps), so the relative perturbation per entry is ~= FDStep whenever "
      "|U|_2 >= FDScaleFloor. Absolute (in the units of U, resp. L) below the floor -- meaningful "
      "only for O(1)-scaled variables, the same convention as the ZeroForceTol floor max(|U|_2,1). "
      "At U*=0 the floor governs, so a unit-2-norm perturbation shrinks like 1/sqrt(n) under mesh "
      "refinement; keep FDScaleFloor proportional to sqrt(n) for a mesh comparison. A non-finite "
      "or <= 0 value is InvalidInput, checked before any callback", T(1));
    return opt;
}

template <class T>
gsMatrix<T> gsALMBranching<T>::_lcgBlock(index_t n, index_t p) const
{
    // Numerical Recipes 32-bit LCG (ranqd1, §7.1; constants seen in a secondary
    // source, not verified against the book), the same constants gsALMBase::_computeCriticalMode seeds its
    // own critical-mode inverse power iteration with. ONE continuous stream filled column-major:
    // column 0 (the first n draws) is bit-identical to that start vector, and every later
    // column continues the same stream rather than restarting from a nearby seed -- an LCG
    // started from s and s+1 gives nearly equal first entries, which would correlate the columns.
    gsMatrix<T> V(n, p);
    unsigned seed = 2463534242u;
    for (index_t j = 0; j != p; ++j)
        for (index_t i = 0; i != n; ++i)
        {
            seed = 1664525u*seed + 1013904223u;          // exact modulo 2^32
            V(i,j) = (T)( (index_t)(seed >> 8) ) / (T)16777216 - (T)0.5;
        }
    return V;
}

template <class T>
void gsALMBranching<T>::_orthonormalize(gsMatrix<T> & V) const
{
    // Modified Gram-Schmidt, two passes ("twice is enough"; Giraud et al. (2005), shown for classical
    // GS, not verified for MGS): a single classical-GS pass loses
    // orthogonality completely once the columns are nearly parallel, which is exactly the state
    // the shifted solve produces next to an exact kernel (see computeKernel's doxygen).
    const index_t p = V.cols();
    for (index_t pass = 0; pass != 2; ++pass)
        for (index_t j = 0; j != p; ++j)
        {
            for (index_t i = 0; i != j; ++i)
                V.col(j) -= V.col(i).dot(V.col(j)) * V.col(i);
            const T nrm = V.col(j).norm();
            if (nrm > (T)0 && math::isfinite(nrm))
                V.col(j) /= nrm;
            // else: a (near-)zero column survived both passes -- left unnormalised rather than
            // dividing by ~0 (the fallback, not a step of the documented algorithm).
        }
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::_ladder(const typename gsSparseSolver<T>::uPtr & solver, const gsSparseMatrix<T> & M,
                           const gsMatrix<T> & V0, gsMatrix<T> & W0, T & shift) const
{
    // Re-implementation of the diagonal shift retried inside gsALMBase's extended-system
    // factorisation, non-throwing: a rung is accepted only
    // when the factorisation succeeds AND its own first-sweep solve of V0 is finite in every
    // column, so a factorisation that "succeeds" numerically but returns garbage on this
    // particular block is rejected too.
    //
    // Home-made engineering constant: the rungs σ = 1e-12·dmax, 1e-10·dmax, 1e-8·dmax (dmax =
    // max(1,max_k|M_kk|); 1e-12, ×100 per attempt, 3 attempts). They guard an exactly or nearly
    // singular M on which the unshifted factorisation fails or returns a non-finite solve. The
    // floor of dmax at 1 is derived: for M = 0 (the two-cylinder point) dmax = 1 and M + σI = σI
    // is regular. The three values are those of the retry in gsALMBase's extended-system solve
    // (code: gsALMBase.hpp, factorizeShifted), whose comment gives its purpose (an inexact-Newton
    // perturbation) but no calibration; no calibration or measurement of 1e-12, the factor 100 or
    // the three attempts is recorded. Both paths are exercised: TEST(runA_d4w_double_ldlt) takes
    // a shifted rung (shift > 0), TEST(runC_near_singular_unshifted) the unshifted path
    // (shift == 0).
    shift = 0;
    solver->compute(M);
    if (solver->info() == gsEigen::Success)
    {
        W0 = solver->solve(V0);
        if (W0.allFinite())
            return status::Success;
    }

    const index_t n = M.rows();
    T dmax = 1; // floored at 1: what makes an exactly-zero Jacobian (two-cylinder) factorisable
    for (index_t k = 0; k != n; ++k)
        dmax = math::max(dmax, math::abs(M.coeff(k,k)));
    T sigma = static_cast<T>(1e-12) * dmax;

    gsSparseMatrix<T> Id(n, n);
    Id.setIdentity();
    for (index_t attempt = 0; attempt != 3; ++attempt, sigma *= static_cast<T>(100))
    {
        const gsSparseMatrix<T> Ms = M + sigma*Id;
        solver->compute(Ms);
        if (solver->info() == gsEigen::Success)
        {
            W0 = solver->solve(V0);
            if (W0.allFinite())
            {
                shift = sigma;
                return status::Success;
            }
        }
    }
    return status::FactorizationFailed;
}

template <class T>
bool gsALMBranching<T>::_isSelfAdjointOnly(const typename gsSparseSolver<T>::uPtr & solver) const
{
    // Reads one triangle only: gsALMBase.hpp's dynamic_cast list (SimplicialLDLT covers
    // SimplicialLLT, they are the same type).
    if (dynamic_cast<typename gsSparseSolver<T>::SimplicialLDLT*>(solver.get())) return true;
    if (dynamic_cast<typename gsSparseSolver<T>::CGDiagonal*>(solver.get()))     return true;
    if (dynamic_cast<typename gsSparseSolver<T>::CGIdentity*>(solver.get()))     return true;
#ifdef GISMO_WITH_PARDISO
    if (dynamic_cast<typename gsSparseSolver<T>::PardisoLDLT*>(solver.get()))    return true;
    if (dynamic_cast<typename gsSparseSolver<T>::PardisoLLT*>(solver.get()))     return true;
#endif
    return false;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::_stepScale(const gsVector<T> & U, const T L, T & sU, T & sL) const
{
    // Guard runs BEFORE any callback in every FD-kit method: a bad FDScaleFloor or an overflowed
    // norm must never reach a jac/forcing evaluation.
    const T floor = static_cast<T>(m_options.getReal("FDScaleFloor"));
    if (!math::isfinite(floor) || !(floor > T(0)))
        return status::InvalidInput;
    sU = math::max(U.norm(), floor);
    sL = math::max(math::abs(L), floor);
    if (!math::isfinite(sU) || !math::isfinite(sL)) // e.g. ||U||_2 overflowing from finite entries
        return status::InvalidInput;
    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::_fail(analysis & result, typename status::type code) const
{
    result.outcome      = code;
    result.type         = pointType::Unresolved;
    result.multiplicity = -1;
    return code;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::_assemble(const gsVector<T> & U, const T L, gsSparseMatrix<T> & K) const
{
    if (!m_jac)
        return status::InvalidInput;
    bool ok;
    try { ok = m_jac(U, L, K); } catch (...) { ok = false; }
    if (!ok || K.rows() != U.size() || K.cols() != U.size())
        return status::AssemblyFailed;
    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::_forcingNeg(const gsVector<T> & U, const T L, gsVector<T> & f) const
{
    if (m_forcing)
    {
        bool ok;
        try { ok = m_forcing(U, L, f); } catch (...) { ok = false; }
        if (!ok || f.size() != U.size())
            return status::AssemblyFailed;
        if (!f.allFinite())
            return status::AssemblyFailed;
        f = -f;
        return status::Success;
    }
    // Constant-Force path. An empty-forcing constructor call also lands here with m_Force left
    // at its default (empty) size, so this size check reproduces InvalidInput for that case too
    // without any extra state distinguishing the two constructors -- m_Force.size() == 0 is
    // rejected explicitly (not just via != U.size()) so that a genuinely empty U (U.size() == 0)
    // cannot slip an empty-forcing construction through as a vacuous Success.
    if (m_Force.size() == 0 || m_Force.size() != U.size())
        return status::InvalidInput;
    if (!m_Force.allFinite())
        return status::InvalidInput;
    f = -m_Force;
    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::computeKernel(const gsSparseMatrix<T> & K, bool transpose, kernelResult & result) const
{
    result = kernelResult();

    const index_t n = K.rows();
    if (n == 0 || K.cols() != n)
        return status::InvalidInput;

    const index_t MaxKernelDim = m_options.getInt("MaxKernelDim");
    if (MaxKernelDim < 1)
        return status::InvalidInput;
    const index_t KernelMaxIt   = m_options.getInt ("KernelMaxIt");
    if (KernelMaxIt < 1)
        return status::InvalidInput;
    const T       KernelIterTol = static_cast<T>(m_options.getReal("KernelIterTol"));
    const T       KernelTol     = static_cast<T>(m_options.getReal("KernelTol"));

    typename gsSparseSolver<T>::uPtr solver;
    try { solver = gsSparseSolver<T>::get(m_solverName); }
    catch (...) { return status::InvalidInput; }

    gsSparseMatrix<T> Mt;
    const gsSparseMatrix<T> * Mp = &K;
    if (transpose) { Mt = K.transpose(); Mp = &Mt; }
    const gsSparseMatrix<T> & M = *Mp;

    // max(||K||_1,||K||_inf) is invariant under transpose (the two norms swap), so it is computed
    // once from the operator M actually in use.
    result.normK = normInf1(M);
    if (!math::isfinite(result.normK))
        return status::InvalidInput; // an overflowed normK would make every residual read as 0

    const index_t p = std::min(MaxKernelDim + 1, n);
    gsMatrix<T> V = _lcgBlock(n, p);
    _orthonormalize(V);

    gsMatrix<T> W0;
    T shift = 0;
    const typename status::type ladderStatus = _ladder(solver, M, V, W0, shift);
    if (ladderStatus != status::Success)
        return ladderStatus;
    result.shift = shift;

    index_t iterations = 0;
    T dist = std::numeric_limits<T>::max();
    bool converged = false;
    gsMatrix<T> W;
    // State carried across sweeps for the two-clause stop rule: the previously certified
    // dimension/columns and the previous sweep's ascending singular values.
    index_t dPrev = -1;
    gsMatrix<T> certPrev;
    gsVector<T> sigmaPrev;
    T certChange = std::numeric_limits<T>::max(), trailChange = std::numeric_limits<T>::max();
    for (index_t k = 0; k < KernelMaxIt; ++k)
    {
        if (k == 0)
            W = W0; // reuse the ladder's own finiteness-tested solve -- sweep 1's W
        else
        {
            W = solver->solve(V);
            if (!W.allFinite())
                return status::FactorizationFailed;
        }
        _orthonormalize(W);
        // Home-made (derived below): rotation- and sign-blind subspace change. V (previous) and W
        // (new) are n×p with orthonormal columns and P = I − WWᵀ is an orthogonal projector, so
        // dist² = ‖PV‖_F² = tr(VᵀPV) = tr(VᵀV) − ‖WᵀV‖_F² = p − ‖WᵀV‖_F². W → WQ leaves WWᵀ
        // unchanged and V → VQ (Q orthogonal) gives ‖PVQ‖_F = ‖PV‖_F, so neither a rotation nor a
        // sign flip of the columns registers. dist = 0 ⇔ PV = 0 ⇔ span V ⊆ span W, i.e. equal
        // spans, both having dimension p. Forming sqrt(1−cos²θ) instead would cancel: cos θ =
        // 1 − θ²/2 + O(θ⁴) rounds to 1 once θ²/2 is below the unit roundoff, i.e. θ ≲ sqrt(eps)
        // ≈ 1.5e-8 in double. Assumes orthonormal V and W up to rounding; _orthonormalize leaves
        // a (near-)zero column unnormalised.
        // Home-made; derivation open: that dist bounds the sine of the largest principal angle
        // from above (computeKernel's doxygen) is the principal-angle identity, not derived here.
        dist = (V - W*(W.transpose()*V)).norm();
        V = W;
        ++iterations;

        // Refined-Ritz on THIS sweep's V, every sweep: certifies the leading d_k columns and
        // measures how they, and the residual gap beyond them, changed since the previous sweep.
        // This is what lets the loop stop once the CERTIFIED kernel span and the trailing
        // residual have both settled, even while a near-degenerate trailing pair keeps rotating
        // inside its own eigenspace (dist alone never settles there) -- see the class doxygen.
        // O(nnz*p + n*p^2) extra work per sweep, the same cost as the post-loop extraction below.
        const gsMatrix<T> Zw = M * V;
        if (!Zw.allFinite())
            return status::InvalidInput; // same status as the identical post-loop guard below
        typename gsMatrix<T>::JacobiSVD svdW = Zw.jacobiSvd(gsEigen::ComputeFullV);
        const gsMatrix<T> & VsvdW = svdW.matrixV();
        gsMatrix<T> VsvdWRev(p,p);
        gsVector<T> sigmaK(p);
        for (index_t i = 0; i != p; ++i)
        {
            VsvdWRev.col(i) = VsvdW.col(p-1-i);
            sigmaK[i]       = svdW.singularValues()[p-1-i];
        }
        const gsMatrix<T> C = V * VsvdWRev; // this sweep's refined-Ritz block, ascending sigma

        index_t dCur = 0;
        while (dCur != p && (result.normK > T(0) ? sigmaK[dCur]/result.normK : T(0)) <= KernelTol)
            ++dCur;
        const gsMatrix<T> Cd = C.leftCols(dCur);

        if (dCur == 0)
            certChange = T(0);
        else if (dPrev == dCur)
            certChange = (certPrev - Cd*(Cd.transpose()*certPrev)).norm();
        else
            certChange = std::numeric_limits<T>::max(); // first sweep, or the certified d changed

        if (dCur == p) // no trailing columns
            trailChange = T(0);
        else if (iterations == 1) // first sweep: no previous sigma to compare
            trailChange = std::numeric_limits<T>::max();
        else
        {
            T maxRel = 0;
            for (index_t i = dCur; i != p; ++i)
            {
                const T sk  = sigmaK[i];
                const T skm = sigmaPrev[i];
                const T term = (sk == T(0) && skm == T(0)) ? T(0) : math::abs(sk - skm) / sk;
                maxRel = math::max(maxRel, term);
            }
            trailChange = maxRel;
        }

        dPrev     = dCur;
        certPrev  = Cd;
        sigmaPrev = sigmaK;

        // Home-made (derived below): the two-clause stop rule. Let M be symmetric with λ ≠ 0, x and
        // y orthonormal eigenvectors with eigenvalues λ and µ, and b = cosθ·x + sinθ·y. Then
        // ‖Mb‖² = λ²cos²θ + µ²sin²θ. Inside a ±λ pair (µ = −λ), ‖Mb‖ = |λ| for every θ: σ settles
        // while b, and with it dist, keeps rotating; this is the case the second clause is for.
        // Otherwise the relative deviation of σ from |λ| is (‖Mb‖²−λ²)/(2λ²) + O(θ⁴) =
        // θ²(µ²−λ²)/(2λ²), quadratic in θ, so a deviation δ corresponds to
        // θ ≈ sqrt(2δλ²/|µ²−λ²|): about 1e-4 for δ = 1e-8 when |µ²−λ²|/λ² is O(1). Assumptions:
        // symmetric M, b within the span of two eigenvectors, an O(1) relative gap |µ²−λ²|/λ².
        // Home-made; derivation open: that a σ-change of KernelIterTol "certifies a ~1e-4
        // vector-angle accuracy" (computeKernel's doxygen) also assumes that the change between two
        // sweeps bounds the remaining error, which is not derived here.
        // Home-made engineering constant: one tolerance, KernelIterTol = 1e-8, serves both
        // clauses. The recorded case is TEST(kernel_stop_clause2_and_first_sweep) in
        // gsALMBranching_test.cpp: K = diag(0,0,0.5,−0.5,5) converges by the second clause within
        // 20 sweeps while subspaceChange stays above 1e-7. No other calibration is recorded.
        if (dist <= KernelIterTol || (certChange <= KernelIterTol && trailChange <= KernelIterTol))
        {
            converged = true;
            break;
        }
    }
    result.iterations         = iterations;
    result.subspaceChange     = dist;
    result.converged          = converged;
    result.certifiedChange    = certChange;
    result.trailingSigmaChange= trailChange;

    // Refined-Ritz extraction: Z = M*V once, reused both for the SVD and (via linearity,
    // M*block = M*V*Vsvd = Z*Vsvd) for the Ritz values -- avoiding a second sparse-dense product.
    const gsMatrix<T> Z = M * V;
    // A self-adjoint-only solver reads one triangle of K, and normInf1's std::max drops NaN, so a
    // non-finite entry in the other triangle first surfaces here.
    if (!Z.allFinite())
        return status::InvalidInput;
    typename gsMatrix<T>::JacobiSVD svd = Z.jacobiSvd(gsEigen::ComputeFullV);
    const gsMatrix<T> & Vsvd = svd.matrixV(); // p x p, singular values DESCENDING

    gsMatrix<T> VsvdRev(p,p);
    gsVector<T> svAsc(p);
    for (index_t i = 0; i != p; ++i)
    {
        VsvdRev.col(i) = Vsvd.col(p-1-i);
        svAsc[i]       = svd.singularValues()[p-1-i];
    }

    result.block          = V * VsvdRev;
    result.singularValues = svAsc;
    if (result.normK > T(0))
        result.residuals = svAsc / result.normK;
    else
        result.residuals = gsVector<T>::Zero(p);

    // Home-made (derived below): Ritz values. MB = Z·VsvdRev = M·V·VsvdRev = M·block by
    // associativity. V has orthonormal columns and VsvdRev is orthogonal, so every column φ_i of
    // block is a unit vector and ritz_i = φ_iᵀMφ_i is its Rayleigh quotient; Cauchy–Schwarz gives
    // |ritz_i| ≤ σ_i, so a certified column has |ritz_i| ≤ KernelTol·normK. In a ±λ pair of a
    // symmetric M, b = cosθ·x + sinθ·y has bᵀMb = λ(cos²θ − sin²θ) = λcos2θ, which covers
    // [−λ,λ]: the "anything in [−λ,λ]" of the ritzValues warning. Orthonormality holds up to
    // rounding.
    const gsMatrix<T> MB = Z * VsvdRev; // == M * result.block
    gsVector<T> ritz(p);
    for (index_t i = 0; i != p; ++i)
        ritz[i] = result.block.col(i).dot(MB.col(i));
    result.ritzValues = ritz;

    index_t dim = 0;
    while (dim != p && result.residuals[dim] <= KernelTol)
        ++dim;
    result.dim        = dim;
    result.basis       = result.block.leftCols(dim);
    // Home-made (derived below): the gap ratio, a diagnostic only. singularValues is ascending, so
    // 0 ≤ σ_{d−1}/σ_d ≤ 1, and for normK > 0 the ratio equals residuals[d−1]/residuals[d] because
    // normK cancels: it does not depend on the scale of K. Column d exists only because
    // p = MaxKernelDim+1 exceeds d whenever d ≤ MaxKernelDim (when MaxKernelDim+1 ≤ n, so that p = MaxKernelDim+1); that is the reason for
    // the extra column. A small ratio separates the certified kernel from the first non-kernel
    // residual; TEST(runA_d4w_double_ldlt) checks gapRatio ≤ 1e-10 at its point.
    result.gapMeasured = (dim >= 1 && dim < p);
    result.gapRatio    = (result.gapMeasured && result.singularValues[dim] > T(0))
                        ? result.singularValues[dim-1] / result.singularValues[dim] : T(0);

    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::_analyse(const gsVector<T> & U, const T L, bool selfAdjoint,
                            const gsVector<T> * tangentU0, const T tangentL0, analysis & result) const
{
    result = analysis();
    result.leftIsRight = selfAdjoint;

    if (!U.allFinite() || !math::isfinite(L))
        return _fail(result, status::InvalidInput);

    const bool hasTangent = (tangentU0 != nullptr);
    const T RangeTol = static_cast<T>(m_options.getReal("RangeTol"));
    T LoadShareTol = 0, ZeroForceTol = 0, share = 0; // meaningless on the no-tangent path

    if (hasTangent)
    {
        if (tangentU0->size() != U.size())
            return _fail(result, status::InvalidInput);
        if (!tangentU0->allFinite() || !math::isfinite(tangentL0))
            return _fail(result, status::InvalidInput);
        // The plain Euclidean tangent norm (the same normalisation gsALMBase's incoming-tangent
        // handling uses, ahead of its own arclength-metric load-share test): a positive multiple
        // of the tangent direction gives the same value regardless of the caller's metric.
        const T nrm = math::sqrt(tangentU0->squaredNorm() + tangentL0*tangentL0);
        if (!(nrm > T(0)) || !math::isfinite(nrm)) // covers a zero tangent and ||U-dot|| >~ 1e154
            return _fail(result, status::InvalidInput);
        LoadShareTol = static_cast<T>(m_options.getReal("LoadShareTol"));
        ZeroForceTol = static_cast<T>(m_options.getReal("ZeroForceTol"));
        if (!math::isfinite(LoadShareTol) || LoadShareTol < T(0))
            return _fail(result, status::InvalidInput);
        if (!math::isfinite(ZeroForceTol) || ZeroForceTol < T(0))
            return _fail(result, status::InvalidInput);
        if (!math::isfinite(RangeTol) || RangeTol < T(0))
            return _fail(result, status::InvalidInput);
        share = math::abs(tangentL0) / nrm; // the Euclidean load share
        result.tangentLoadShare = share;
    }

    typename gsSparseSolver<T>::uPtr solver;
    try { solver = gsSparseSolver<T>::get(m_solverName); }
    catch (...) { return _fail(result, status::InvalidInput); }

    if (!selfAdjoint && _isSelfAdjointOnly(solver))
        return _fail(result, status::InvalidInput);

    gsSparseMatrix<T> K;
    typename status::type st = _assemble(U, L, K);
    if (st != status::Success)
        return _fail(result, st);

    st = computeKernel(K, false, result.right);
    if (st != status::Success)
        return _fail(result, st);

    if (selfAdjoint)
        result.left = result.right;
    else
    {
        st = computeKernel(K, true, result.left);
        if (st != status::Success)
            return _fail(result, st);
    }

    st = _forcingNeg(U, L, result.Fmu);
    if (st != status::Success)
        return _fail(result, st);

    const index_t d       = result.right.dim;
    const T       FmuNorm = result.Fmu.norm();
    // The extra left.basis.cols() > 0 guard (beyond d == right.dim > 0) matters on a
    // !selfAdjoint mismatch (left.dim != right.dim, caught below as Unresolved): an empty
    // left.basis must not reach maxCoeff()/norm() on a zero-length vector.
    if (d > 0 && result.left.basis.cols() > 0)
    {
        const gsMatrix<T> Phimu = result.left.basis;
        const gsVector<T> proj  = Phimu.transpose() * result.Fmu;
        result.rangeResidualAbs = proj.norm(); // ||Phi-check^T F_mu||, unnormalised: needs no FmuNorm > 0
        if (FmuNorm > T(0))
        {
            result.rangeResidual     = proj.cwiseAbs().maxCoeff() / FmuNorm;
            result.rangeResidualNorm = proj.norm() / FmuNorm;
        }
    }

    const T floor = ZeroForceTol * result.right.normK * math::max(U.norm(), T(1)); // NoiseFloor threshold
    if (hasTangent && !math::isfinite(floor)) // U.norm() overflowed; caught before the rule is chosen
        return _fail(result, status::InvalidInput);

    typename rangeRule::type rule;
    if      (!hasTangent)           rule = rangeRule::AssumedNoTangent;
    else if (share > LoadShareTol)  rule = rangeRule::Tangent;
    else if (FmuNorm <= floor)      rule = rangeRule::NoiseFloor;
    else                            rule = rangeRule::Ratio;
    result.rule          = rule;
    result.FmuInRange    = (rule != rangeRule::Ratio) || (result.rangeResidual <= RangeTol);
    result.rangeVerified = hasTangent;

    const index_t p = result.right.block.cols();
    const index_t n = K.rows();
    if (d == p && p < n)
    {
        result.type = pointType::Unresolved; result.multiplicity = -1;
    }
    else if (!selfAdjoint && result.left.dim != d)
    {
        result.type = pointType::Unresolved; result.multiplicity = -1;
    }
    else if (d == 0)
    {
        result.type = pointType::Regular; result.multiplicity = 0;
    }
    else if (d == 1)
    {
        result.type = result.FmuInRange ? pointType::Simple : pointType::TurningPoint;
        result.multiplicity = result.FmuInRange ? 1 : 0;
    }
    else if (d == 2)
    {
        result.type = result.FmuInRange ? pointType::Double : pointType::DoubleKernelMultiplicityOne;
        result.multiplicity = result.FmuInRange ? 2 : 1;
    }
    else // d >= 3
    {
        result.type = pointType::HigherOrder;
        result.multiplicity = result.FmuInRange ? d : d-1;
    }

    if (d >= 1 && result.FmuInRange && result.type != pointType::Unresolved)
    {
        result.bordered = memory::make_shared(new gsALMBorderedSolver<T>());
        if (!result.bordered->compute(K, result.left.basis, result.right.basis))
            return _fail(result, status::FactorizationFailed);
        const gsVector<T> negFmu = -result.Fmu;
        if (!result.bordered->solve(negFmu, result.v0, result.v0Multiplier))
            return _fail(result, status::FactorizationFailed);
        result.v0Computed = true;
    }

    if (hasTangent && result.v0Computed)
    {
        if (tangentL0 == T(0))
        {
            result.v0FromTangentComputed = false;
        }
        else
        {
            gsVector<T> v = (*tangentU0) / tangentL0;
            const gsMatrix<T> & Phi = result.right.basis;
            v -= Phi * (Phi.transpose() * v);

            result.v0FromTangent         = v;
            result.v0FromTangentComputed = true;
            const T nv0    = result.v0.norm();
            const T nvt    = v.norm();
            const T denom  = math::max(nv0, nvt);
            result.v0TangentRelDiff = (denom > T(0)) ? (v - result.v0).norm() / denom : T(0);
        }
    }

    // An overflowed FmuNorm slips past the guard above (FmuNorm > floor is still true, and
    // rangeResidual = finite/inf reads as exactly 0) unless it is checked explicitly here too.
    if (!math::isfinite(FmuNorm) ||
        !math::isfinite(result.rangeResidual) || !math::isfinite(result.rangeResidualNorm) ||
        !math::isfinite(result.rangeResidualAbs) || !math::isfinite(result.v0TangentRelDiff))
        return _fail(result, status::InvalidInput);

    // d = 0: K is non-singular, so R(K) = R^n and the range question is vacuous. Overrides the
    // hybrid rule above, explicitly (the hybrid rule already reads "in range" at d == 0 too,
    // since rangeResidual/rangeResidualNorm are both left at their 0 default, but that is an
    // accident of the defaults, not a guarantee -- state it here rather than rely on it). Only
    // reached on the Success path below: a call that fails at d = 0 keeps the rule the hybrid
    // rule chose above.
    if (d == 0)
    {
        result.rule       = rangeRule::NotApplicable;
        result.FmuInRange = true;
    }

    result.outcome = status::Success;
    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::analyse(const gsVector<T> & U, const T L, bool selfAdjoint, analysis & result) const
{
    return _analyse(U, L, selfAdjoint, nullptr, T(0), result);
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::analyse(const gsVector<T> & U, const T L, bool selfAdjoint,
                           const gsVector<T> & tangentU0, const T tangentL0, analysis & result) const
{
    return _analyse(U, L, selfAdjoint, &tangentU0, tangentL0, result);
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::Fmu(const gsVector<T> & U, const T L, gsVector<T> & result) const
{
    if (!U.allFinite() || !math::isfinite(L))
        return status::InvalidInput;
    return _forcingNeg(U, L, result);
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::Fmumu(const gsVector<T> & U, const T L, gsVector<T> & result) const
{
    if (!U.allFinite() || !math::isfinite(L))
        return status::InvalidInput;
    T sU, sL;
    typename status::type sst = _stepScale(U, L, sU, sL); // before ANY callback, incl. the zero-result path
    if (sst != status::Success) return sst;
    if (!m_forcing)
    {
        // F_mu is independent of L on the constant-Force path, so Fmumu is exactly zero -- but
        // still validate m_Force against U as every other method on this path does (m_Force.size()
        // == 0 is rejected explicitly so an empty-forcing construction cannot slip through on a
        // genuinely empty U). _forcingNeg is never called on this path, so a non-finite m_Force
        // must be rejected here explicitly too.
        if (m_Force.size() == 0 || m_Force.size() != U.size() || !m_Force.allFinite())
            return status::InvalidInput;
        result = gsVector<T>::Zero(U.size());
        return status::Success;
    }
    const T eps = static_cast<T>(m_options.getReal("FDStep")) * sL;
    gsVector<T> fp, fm;
    typename status::type st = _forcingNeg(U, L+eps, fp);
    if (st != status::Success) return st;
    st = _forcingNeg(U, L-eps, fm);
    if (st != status::Success) return st;
    result = (fp - fm) / (2*eps);
    if (!result.allFinite())
        return status::InvalidInput;
    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::FpsiMu(const gsVector<T> & U, const T L, const gsVector<T> & a, gsVector<T> & result) const
{
    if (a.size() != U.size())
        return status::InvalidInput;
    // Must precede the a == 0 short-circuit: a NaN a fails squaredNorm() == 0 and would otherwise
    // fall through uncaught.
    if (!U.allFinite() || !math::isfinite(L) || !a.allFinite())
        return status::InvalidInput;
    T sU, sL;
    typename status::type sst = _stepScale(U, L, sU, sL); // before ANY callback, incl. the a==0 path
    if (sst != status::Success) return sst;
    if (a.squaredNorm() == T(0))
    {
        result = gsVector<T>::Zero(U.size());
        return status::Success;
    }
    const T eps = static_cast<T>(m_options.getReal("FDStep")) * sL;
    gsSparseMatrix<T> Jp, Jm;
    typename status::type st = _assemble(U, L+eps, Jp);
    if (st != status::Success) return st;
    st = _assemble(U, L-eps, Jm);
    if (st != status::Success) return st;
    result = ((Jp - Jm) * a) / (2*eps);
    if (!result.allFinite())
        return status::InvalidInput;
    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::Fpsipsi(const gsVector<T> & U, const T L, const gsVector<T> & a, const gsVector<T> & b,
                           gsVector<T> & result) const
{
    if (a.size() != U.size() || b.size() != U.size())
        return status::InvalidInput;
    if (!U.allFinite() || !math::isfinite(L) || !a.allFinite() || !b.allFinite())
        return status::InvalidInput;
    T sU, sL;
    typename status::type sst = _stepScale(U, L, sU, sL); // before ANY callback, incl. the a==0 path
    if (sst != status::Success) return sst;
    if (a.squaredNorm() == T(0))
    {
        result = gsVector<T>::Zero(U.size());
        return status::Success;
    }
    const T eps = static_cast<T>(m_options.getReal("FDStep"));
    const T h   = (eps*sU) / a.norm();
    gsSparseMatrix<T> Jp, Jm;
    typename status::type st = _assemble(U + h*a, L, Jp);
    if (st != status::Success) return st;
    st = _assemble(U - h*a, L, Jm);
    if (st != status::Success) return st;
    result = ((Jp - Jm) * b) / (2*h);
    if (!result.allFinite())
        return status::InvalidInput;
    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::D3F(const gsVector<T> & U, const T L, const gsVector<T> & a, const gsVector<T> & b,
                       const gsVector<T> & c, gsVector<T> & result) const
{
    if (a.size() != U.size() || b.size() != U.size() || c.size() != U.size())
        return status::InvalidInput;
    if (!U.allFinite() || !math::isfinite(L) || !a.allFinite() || !b.allFinite() || !c.allFinite())
        return status::InvalidInput;
    T sU, sL;
    typename status::type sst = _stepScale(U, L, sU, sL); // before ANY callback, incl. the a==0/b==0 path
    if (sst != status::Success) return sst;
    if (a.squaredNorm() == T(0) || b.squaredNorm() == T(0))
    {
        result = gsVector<T>::Zero(U.size());
        return status::Success;
    }
    const T eps3 = static_cast<T>(m_options.getReal("FDStep3"));
    const T h    = (eps3*sU) / math::max(a.norm(), b.norm());
    gsSparseMatrix<T> Jpp, Jpm, Jmp, Jmm;
    typename status::type st;
    st = _assemble(U + h*a + h*b, L, Jpp); if (st != status::Success) return st;
    st = _assemble(U + h*a - h*b, L, Jpm); if (st != status::Success) return st;
    st = _assemble(U - h*a + h*b, L, Jmp); if (st != status::Success) return st;
    st = _assemble(U - h*a - h*b, L, Jmm); if (st != status::Success) return st;
    result = ((Jpp - Jpm - Jmp + Jmm) * c) / (4*h*h);
    if (!result.allFinite())
        return status::InvalidInput;
    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::D3FMixed(const gsVector<T> & U, const T L,
                            const gsVector<T> & a, const T aL,
                            const gsVector<T> & b, const T bL,
                            const gsVector<T> & c, const T cL, gsVector<T> & result) const
{
    if (a.size() != U.size() || b.size() != U.size() || c.size() != U.size())
        return status::InvalidInput;
    if (!U.allFinite() || !math::isfinite(L) || !a.allFinite() || !b.allFinite() || !c.allFinite()
        || !math::isfinite(aL) || !math::isfinite(bL) || !math::isfinite(cL))
        return status::InvalidInput;
    T sU, sL;
    typename status::type sst = _stepScale(U, L, sU, sL); // before ANY callback, incl. the zero path
    if (sst != status::Success) return sst;
    if ((a.squaredNorm() == T(0) && aL == T(0)) || (b.squaredNorm() == T(0) && bL == T(0)))
    {
        result = gsVector<T>::Zero(U.size());
        return status::Success;
    }
    const T eps3 = static_cast<T>(m_options.getReal("FDStep3"));
    const T nuA  = math::max(a.norm(), math::abs(aL)*sU/sL);
    const T nuB  = math::max(b.norm(), math::abs(bL)*sU/sL);
    const T t    = (eps3*sU) / math::max(nuA, nuB);

    // Jacobian half, assembled at exactly D3F's four points with exactly D3F's variable names
    // and combined the SAME way -- (Jpp-Jpm-Jmp+Jmm)*c BEFORE dividing -- so this is bit-
    // identical to D3F's `((Jpp - Jpm - Jmp + Jmm) * c) / (4*h*h)` whenever cL == 0 (aL = bL = 0
    // already makes t == D3F's h and the four points collapse to D3F's U +/- h*a +/- h*b, L).
    gsSparseMatrix<T> Jpp, Jpm, Jmp, Jmm;
    typename status::type st;
    st = _assemble(U + t*a + t*b, L + t*aL + t*bL, Jpp); if (st != status::Success) return st;
    st = _assemble(U + t*a - t*b, L + t*aL - t*bL, Jpm); if (st != status::Success) return st;
    st = _assemble(U - t*a + t*b, L - t*aL + t*bL, Jmp); if (st != status::Success) return st;
    st = _assemble(U - t*a - t*b, L - t*aL - t*bL, Jmm); if (st != status::Success) return st;
    gsVector<T> Gnum = (Jpp - Jpm - Jmp + Jmm) * c;

    // F_mu half: the forcing calls are skipped entirely when cL == 0 (not multiplied by 0), which
    // is what keeps the cL == 0 path bit-identical to D3F above (no forcing callback at all).
    if (cL != T(0))
    {
        gsVector<T> fpp, fpm, fmp, fmm;
        st = _forcingNeg(U + t*a + t*b, L + t*aL + t*bL, fpp); if (st != status::Success) return st;
        st = _forcingNeg(U + t*a - t*b, L + t*aL - t*bL, fpm); if (st != status::Success) return st;
        st = _forcingNeg(U - t*a + t*b, L - t*aL + t*bL, fmp); if (st != status::Success) return st;
        st = _forcingNeg(U - t*a - t*b, L - t*aL - t*bL, fmm); if (st != status::Success) return st;
        Gnum += cL * (fpp - fpm - fmp + fmm);
    }
    result = Gnum / (4*t*t);
    if (!result.allFinite())
        return status::InvalidInput;
    return status::Success;
}

template <class T>
void gsALMBranching<T>::_relationResiduals(const gsMatrix<T> & B, const gsMatrix<T> & a, const gsMatrix<T> & y,
                                           gsVector<T> & rel, gsVector<T> & relScaled, T & maxRelScaled,
                                           T & thesisMin, T & p)
{
    const T b1 = B(0,0), b3 = B(0,1), b2 = B(1,1);
    const index_t k = a.cols() - 1;

    rel.resize(k+2);
    for (index_t i = 0; i <= k+1; ++i)
    {
        const T aPrev2 = (i-1 >= 0 && i-1 <= k) ? a(1,i-1) : T(0); // a_{i-1}^(k,2)
        const T aCur2  = (i   <= k)             ? a(1,i)   : T(0); // a_i^(k,2)
        const T aCur1  = (i   <= k)             ? a(0,i)   : T(0); // a_i^(k,1)
        rel[i] = b1*aPrev2 + b3*aCur2 - b2*aCur1;
    }

    typename gsMatrix<T>::JacobiSVD svdB = B.jacobiSvd();
    const T normB = svdB.singularValues()[0];

    T maxY = 0;
    for (index_t i = 0; i <= k; ++i)
        maxY = math::max(maxY, y.col(i).norm());
    const T S = normB * maxY;
    relScaled    = (S > T(0)) ? gsVector<T>(rel / S) : gsVector<T>::Zero(k+2);
    maxRelScaled = relScaled.cwiseAbs().maxCoeff();

    const T m1 = math::abs(b2*a(0,0) - b3*a(1,0));
    const T m2 = math::abs(a(1,k));
    T m3 = std::numeric_limits<T>::max();
    for (index_t i = 1; i <= k; ++i)
        m3 = math::min(m3, math::abs(b1*a(1,i-1) + b3*a(1,i) - b2*a(0,i)));
    thesisMin = math::min(m1, math::min(m2, m3));

    const index_t N = 3600;
    T maxAbsDet = 0;
    for (index_t m = 0; m != N; ++m)
    {
        const T theta = static_cast<T>(m) * static_cast<T>(EIGEN_PI) / static_cast<T>(N);
        const T c = math::cos(theta), s = math::sin(theta);
        const gsVector<T> Be = B * (gsVector<T>(2) << c, s).finished();
        gsVector<T> Ae = gsVector<T>::Zero(2);
        for (index_t i = 0; i <= k; ++i)
            Ae += a.col(i) * (math::pow(c, i) * math::pow(s, k-i));
        maxAbsDet = math::max(maxAbsDet, math::abs(Be[0]*Ae[1] - Be[1]*Ae[0]));
    }
    p = (normB > T(0)) ? maxAbsDet/normB : T(0);
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::_computeCoefficients(const gsVector<T> & U, const T L, const analysis & point,
                                        coefficients & result) const
{
    result = coefficients();
    result.FDStep  = static_cast<T>(m_options.getReal("FDStep"));
    result.FDStep3 = static_cast<T>(m_options.getReal("FDStep3"));

    T sU, sL;
    typename status::type sst = _stepScale(U, L, sU, sL);
    if (sst != status::Success) return sst;
    result.stepScaleU = sU;
    result.stepScaleL = sL;

    if (point.right.basis.cols() != 2 || point.left.basis.cols() != 2 || !point.bordered)
        return status::InvalidInput; // defensive: diagnose() only calls this at a Double point

    const index_t n = U.size();
    const gsVector<T> phi1 = point.right.basis.col(0), phi2 = point.right.basis.col(1);
    const gsVector<T> psi1 = point.left.basis.col(0),  psi2 = point.left.basis.col(1);
    const gsVector<T> & v0 = point.v0;

    typename status::type st;

    // ---- Degree 2 (Alg. 7.7 l.6-11, (7.54)). ------------------------------------------------
    gsVector<T> y0v, y1v, y2v;
    st = Fpsipsi(U, L, phi2, phi2, y0v); if (st != status::Success) return st; y0v *= T(0.5);
    st = Fpsipsi(U, L, phi1, phi2, y1v); if (st != status::Success) return st;
    st = Fpsipsi(U, L, phi1, phi1, y2v); if (st != status::Success) return st; y2v *= T(0.5);
    result.y2.resize(n,3);
    result.y2.col(0) = y0v; result.y2.col(1) = y1v; result.y2.col(2) = y2v;

    gsVector<T> t1v, t2v, fpm1, fpm2;
    st = Fpsipsi(U, L, phi1, v0, t1v); if (st != status::Success) return st;
    st = FpsiMu (U, L, phi1, fpm1);    if (st != status::Success) return st;
    t1v += fpm1;
    st = Fpsipsi(U, L, phi2, v0, t2v); if (st != status::Success) return st;
    st = FpsiMu (U, L, phi2, fpm2);    if (st != status::Success) return st;
    t2v += fpm2;

    gsVector<T> t0v, fpp0, fpm0, fmm0;
    st = Fpsipsi(U, L, v0, v0, fpp0); if (st != status::Success) return st;
    st = FpsiMu (U, L, v0, fpm0);     if (st != status::Success) return st;
    st = Fmumu  (U, L, fmm0);         if (st != status::Success) return st;
    t0v = T(0.5)*fpp0 + fpm0 + T(0.5)*fmm0;

    result.t0 = t0v; result.t1 = t1v; result.t2 = t2v;

    // ---- The (7.20) rotation, ALWAYS performed. ----------------------------------------------
    const T g1 = psi1.dot(t1v), g2 = psi2.dot(t1v);
    // Scaled hypot: the naive g1*g1+g2*g2 underflows to 0 for max(|g1|,|g2|) ~< 1e-154 (losing
    // rotationDefined for a genuinely nonzero g) and overflows for max(|g1|,|g2|) ~> 1e154.
    const T gscale = math::max(math::abs(g1), math::abs(g2));
    const T gnorm  = (gscale > T(0))
                    ? gscale*math::sqrt((g1/gscale)*(g1/gscale) + (g2/gscale)*(g2/gscale))
                    : T(0);
    result.rotationDefined = gnorm > T(0);
    gsVector<T> phiL1, phiL2;
    if (result.rotationDefined)
    {
        phiL1 = (g1*psi1 + g2*psi2) / gnorm;
        phiL2 = (-g2*psi1 + g1*psi2) / gnorm;
    }
    else
    {
        phiL1 = psi1; phiL2 = psi2;
    }
    result.PhiLeft.resize(n,2);
    result.PhiLeft.col(0) = phiL1; result.PhiLeft.col(1) = phiL2;

    result.b1 = phiL1.dot(t1v);
    result.b2 = phiL2.dot(t2v);
    result.b3 = phiL1.dot(t2v);

    gsMatrix<T> B(2,2);
    B(0,0) = result.b1; B(0,1) = result.b3; B(1,0) = T(0); B(1,1) = result.b2;
    result.B = B;

    typename gsMatrix<T>::JacobiSVD svdB = B.jacobiSvd();
    result.normB = svdB.singularValues()[0];
    result.Bratio = (result.normB > T(0)) ? svdB.singularValues()[1]/result.normB : T(0);

    const T nt1 = t1v.norm(), nt2 = t2v.norm();
    result.b1Rel = (nt1 > T(0)) ? math::abs(result.b1)/nt1 : T(0);
    result.b2Rel = (nt2 > T(0)) ? math::abs(result.b2)/nt2 : T(0);

    gsMatrix<T> a2(2,3);
    a2(0,0) = phiL1.dot(y0v); a2(1,0) = phiL2.dot(y0v);
    a2(0,1) = phiL1.dot(y1v); a2(1,1) = phiL2.dot(y1v);
    a2(0,2) = phiL1.dot(y2v); a2(1,2) = phiL2.dot(y2v);
    result.a2 = a2;

    _relationResiduals(B, a2, result.y2, result.rel2, result.rel2Scaled, result.maxRel2Scaled,
                       result.thesisMin2, result.p2);

    const T tau1 = phiL1.dot(t0v), tau2 = phiL2.dot(t0v);
    result.t0Abs = math::max(math::abs(tau1), math::abs(tau2));

    // ---- kappa, z, q (Alg. 7.7 l.29-36, second equation of (7.56)): a division guard, not a
    // decision -- only when b2 != 0 exactly and the resulting kappa are finite. --------------
    result.cubicComputed = false;
    if (result.b2 != T(0))
    {
        const T kappa0 = -a2(1,0)/result.b2;
        const T kappa1 = -a2(1,1)/result.b2;
        if (math::isfinite(kappa0) && math::isfinite(kappa1))
        {
            result.cubicComputed = true;
            result.kappa0 = kappa0;
            result.kappa1 = kappa1;
        }
    }

    // A non-finite DEGREE-2 number from finite inputs is InvalidInput (diagnose()'s contract) --
    // checked on BOTH exit paths, not only after the degree-3 block, since the degree-2 fields
    // are already fully reported even when cubicComputed is false. t0Effect is a degree-3
    // quantity (see its doc) and is checked in degree3Ok.
    const bool degree2Ok =
        result.PhiLeft.allFinite() && result.y2.allFinite() &&
        result.t0.allFinite() && result.t1.allFinite() && result.t2.allFinite() &&
        math::isfinite(result.b1) && math::isfinite(result.b2) && math::isfinite(result.b3) &&
        math::isfinite(result.normB) && math::isfinite(result.Bratio) &&
        math::isfinite(result.b1Rel) && math::isfinite(result.b2Rel) &&
        result.a2.allFinite() && result.rel2.allFinite() && result.rel2Scaled.allFinite() &&
        math::isfinite(result.maxRel2Scaled) && math::isfinite(result.thesisMin2) && math::isfinite(result.p2) &&
        math::isfinite(result.t0Abs);
    if (!degree2Ok)
        return status::InvalidInput;

    if (!result.cubicComputed)
        return status::Success; // degree-2 block only, as documented

    // Snapshot of the degree-2-only state (every degree-3 field is still at its coefficients()
    // default set by `result = coefficients()` above, and t0Effect is 0 until set after the
    // degree-3 block succeeds). A huge but finite kappa = -a^(2,2)/b2 at a tiny non-zero b2 can
    // overflow the degree-3 quantities below (kappa^2 in z, the kit calls); when that happens the
    // degree-3 block is dropped by restoring this snapshot, keeping the degree-2 fields with
    // Success rather than failing the whole call.
    coefficients degree2Only = result;
    degree2Only.cubicComputed = false;
    degree2Only.kappa0 = T(0);
    degree2Only.kappa1 = T(0);

    const T kappa0 = result.kappa0, kappa1 = result.kappa1;

    gsVector<T> z0v = y0v + kappa0*t2v + kappa0*kappa0*t0v;
    gsVector<T> z1v = y1v + kappa0*t1v + kappa1*t2v + T(2)*kappa0*kappa1*t0v;
    gsVector<T> z2v = y2v + kappa1*t1v + kappa1*kappa1*t0v;
    result.z2.resize(n,3);
    result.z2.col(0) = z0v; result.z2.col(1) = z1v; result.z2.col(2) = z2v;

    const gsVector<T> q0v = kappa0*v0 + phi2;
    const gsVector<T> q1v = kappa1*v0 + phi1;
    result.q1.resize(n,2);
    result.q1.col(0) = q0v; result.q1.col(1) = q1v;

    // A huge but finite kappa overflows z (kappa^2 terms) or q before this point; that is an
    // overflow of a degree-3 quantity, not a failure -- drop the degree-3 block and report the
    // degree-2 fields with Success instead.
    if (!z0v.allFinite() || !z1v.allFinite() || !z2v.allFinite() || !q0v.allFinite() || !q1v.allFinite())
    {
        result = degree2Only;
        return status::Success;
    }

    // ---- Three extra back-solves on the ONE stored factorisation (7.49). --------------------
    // Home-made (derived below): Wouters (2019) Alg. 7.6 Step 1, p. 214, solves each such system
    // by deflated GMRES (Alg. 3.4). Here B = [[K, s*PhiLeft],[s*Phi^T, 0]] depends only on
    // K = jac(U*,L*), PhiLeft and Phi at the point, and only the right-hand sides -z_i change, so
    // one LU factorisation of B serves all of them. The (7.20) rotation replaces PhiLeft by
    // PhiLeft*Q with Q orthogonal; K v + PhiLeft c = rhs is the same equation as
    // K v + (PhiLeft*Q)(Q^T c) = rhs, so v is unchanged and the multiplier rotates to Q^T c: the
    // stored c stays in the UNrotated frame. All three solves are at the (U*,L*) of analyse().
    // point.bordered was already factorised successfully (v0Computed), and each right-hand side
    // here is finite (the gate above) and of the matching size, so gsALMBorderedSolver::solve can
    // only return false on a non-finite solution (its contract, see the documentation of
    // gsALMBorderedSolver::solve) -- an overflow, not a factorisation failure. Drop the degree-3
    // block rather than fail the whole call.
    gsVector<T> v0b, v1b, v2b, c0b, c1b, c2b;
    if (!point.bordered->solve(-z0v, v0b, c0b)) { result = degree2Only; return status::Success; }
    if (!point.bordered->solve(-z1v, v1b, c1b)) { result = degree2Only; return status::Success; }
    if (!point.bordered->solve(-z2v, v2b, c2b)) { result = degree2Only; return status::Success; }
    result.v2.resize(n,3);
    result.v2.col(0) = v0b; result.v2.col(1) = v1b; result.v2.col(2) = v2b;
    result.v2Multiplier.resize(2,3);
    result.v2Multiplier.col(0) = c0b; result.v2Multiplier.col(1) = c1b; result.v2Multiplier.col(2) = c2b;

    // ---- Degree 3, F_PsiPsi[(q;kappa),(v;0)] = Fpsipsi(q,v) + kappa*FpsiMu(v) (kappa == 0
    // skips the FpsiMu call rather than multiplying by 0). ------------------------------------
    auto FPsiPsiQV = [this, &U, L](const gsVector<T> & q, T kappa, const gsVector<T> & v,
                                    gsVector<T> & out) -> typename status::type
    {
        typename status::type s2 = this->Fpsipsi(U, L, q, v, out);
        if (s2 != status::Success) return s2;
        if (kappa != T(0))
        {
            gsVector<T> fm;
            s2 = this->FpsiMu(U, L, v, fm);
            if (s2 != status::Success) return s2;
            out += kappa*fm;
        }
        return status::Success;
    };

    // U, L and FDScaleFloor were already validated by the degree-2 kit calls, and every argument
    // here is finite (the z/q gate above, and a successful back-solve is finite by construction),
    // so InvalidInput from any of the ten degree-3 kit calls below (this group and D3FMixed's)
    // can only mean a non-finite intermediate or result: an overflow (e.g. ||q|| overflowing makes
    // a step size h = 0 and the resulting difference 0/0), or a non-finite Jacobian returned by the
    // jac callback at one of these larger FD points, which cannot be told apart from an overflow
    // here. Drop the degree-3 block rather than fail the whole call; any other non-Success status
    // (AssemblyFailed: a jac/forcing callback failed, threw or returned the wrong size) is
    // returned as-is.
    gsVector<T> ff0, ff1a, ff1b, ff2a, ff2b, ff3;
    st = FPsiPsiQV(q0v, kappa0, v0b, ff0); // F_PsiPsi[Q0,V0]
    if (st == status::InvalidInput) { result = degree2Only; return status::Success; }
    if (st != status::Success) return st;
    st = FPsiPsiQV(q0v, kappa0, v1b, ff1a); // F_PsiPsi[Q0,V1]
    if (st == status::InvalidInput) { result = degree2Only; return status::Success; }
    if (st != status::Success) return st;
    st = FPsiPsiQV(q1v, kappa1, v0b, ff1b); // F_PsiPsi[Q1,V0]
    if (st == status::InvalidInput) { result = degree2Only; return status::Success; }
    if (st != status::Success) return st;
    st = FPsiPsiQV(q0v, kappa0, v2b, ff2a); // F_PsiPsi[Q0,V2]
    if (st == status::InvalidInput) { result = degree2Only; return status::Success; }
    if (st != status::Success) return st;
    st = FPsiPsiQV(q1v, kappa1, v1b, ff2b); // F_PsiPsi[Q1,V1]
    if (st == status::InvalidInput) { result = degree2Only; return status::Success; }
    if (st != status::Success) return st;
    st = FPsiPsiQV(q1v, kappa1, v2b, ff3); // F_PsiPsi[Q1,V2]
    if (st == status::InvalidInput) { result = degree2Only; return status::Success; }
    if (st != status::Success) return st;

    const gsVector<T> y3FF0 = ff0;
    const gsVector<T> y3FF1 = ff1a + ff1b;
    const gsVector<T> y3FF2 = ff2a + ff2b;
    const gsVector<T> y3FF3 = ff3;

    gsVector<T> d0, d1, d2, d3;
    st = D3FMixed(U, L, q0v,kappa0, q0v,kappa0, q0v,kappa0, d0);
    if (st == status::InvalidInput) { result = degree2Only; return status::Success; }
    if (st != status::Success) return st;
    st = D3FMixed(U, L, q0v,kappa0, q0v,kappa0, q1v,kappa1, d1);
    if (st == status::InvalidInput) { result = degree2Only; return status::Success; }
    if (st != status::Success) return st;
    st = D3FMixed(U, L, q1v,kappa1, q1v,kappa1, q0v,kappa0, d2);
    if (st == status::InvalidInput) { result = degree2Only; return status::Success; }
    if (st != status::Success) return st;
    st = D3FMixed(U, L, q1v,kappa1, q1v,kappa1, q1v,kappa1, d3);
    if (st == status::InvalidInput) { result = degree2Only; return status::Success; }
    if (st != status::Success) return st;

    const gsVector<T> y3D30 = d0/T(6);
    const gsVector<T> y3D31 = d1/T(2);
    const gsVector<T> y3D32 = d2/T(2);
    const gsVector<T> y3D33 = d3/T(6);

    result.y3FF.resize(n,4);
    result.y3FF.col(0)=y3FF0; result.y3FF.col(1)=y3FF1; result.y3FF.col(2)=y3FF2; result.y3FF.col(3)=y3FF3;
    result.y3D3.resize(n,4);
    result.y3D3.col(0)=y3D30; result.y3D3.col(1)=y3D31; result.y3D3.col(2)=y3D32; result.y3D3.col(3)=y3D33;
    result.y3 = result.y3FF + result.y3D3;

    gsMatrix<T> a3(2,4), a3FF(2,4), a3D3(2,4);
    for (index_t i = 0; i != 4; ++i)
    {
        a3(0,i)   = phiL1.dot(result.y3.col(i));   a3(1,i)   = phiL2.dot(result.y3.col(i));
        a3FF(0,i) = phiL1.dot(result.y3FF.col(i)); a3FF(1,i) = phiL2.dot(result.y3FF.col(i));
        a3D3(0,i) = phiL1.dot(result.y3D3.col(i)); a3D3(1,i) = phiL2.dot(result.y3D3.col(i));
    }
    result.a3 = a3; result.a3FF = a3FF; result.a3D3 = a3D3;

    gsMatrix<T> cancel(2,4);
    for (index_t r = 0; r != 2; ++r)
        for (index_t c = 0; c != 4; ++c)
        {
            const T ffv = a3FF(r,c), d3v = a3D3(r,c);
            const T num = math::abs(ffv + d3v), den = math::abs(ffv) + math::abs(d3v);
            cancel(r,c) = (den > T(0)) ? num/den : T(1);
        }
    result.a3Cancellation = cancel;

    _relationResiduals(B, a3, result.y3, result.rel3, result.rel3Scaled, result.maxRel3Scaled,
                       result.thesisMin3, result.p3);

    const T muStarVal = (result.normB > T(0) && result.p3 > T(0))
                      ? (result.p2*result.p2)/(result.p3*result.normB) : T(0);
    result.muStarDefined = (result.normB > T(0) && result.p3 > T(0)) && math::isfinite(muStarVal);
    result.muStar        = result.muStarDefined ? muStarVal : T(0);

    // t0Effect is a degree-3 quantity (see its doc): computed only once the degree-3 block has
    // run to completion (cubicComputed is true here).
    result.t0Effect = (result.normB > T(0))
                     ? T(2)*math::max(math::abs(result.kappa0),math::abs(result.kappa1))*result.t0Abs/result.normB
                     : T(0);

    // Degree-3 finiteness check: a non-finite entry drops the degree-3 block (below) rather than
    // failing the call. muStar/muStarDefined are excluded by construction (never store infinity,
    // see their doc).
    const bool degree3Ok =
        math::isfinite(result.kappa0) && math::isfinite(result.kappa1) &&
        result.z2.allFinite() && result.q1.allFinite() && result.v2.allFinite() && result.v2Multiplier.allFinite() &&
        result.y3.allFinite() && result.y3FF.allFinite() && result.y3D3.allFinite() &&
        result.a3.allFinite() && result.a3FF.allFinite() && result.a3D3.allFinite() && result.a3Cancellation.allFinite() &&
        result.rel3.allFinite() && result.rel3Scaled.allFinite() &&
        math::isfinite(result.maxRel3Scaled) && math::isfinite(result.thesisMin3) && math::isfinite(result.p3) &&
        math::isfinite(result.t0Effect);
    if (!degree3Ok)
    {
        // A finite kappa can still make a downstream degree-3 quantity (e.g. p3,
        // t0Effect) overflow -- the same overflow case as the z/q gate and the kit calls above,
        // so it drops the degree-3 block instead of failing the whole call.
        result = degree2Only;
        return status::Success;
    }

    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::_diagnose(const gsVector<T> & U, const T L, bool selfAdjoint,
                             const gsVector<T> * tangentU0, const T tangentL0, diagnostics & result) const
{
    result = diagnostics();
    const typename status::type ast = _analyse(U, L, selfAdjoint, tangentU0, tangentL0, result.point);
    result.outcome = ast;
    if (ast != status::Success)
        return ast;

    if (result.point.type != pointType::Double || !result.point.v0Computed)
        return status::Success; // computed stays false, per diagnostics()'s default

    typename status::type cst = _computeCoefficients(U, L, result.point, result.fine);
    if (cst != status::Success) { result.outcome = cst; return cst; }

    // coarse: SAME analyse() result (kernel, v^(0), factorisation), FDStep/FDStep3 x4.
    gsALMBranching<T> coarse = *this;
    coarse.options().setReal("FDStep",  coarse.options().getReal("FDStep")  * T(4));
    coarse.options().setReal("FDStep3", coarse.options().getReal("FDStep3") * T(4));
    cst = coarse._computeCoefficients(U, L, result.point, result.coarse);
    if (cst != status::Success) { result.outcome = cst; return cst; }

    result.computed = true;
    result.outcome  = status::Success;
    return status::Success;
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::diagnose(const gsVector<T> & U, const T L, bool selfAdjoint, diagnostics & result) const
{
    return _diagnose(U, L, selfAdjoint, nullptr, T(0), result);
}

template <class T>
typename gsALMBranching<T>::status::type
gsALMBranching<T>::diagnose(const gsVector<T> & U, const T L, bool selfAdjoint,
                            const gsVector<T> & tangentU0, const T tangentL0, diagnostics & result) const
{
    return _diagnose(U, L, selfAdjoint, &tangentU0, tangentL0, result);
}

} // namespace gismo
