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
      truncation+roundoff sum is minimised at \f$\varepsilon\sim\mathrm{eps}^{1/3}\f$;
    - a SECOND difference (D3F, the 4-point polarised form) has truncation \f$O(\varepsilon^2)\f$
      and roundoff \f$O(\mathrm{eps}\|K\|/\varepsilon^2)\f$, minimised at
      \f$\varepsilon\sim\mathrm{eps}^{1/4}\f$ (thesis-errata "Numerical flags").
    Both steps are ABSOLUTE, in the units of U (and of L for the λ-derivatives) -- the same
    convention as gsALMBase's BranchTangentPerturbation.
*/
template <class T>
gsOptionList gsALMBranching<T>::defaultOptions()
{
    gsOptionList opt;
    opt.addInt ("MaxKernelDim", "Requested branch-point multiplicity; the iteration block has "
      "size p = min(MaxKernelDim+1,n), one extra column measuring the gap", 2);
    opt.addInt ("KernelMaxIt", "Maximum number of block (subspace) inverse-iteration sweeps", 50);
    opt.addReal("KernelIterTol", "Block sweep stops once the rotation-blind subspace change drops "
      "to this", 1e-8);
    opt.addReal("KernelTol", "Residual sigma_i/normK below which phi_i counts as a kernel vector. "
      "Must exceed the location error of (U*,L*): at a bisected point sigma ~= |dlambda/dL|*|L-L*|", 1e-6);
    opt.addReal("RangeTol", "The Ratio fallback's threshold: rangeResidual <= this decides F_mu in "
      "R(F_psi) only when the incoming tangent is inconclusive and F_mu is above the ZeroForceTol "
      "noise floor. Same quantity and default as gsALMBase's cosine test SingularPointTestTol", 1e-4);
    opt.addReal("LoadShareTol", "The incoming tangent's Euclidean load share, "
      "share = |Ldot|/sqrt(|Udot|^2+Ldot^2); share > LoadShareTol selects the Tangent rule, under "
      "which F_mu in R(F_psi) exactly (Allgower-Georg curve argument), whatever rangeResidual says. "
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
    opt.addReal("FDStep", "Absolute step (units of U, or of L for the lambda-derivatives) for the "
      "first-difference FD kit (Fmumu, FpsiMu, Fpsipsi). A central first difference has truncation "
      "O(eps_step^2) and roundoff O(machineEps/eps_step), so the optimum is eps_step ~ machineEps^(1/3)",
      math::pow(std::numeric_limits<T>::epsilon(), T(1)/T(3)));
    opt.addReal("FDStep3", "Absolute step for D3F. A second difference has O(eps_step^2) "
      "truncation and O(machineEps/eps_step^2) roundoff, so the optimum is eps_step ~ machineEps^(1/4) "
      "(thesis-errata \"Numerical flags\")", math::pow(std::numeric_limits<T>::epsilon(), T(1)/T(4)));
    return opt;
}

template <class T>
gsMatrix<T> gsALMBranching<T>::_lcgBlock(index_t n, index_t p) const
{
    // Numerical Recipes 32-bit LCG, the same constants gsALMBase::_computeCriticalMode seeds its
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
    // Modified Gram-Schmidt, two passes ("twice is enough"): a single classical-GS pass loses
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
        dist = (V - W*(W.transpose()*V)).norm();
        V = W;
        ++iterations;
        if (dist <= KernelIterTol)
        {
            converged = true;
            break;
        }
    }
    result.iterations     = iterations;
    result.subspaceChange = dist;
    result.converged      = converged;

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
    const T eps = static_cast<T>(m_options.getReal("FDStep"));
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
    if (a.squaredNorm() == T(0))
    {
        result = gsVector<T>::Zero(U.size());
        return status::Success;
    }
    const T eps = static_cast<T>(m_options.getReal("FDStep"));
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
    if (a.squaredNorm() == T(0))
    {
        result = gsVector<T>::Zero(U.size());
        return status::Success;
    }
    const T eps = static_cast<T>(m_options.getReal("FDStep"));
    const T h   = eps / a.norm();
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
    if (a.squaredNorm() == T(0) || b.squaredNorm() == T(0))
    {
        result = gsVector<T>::Zero(U.size());
        return status::Success;
    }
    const T eps3 = static_cast<T>(m_options.getReal("FDStep3"));
    const T h    = eps3 / math::max(a.norm(), b.norm());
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

} // namespace gismo
