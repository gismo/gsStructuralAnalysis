 /** @file gsALMBranching.h

    @brief Stateless branch-point kernel, classification and finite-difference derivative kit for
    the arc-length method.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)
*/

#pragma once
#include <gsCore/gsLinearAlgebra.h>
#include <gsIO/gsOptionList.h>
#include <gsStructuralAnalysis/src/gsStructuralAnalysisTools/gsStructuralAnalysisTypes.h>

namespace gismo
{

/**
    @brief Factorised (n+m)x(n+m) bordered sparse-LU system used to solve the branch-point
    tangent direction v^(0).

    \tparam T coefficient type

    \ingroup gsALMSolvers

    Theory (Wouters (2019), the v^(0) definition below (7.52), p. 226, main text (7.1), p. 206,
    and the bordering (7.49)): v^(0) solves \f$ F_\psi v = -F_\mu \f$ with
    \f$ v \in \mathrm{im}\, F_\psi^* = N(F_\psi)^\perp \f$, i.e. \f$ \langle \varphi_j, v\rangle = 0 \f$
    against the RIGHT kernel of \f$ F_\psi = K = \mathrm{jac}(U^*,L^*) \f$. The bordered operator is
    \f[ B = \begin{bmatrix} K & s\,\check\Phi \\ s\,\Phi^T & 0 \end{bmatrix}, \f]
    where the multiplier column is the LEFT kernel \f$\check\Phi\f$ and the constraint row is the
    RIGHT kernel \f$\Phi\f$. \a B is non-singular iff \f$\mathrm{span}(\check\Phi)\f$ complements
    \f$\mathrm{range}(K)\f$ (which holds because \f$\mathrm{range}(K)^\perp = N(K^T)\f$) and
    \f$N(K)\cap N(\Phi^T) = \{0\}\f$. Multiplying the first block row by \f$\check\Phi^T\f$ gives
    \f$c = \check\Phi^T\cdot\mathrm{rhs}\f$ for orthonormal \f$\check\Phi\f$, so \f$c \approx 0\f$ iff
    \f$\mathrm{rhs}\in R(K)\f$: the solve projects the rhs onto \f$R(K)\f$ by itself.

    The factorisation depends on \f$\check\Phi\f$ and \f$\Phi\f$ only through their spans: any
    orthogonal rotation of \f$\check\Phi\f$ leaves \a v unchanged and rotates \a c. This lets a
    caller reuse one factorisation for several back-solves against rotated bases -- e.g. a (7.20)
    rotation of \f$\check\varphi\f$ needs only re-solving for its \f$-z_i^{(2)}\f$ right-hand
    sides, not a fresh compute().
*/
template <class T>
class gsALMBorderedSolver
{
public:
    /// Default-constructs an unfactorised solver: size() == 0, kernelDim() == 0, solve() always
    /// returns false until compute() succeeds.
    gsALMBorderedSolver();

    /// Factorises \f$ B = \begin{bmatrix} K & s\check\Phi_{\rm Left} \\ s\Phi^T & 0\end{bmatrix} \f$,
    /// an \f$(n+m)\times(n+m)\f$ sparse LU (never LDLT: the zero block makes \a B indefinite).
    /// \a s = max(\f$\|K\|_1\f$,\f$\|K\|_\infty\f$), 1 when \a K is the zero matrix, keeps the unit-norm
    /// borders commensurate with a stiffness matrix whose norm may be ~1e6--1e9, which otherwise
    /// degrades the pivoting. Returns false on a non-square \a K, a size mismatch between
    /// \a K, \a PhiLeft and \a Phi, non-finite \a PhiLeft/\a Phi, or a failed factorisation.
    bool compute(const gsSparseMatrix<T> & K, const gsMatrix<T> & PhiLeft, const gsMatrix<T> & Phi);

    /// Solves \f$ K v + \Phi_{\rm Left} c = \mathrm{rhs},\ \Phi^T v = 0 \f$ (c already un-scaled,
    /// i.e. \f$ c = s\cdot\hat c \f$ with \f$\hat c\f$ the raw solve of the scaled border row).
    /// Returns false if compute() has not succeeded, \a rhs has the wrong size, or the solve is
    /// non-finite.
    bool solve(const gsVector<T> & rhs, gsVector<T> & v, gsVector<T> & c) const;

    /// n, the size of \a K (0 before a successful compute()).
    index_t size() const;
    /// m, the number of border columns (0 before a successful compute()).
    index_t kernelDim() const;

private:
    typename gsSparseSolver<T>::uPtr m_lu; // always gsSparseSolver<T>::LU, never the caller-named solver
    index_t m_n, m_m;
    T m_scale;
};

/**
    @brief Stateless branch-point kernel, classification and finite-difference derivative kit for
    the arc-length method.

    \tparam T coefficient type

    \ingroup gsALMSolvers

    Holds only a Jacobian callback, a forcing callback (or a constant Force vector), a solver
    name and a gsOptionList: no state is carried between calls, and every quantity is a pure
    function of the arguments passed to it and the current options. This class never includes or
    refers to gsALMBase; a caller (e.g. gsALMBase itself) binds it to its own state.

    ### Options table (defaultOptions(), read at call time, never cached)

    | name | type | default | meaning |
    |---|---|---|---|
    | `MaxKernelDim` | int | 2 | requested multiplicity; block size p = min(MaxKernelDim+1,n). One extra column measures the gap. < 1 gives InvalidInput |
    | `KernelMaxIt` | int | 50 | maximum block (subspace) inverse-iteration sweeps |
    | `KernelIterTol` | real | 1e-8 | stop the sweep once the rotation-blind subspace change is below this |
    | `KernelTol` | real | 1e-6 | residual sigma_i/normK below which phi_i counts as a kernel vector. Must exceed the location error of (U*,L*): at a bisected point sigma ~ \|dlambda/dL\|*\|L-L*\| |
    | `RangeTol` | real | 1e-4 | the Ratio fallback's threshold: rangeResidual <= this decides F_mu in R(F_psi) only when the incoming tangent is inconclusive (share <= LoadShareTol) and F_mu is above the ZeroForceTol noise floor. Same quantity and default as gsALMBase's cosine test SingularPointTestTol |
    | `LoadShareTol` | real | 1e-2 | the incoming tangent's Euclidean load share, share = \|Ldot\| / sqrt(\|Udot\|^2+Ldot^2); share > LoadShareTol selects the Tangent rule, under which F_mu in R(F_psi) EXACTLY (Allgower-Georg curve argument), whatever rangeResidual says. Same default as gsALMBase's BranchTangentTol. The units of U and L are mixed: meaningful only when U and L are commensurately scaled; invariant under a joint rescaling (c*Udot,c*Ldot), c != 0. Under a secant of arclength ds at a fold, share ~= kappa*ds/2 (kappa = d^2L/ds^2 along the incoming branch); the secant reaches the fallback only while kappa*ds <~ 2e-2 with the default |
    | `ZeroForceTol` | real | 1e-12 | the NoiseFloor rule, applied only when the tangent is inconclusive: \|F_mu\|_2 <= ZeroForceTol*normK*max(\|U\|_2,1) counts F_mu as round-off, i.e. 0, which lies in every range. normK*\|U\| has the units of a force, so the max(\|U\|_2,1) mix is meaningful only when U is O(1)-scaled; for \|U\|<1 (e.g. the trivial branch U=0) the floor falls back to ZeroForceTol*normK, the units of K. F_mu is a sum of element contributions each up to about \|K\|*\|U\| in magnitude, so its round-off is about c*eps*\|K\|*\|U\| with c <~ 100 summed contributions per entry (FEM) and eps the machine epsilon; 1e-12 ~= 4500*eps leaves a ~50x margin over that round-off |
    | `FDStep` | real | eps^(1/3) (~6.06e-6 for double) | absolute step (units of U, or of L for the lambda-derivatives) for the first-difference FD kit (Fmumu, FpsiMu, Fpsipsi) |
    | `FDStep3` | real | eps^(1/4) (~1.22e-4 for double) | absolute step for D3F |
*/
template <class T>
class gsALMBranching
{
public:
    /// Assembles the Jacobian \f$K=\mathrm{jac}(U,L)\f$ of the residual w.r.t. \a U at \f$(U,L)\f$.
    typedef std::function<bool(const gsVector<T> &, const T, gsSparseMatrix<T> &)> BranchJacobian_t;
    /// \f$f(U,\Lambda)=-\partial R/\partial\Lambda\f$ (gsStructuralAnalysisTypes.h): hence
    /// \f$F_\mu(U,L) = -\mathrm{forcing}(U,L)\f$, or \f$-\mathrm{Force}\f$ for a constant dead load.
    typedef typename gsStructuralAnalysisOps<T>::ALForce_t                          ALForce_t;

    /// Computational outcome of every public method.
    ///
    /// A non-finite Jacobian returned by the jac callback is never Success. In computeKernel() /
    /// analyse() it surfaces as InvalidInput (via the non-finite-normK check) or
    /// FactorizationFailed (via the shift ladder or sweep finiteness tests) -- WHICH of the two
    /// depends on how NaN propagates through normInf1()'s running max/maxCoeff, so neither is
    /// promised. In the FD kit (Fmumu/FpsiMu/Fpsipsi/D3F) it surfaces as InvalidInput from the
    /// result guard.
    struct status { enum type {
        Success             = 0, ///< all requested quantities computed
        AssemblyFailed      = 1, ///< a jac/forcing callback returned false, threw, returned the wrong size,
                                 ///< or a forcing callback returned non-finite values
        FactorizationFailed = 2, ///< the shift ladder was exhausted, a solve was non-finite, the bordered LU
                                 ///< failed, or (possibly) a non-finite callback Jacobian -- see above
        InvalidInput        = 3  ///< size mismatch, non-finite input, empty callback, unknown solver name,
                                 ///< a self-adjoint-only solver with selfAdjoint == false, MaxKernelDim < 1,
                                 ///< KernelMaxIt < 1, non-finite U/L/tangent/FD direction/constant Force, a zero
                                 ///< or overflowing tangent norm, LoadShareTol/ZeroForceTol/RangeTol not finite
                                 ///< or < 0 (tangent path), a non-finite noise floor (tangent path), a non-finite
                                 ///< normK (possibly from a non-finite callback Jacobian -- see above), or a
                                 ///< non-finite FD result / analyse diagnostic from finite inputs
    }; };

    /// Branch-point classification, Wouters (2019) Def. 7.2 (p. 205) / Def. 7.3; d = kernel dimension of F_ψ.
    /// F_µ ∈ R(F_ψ) is `analysis::FmuInRange`, decided or assumed by analyse() -- see its doxygen for the
    /// hybrid rule (Tangent / NoiseFloor / Ratio / AssumedNoTangent) that sets it.
    struct pointType { enum type {
        Regular                     = 0, ///< d = 0; multiplicity 0
        TurningPoint                = 1, ///< d = 1, F_µ ∉ R(F_ψ): dim N̂(F_Ψ) = 1; multiplicity 0
        Simple                      = 2, ///< d = 1, F_µ ∈ R(F_ψ): multiplicity 1 (the case gsALMBase::computeBranchTangent handles)
        Double                      = 3, ///< d = 2, F_µ ∈ R(F_ψ): multiplicity 2 -- the only type a multiplicity-2
                                         ///< branch-switching analysis applies to
        DoubleKernelMultiplicityOne = 4, ///< d = 2, F_µ ∉ R(F_ψ): multiplicity 1 with a 2-D ψ-kernel (two-cylinder point)
        HigherOrder                 = 5, ///< d ≥ 3 (needs MaxKernelDim ≥ 3); multiplicity d (∈ R) or d−1 (∉ R)
        Unresolved                  = 6  ///< block saturated (d == p < n), left/right dims disagree, or status != Success;
                                         ///< multiplicity −1
    }; };

    /**
        @brief Output of computeKernel. p = block size, d = dim.

        \a block holds p ORTHONORMAL refined Ritz vectors of \a M = \a K (or \f$K^T\f$), sorted by
        ascending residual; \a basis is its first \a dim columns, certified as a kernel basis by
        their own residual (not by \a converged -- see that field).
    */
    struct kernelResult
    {
        gsMatrix<T> basis;          ///< n×d, orthonormal: the first d columns of `block`
        gsMatrix<T> block;          ///< n×p, orthonormal refined Ritz vectors, sorted by ascending singular value
        gsVector<T> singularValues; ///< p, σ_i = ‖M φ_i‖₂, ascending (M = K, or Kᵀ when transposed)
        gsVector<T> residuals;      ///< p, σ_i / normK (all 0 when normK == 0)
        gsVector<T> ritzValues;     ///< p, signed Rayleigh quotients φ_iᵀ M φ_i
        index_t     dim;            ///< d = number of leading columns with residual ≤ KernelTol
        T           normK;          ///< max(‖K‖_1, ‖K‖_∞)
        bool        gapMeasured;    ///< true iff 1 ≤ d < p
        T           gapRatio;       ///< σ_{d−1}/σ_d when gapMeasured, else 0 (meaningless)
        index_t     iterations;     ///< sweeps performed
        T           subspaceChange; ///< last sweep's rotation-blind subspace change
        bool        converged;      ///< subspaceChange ≤ KernelIterTol before KernelMaxIt (informational only)
        T           shift;          ///< diagonal shift σ used by the ladder (0 = unshifted)

        kernelResult()
        : dim(0), normK(0), gapMeasured(false), gapRatio(0), iterations(0),
          subspaceChange(0), converged(false), shift(0)
        {}
    };

    /// The rule that decided (or assumed) F_µ ∈ R(F_ψ); see analyse()'s doxygen for the hybrid
    /// decision table. First match wins, in this order: Tangent, NoiseFloor, Ratio; AssumedNoTangent
    /// is exclusive to the 4-argument overload.
    struct rangeRule { enum type {
        AssumedNoTangent = 0, ///< no tangent given (4-argument analyse): F_µ ∈ R is ASSUMED, per pde2path's qswibra
        Tangent          = 1, ///< share = |L̇|/sqrt(‖U̇‖₂²+L̇²) > LoadShareTol: F_µ ∈ R EXACTLY (Allgower-Georg curve argument)
        NoiseFloor       = 2, ///< tangent inconclusive (share ≤ LoadShareTol) and ‖F_µ‖₂ ≤ the ZeroForceTol floor: F_µ counts as 0, in every range
        Ratio            = 3  ///< tangent inconclusive and F_µ above the floor: rangeResidual ≤ RangeTol decides (Wouters (2019) ξ_j test)
    }; };

    /**
        @brief Output of analyse.

        `outcome` always equals the value analyse returned. Fields are filled up to the point of
        failure; on any non-Success outcome, `type` is forced back to Unresolved and
        `multiplicity` to -1 even when a classification had already been computed earlier in the
        same call (e.g. the 6-argument overload's tangent cross-check failing after v^(0) already
        succeeded) -- a caller may trust type/multiplicity only when outcome == Success.
    */
    struct analysis
    {
        typename status::type    outcome;     ///< == the value analyse returned (NOT named `status`: a member named
                                              ///< like the enclosing `status` struct is a GCC "changes meaning" error)
        typename pointType::type type;
        index_t      multiplicity;            ///< −1 when type == Unresolved
        kernelResult right;                   ///< kernel of K = jac(U*,L*)
        kernelResult left;                    ///< kernel of Kᵀ; a copy of `right` when selfAdjoint
        bool         leftIsRight;             ///< == selfAdjoint
        gsVector<T>  Fmu;                     ///< F_µ(U*,L*)
        T            rangeResidual;           ///< max_j |⟨φ̆_j,F_µ⟩| / ‖F_µ‖ (0 when ‖F_µ‖ == 0 or d == 0). Always
                                              ///< reported; decides FmuInRange only under `rule == Ratio`.
                                              ///< @warning a tiny non-zero F_µ (e.g. 1e-14 of pure noise) gives an
                                              ///< O(1) ratio regardless -- this is why the Ratio rule is reached only
                                              ///< above the ZeroForceTol noise floor.
        T            rangeResidualNorm;       ///< ‖Φ̆ᵀF_µ‖ / ‖F_µ‖ (rotation-invariant companion; same zero rules); diagnostic only
        T            rangeResidualAbs;        ///< ‖Φ̆ᵀF_µ‖₂, UNnormalised (0 when d == 0 or `left.basis` has no columns); diagnostic only
        bool         FmuInRange;              ///< F_µ ∈ R(F_ψ), decided or assumed by `rule`: true for
                                              ///< AssumedNoTangent/Tangent/NoiseFloor; `rangeResidual ≤ RangeTol` for Ratio
        bool         rangeVerified;           ///< true iff a valid incoming tangent decided this (rule ∈ {Tangent,
                                              ///< NoiseFloor, Ratio}); false under AssumedNoTangent
        T            tangentLoadShare;        ///< |L̇|/sqrt(‖U̇‖₂²+L̇²) on the tangent path; −1 without a tangent
                                              ///< (0 would read as "horizontal", i.e. a real inconclusive tangent).
                                              ///< Mixes the units of U and L (meaningful only when they are
                                              ///< commensurately scaled); invariant under a joint rescaling
                                              ///< (c·U̇,c·L̇), c ≠ 0, including a sign flip.
        typename rangeRule::type rule;        ///< which rule decided FmuInRange
        bool         v0Computed;
        gsVector<T>  v0;                      ///< v⁽⁰⁾ (size n) when v0Computed
        gsVector<T>  v0Multiplier;            ///< c (size d) when v0Computed; ≈ 0 iff F_µ ∈ R
        memory::shared_ptr< gsALMBorderedSolver<T> > bordered; ///< the factorised border when v0Computed, else null
        bool         v0FromTangentComputed;
        gsVector<T>  v0FromTangent;           ///< (tangentU0/tangentL0) with the right kernel projected out
        T            v0TangentRelDiff;        ///< ‖v0FromTangent − v0‖ / max(‖v0‖,‖v0FromTangent‖), 0 if both 0

        analysis()
        : outcome(status::InvalidInput), type(pointType::Unresolved), multiplicity(-1),
          leftIsRight(false), rangeResidual(0), rangeResidualNorm(0), rangeResidualAbs(0),
          FmuInRange(false), rangeVerified(false), tangentLoadShare(-1), rule(rangeRule::AssumedNoTangent),
          v0Computed(false), v0FromTangentComputed(false), v0TangentRelDiff(0)
        {}
    };

    /// General constructor: Jacobian callback plus forcing callback. An empty \a jac gives InvalidInput from
    /// every method that assembles a Jacobian; an empty \a forcing gives InvalidInput from every
    /// method that needs F_µ (m_forcing empty is otherwise indistinguishable from the constant
    /// -Force path below, so this constructor deliberately leaves m_Force default-sized (size 0):
    /// every method that needs F_µ then rejects it via m_Force.size() == 0, without any extra
    /// state distinguishing the two constructors).
    gsALMBranching(const BranchJacobian_t & jac, const ALForce_t   & forcing, const std::string & solver = "SimplicialLDLT");
    /// Constant dead-load constructor: \f$F_\mu \equiv -\mathrm{Force}\f$, independent of (U,L).
    /// \a Force.size() != U.size() gives InvalidInput at call time (U's size is only known then).
    gsALMBranching(const BranchJacobian_t & jac, const gsVector<T> & Force,   const std::string & solver = "SimplicialLDLT");

    /// The option set with its documented defaults -- see the Options table in the class
    /// documentation above.
    static gsOptionList   defaultOptions();
    /// Mutable access to the live options (read at call time by every method, never cached).
    gsOptionList &        options()       { return m_options; }
    /// @copydoc options()
    const gsOptionList &  options() const { return m_options; }
    /// Overwrites entries present in \a opt, leaving every other option (and any default) as-is;
    /// an entry in \a opt not among defaultOptions()'s names is ignored (gsOptionList::ignoreIfUnknown).
    void                  setOptions(const gsOptionList & opt) { m_options.update(opt, gsOptionList::ignoreIfUnknown); }

    /**
        @brief Kernel of \a M = \a K (transpose == false) or \f$M=K^T\f$ (transpose == true), by
        block (subspace) inverse iteration.

        Complexity: 1 to 4 factorisations (the shift ladder), KernelMaxIt·p back-solves, O(n p^2)
        per sweep, and O(nnz p + n p^2) for the refined-Ritz extraction -- p = min(MaxKernelDim+1,n).

        Algorithm:
        -# normK = max(‖K‖_1,‖K‖_∞), one O(nnz) pass over the nonzeros (max abs column sum, max
           abs row sum). This is never more permissive than a residual measured in the 2-norm,
           since ‖K‖_2 ≤ sqrt(‖K‖_1‖K‖_∞) ≤ normK; for FEM matrices with a bounded nonzero count
           per row it stays within a factor sqrt(nnz/row) of ‖K‖_2, INDEPENDENT of n. The
           Frobenius norm, by contrast, grows like sqrt(n)‖K‖_2 under mesh refinement, which would
           silently loosen KernelTol with mesh size.
        -# p = min(MaxKernelDim+1, n); V0 is a deterministic n×p LCG block (one continuous stream,
           filled column-major so column 0 is bit-identical to the start vector
           gsALMBase::_computeCriticalMode seeds its own inverse power iteration with),
           orthonormalised.
        -# Factorise M through the shift ladder (unshifted first; on failure, M + σI with
           σ = 1e-12·max(1,max_k|M_kk|), ×100 per attempt, 3 attempts; the floor of the diagonal
           scale at 1 is what makes an exactly-zero Jacobian, e.g. the two-cylinder point,
           factorisable). A rung is accepted only when the factorisation reports success AND its
           first-sweep solve of V0 is finite in every column; exhausting all rungs is
           FactorizationFailed. `result.shift` records σ (0 if unshifted).
        -# Sweep up to KernelMaxIt times: W = solve(V) column-wise (a non-finite column outside the
           ladder's own first-sweep test is FactorizationFailed); orthonormalise W with modified
           Gram-Schmidt PLUS one full reorthogonalisation pass ("twice is enough"; NOT single-pass
           classical GS). Next to an exact kernel the shifted solve amplifies kernel components by
           up to ‖K‖/σ ~ 1e12: the columns become nearly parallel and single-pass classical GS
           loses orthogonality completely, while MGS2 keeps about eps·1e12 ~ 1e-4 relative accuracy
           in the non-kernel column -- enough for the gap ratio. The subspace change is the
           rotation- and sign-blind `dist = ‖V_prev − V_new(V_new^T V_prev)‖_F` (bounds the sine of
           the largest principal angle from above, exactly 0 for equal spans); do NOT use
           sqrt(1-cos^2), which cancels below ~1e-8. Stop when dist ≤ KernelIterTol.
           Non-convergence never fails the call -- it only sets `converged = false`. This is
           EXPECTED when p < n at an (almost) exactly singular K: the p-th, non-kernel column
           jitters at ~eps·‖K‖/|λ_min|, and kernel vectors are certified by their own residual, not
           by this flag.
        -# Refined-Ritz extraction: Z = M·V (dense n×p), `svd = Z.jacobiSvd(ComputeFullV)` reversed
           to ascending order; `block = V·V_svd` (columns reversed to match), `singularValues = σ`
           ascending, `residuals = σ/normK` (0 if normK == 0), `ritzValues_i = φ_i^T M φ_i`. The SVD
           of M·V picks the minimal-residual combinations in span(V) and is exact for both
           symmetric and non-symmetric M; for a converged invariant subspace of symmetric M it
           coincides with Rayleigh-Ritz. Do NOT select kernel vectors from the symmetric part of
           V^T M V: for non-normal M with V = [N,W] and MN = 0, the block N^T M W ≠ 0, so the
           symmetric part mixes kernel and range directions and its "Ritz vectors" do not have
           small residuals.
        -# dim = number of leading (ascending) columns with residual ≤ KernelTol; `basis =
           block.leftCols(dim)`. `gapMeasured = (1 ≤ dim < p)`, `gapRatio = σ_{dim−1}/σ_{dim}`.

        @warning KernelTol must exceed the location error of (U*,L*): at a point reached by
        bisection, σ ≈ ‖∂λ/∂L‖·|L−L*|, and a tolerance tighter than that resolution rejects a true
        kernel vector.
    */
    typename status::type computeKernel(const gsSparseMatrix<T> & K, bool transpose, kernelResult & result) const;

    /**
        @brief Assembles K = jac(U,L), computes its (left and) right kernel, decides or assumes
        F_µ ∈ R(F_ψ) (see Theory below), classifies the point and, when the classification calls
        for it, solves for v^(0).

        ### Theory: deciding F_µ ∈ R(F_ψ) (the hybrid rule)

        **Curve argument** (Allgower & Georg, *Introduction to Numerical Continuation Methods*,
        §8.1 p. 76 and §8.3 pp. 88-91). Let c(s) = (U(s),L(s)) be a solution curve through the
        point, R(c(s)) = 0. Differentiating: \f$F_\psi \dot U + F_\mu \dot L = 0\f$.
        - If \f$\dot L \neq 0\f$, then \f$F_\mu = -F_\psi(\dot U/\dot L) \in R(F_\psi)\f$ EXACTLY --
          a theorem about the curve, independent of how small ‖F_µ‖ is. A structurally zero F_µ
          whose computed value is round-off is classified correctly by this rule alone.
        - If \f$\dot L = 0\f$, then \f$\dot U \in N(F_\psi)\f$, which says nothing about F_µ: the
          tangent is INCONCLUSIVE. Both a fold (or the two-cylinder point, thesis §2.3, F_µ ∉ R,
          reached along an ellipse) and a pitchfork/D4 double point reached along a
          symmetry-broken arm (e.g. the axis arm µ ∝ x², F_µ ∈ R) arrive with L̇ = 0, so the
          fallback below decides on F_µ itself, not on the tangent.

        **No tangent** (4-argument overload): pde2path's `swibra`/`qswibra` ASSUME F_µ ∈ R without
        a tangent; this overload does the same. Consequence: @warning the 4-argument overload
        NEVER returns TurningPoint or DoubleKernelMultiplicityOne (no fallback is available to
        find F_µ ∉ R without a tangent) -- a fold analysed without a tangent is reported as Simple.

        **Fallback** (6-argument overload, only when the tangent is inconclusive):
        - NoiseFloor: ‖F_µ‖₂ ≤ ZeroForceTol·normK·max(‖U‖₂,1) counts F_µ as round-off, i.e. 0,
          which lies in every range (the trivial-branch case, F_µ ≡ 0 structurally). normK·‖U‖ has
          the units of a force; the max(‖U‖₂,1) mix is meaningful only when U is O(1)-scaled -- for
          ‖U‖ < 1 (in particular the trivial branch U = 0) the floor falls back to
          ZeroForceTol·normK, the units of K. F_µ is a sum of element contributions each up to about
          ‖K‖·‖U‖ in magnitude, so its round-off is about c·eps·‖K‖·‖U‖ with c the number of summed
          contributions per entry (c ≲ 100 for FEM) and eps the machine epsilon; the default
          ZeroForceTol = 1e-12 ≈ 4500·eps leaves a margin of ~50× over that round-off.
        - Ratio: `rangeResidual ≤ RangeTol` decides, otherwise -- the ξ_j test of Wouters (2019)
          (7.1), pp. 205-206, and Alg. 7.2. Sound only once F_µ is above the noise floor: on a
          round-off F_µ the ratio is noise divided by noise (O(1) regardless), which is why the
          NoiseFloor rule always runs first.

        @warning Tangent is EXACT (a theorem about the curve); NoiseFloor and Ratio are
        THRESHOLDS. A genuine F_µ just above the floor with a small kernel component, or
        ZeroForceTol/RangeTol mis-scaled against the problem's units, can still misclassify.

        **Units and invariance of the share** (`tangentLoadShare`, option `LoadShareTol`): the
        share mixes the units of U and L and is meaningful only when they are commensurately
        scaled; it is invariant under a joint rescaling \f$(c\dot U,c\dot L)\f$ for any c ≠ 0,
        including a sign flip, and does not depend on any arclength metric weight (gsALMBase's
        arclength metric is not used here). Under a SECANT of arclength Δs at a fold-type point, the
        load share is ≈ κΔs/2 with κ = d²L/ds² along the incoming branch: the secant reaches the
        fallback only while κΔs/2 ≤ LoadShareTol, i.e. κΔs ≲ 2e-2 with the default -- a coarser
        secant is read as Tangent (in range). A transversal crossing has an O(1) share.

        ### Decision table (first match wins; `rule` records which one fired)

        | rule | condition | FmuInRange | rangeVerified |
        |---|---|---|---|
        | AssumedNoTangent | no tangent given | true (assumed) | false |
        | Tangent | share > LoadShareTol | true (exact) | true |
        | NoiseFloor | share ≤ LoadShareTol and ‖F_µ‖₂ ≤ the floor | true | true |
        | Ratio | share ≤ LoadShareTol and ‖F_µ‖₂ above the floor | rangeResidual ≤ RangeTol | true |

        ### Algorithm (validated in this order)

        -# U and L must be finite (InvalidInput otherwise).
        -# Tangent path only (6-argument overload), all before any callback: `tangentU0.size() !=
           U.size()`, a non-finite `tangentU0`/`tangentL0`, or a zero/overflowing Euclidean norm
           \f$\sqrt{\|\dot U\|_2^2+\dot L^2}\f$ (covers a zero tangent and ‖U̇‖ ≳ 1e154) is
           InvalidInput; likewise a non-finite or negative `LoadShareTol`, `ZeroForceTol` or
           `RangeTol`. \f$\mathtt{tangentLoadShare} = |\dot L|/\sqrt{\|\dot U\|_2^2+\dot L^2}\f$ is
           then set.
        -# The named solver is created once (unknown name: InvalidInput); with `selfAdjoint ==
           false` a self-adjoint-only solver (SimplicialLDLT/LLT, CGDiagonal, CGIdentity, and under
           GISMO_WITH_PARDISO PardisoLDLT/LLT) is InvalidInput -- `selfAdjoint == true` is the
           caller's guarantee that K = K^T, since LDLT reads only one triangle.
        -# K = jac(U,L) (AssemblyFailed on failure); `right = computeKernel(K,false,·)`.
        -# `left = selfAdjoint ? right : computeKernel(K,true,·)`; `leftIsRight = selfAdjoint`.
        -# `Fmu = F_µ(U,L)`.
        -# Diagnostics with \f$\check\Phi\f$ = `left.basis`: `rangeResidual = max_j
           |⟨φ̆_j,F_µ⟩|/‖F_µ‖`, `rangeResidualNorm = ‖Φ̆^T F_µ‖/‖F_µ‖` (both 0 when ‖F_µ‖ == 0 or
           d == 0), `rangeResidualAbs = ‖Φ̆^T F_µ‖` (0 when d == 0 or `left.basis` has no columns;
           does not need ‖F_µ‖ > 0). @warning max_j depends on the arbitrary rotation inside a
           degenerate kernel, by up to sqrt(d) -- that is why the rotation-invariant
           `rangeResidualNorm` is also reported. On the tangent path, a non-finite noise floor
           ZeroForceTol·normK·max(‖U‖₂,1) (e.g. ‖U‖₂ overflowed) is InvalidInput, before the rule is
           chosen. Then the hybrid rule above decides `rule` and `FmuInRange`; `rangeVerified` is
           set to whether a tangent was given at all.
        -# Type and multiplicity, d = `right.dim`, p = `right.block.cols()`, first match wins:
           status != Success ⇒ Unresolved,-1; d == p && p < n ⇒ Unresolved,-1 (the kernel may
           exceed the block -- raise MaxKernelDim); !selfAdjoint && left.dim != right.dim ⇒
           Unresolved,-1 (dim ker K == dim ker K^T exactly, so a mismatch is a tolerance problem);
           d==0 ⇒ Regular,0; d==1 ⇒ FmuInRange ? Simple,1 : TurningPoint,0; d==2 ⇒ FmuInRange ?
           Double,2 : DoubleKernelMultiplicityOne,1; d≥3 ⇒ HigherOrder, FmuInRange ? d : d-1.
        -# v^(0), only when d ≥ 1, FmuInRange and type != Unresolved: factorise the bordered system
           with the LEFT basis as multiplier column and the RIGHT basis as constraint row, then
           solve for (-F_µ); a failure is FactorizationFailed. `bordered` keeps the factorisation
           for further back-solves (see gsALMBorderedSolver). This runs whenever F_µ ∈ R is
           decided OR assumed (AssumedNoTangent included).
        -# Tangent path only, when v0Computed: the cross-check. `tangentL0 == 0` leaves
           `v0FromTangentComputed = false` (reachable: NoiseFloor or Ratio can decide "in range"
           with L̇ = 0, where no cross-check is possible); otherwise `v = tangentU0/tangentL0`
           (scaled to \f$\dot L=1\f$) has the right kernel projected out (`v -= Φ(Φ^T v)`) and is
           compared to v^(0): `v0TangentRelDiff = ‖v−v^{(0)}‖/max(‖v^{(0)}‖,‖v‖)`.
           @warning an incoming SECANT is O(Δs) off the true tangent, and a small |L̇| amplifies
           that error -- this is a diagnostic, not the source of v^(0).
        -# A non-finite `rangeResidual`, `rangeResidualNorm`, `rangeResidualAbs`, ‖F_µ‖ or
           `v0TangentRelDiff` from otherwise-finite inputs is InvalidInput.
    */
    typename status::type analyse(const gsVector<T> & U, const T L, bool selfAdjoint, analysis & result) const;
    /// @copydoc analyse(const gsVector<T>&,const T,bool,analysis&)const
    /// The incoming tangent (tangentU0,tangentL0) drives the range decision (Tangent rule when
    /// conclusive, the NoiseFloor/Ratio fallback otherwise -- see above) and is cross-checked
    /// against v^(0) when both are computed.
    typename status::type analyse(const gsVector<T> & U, const T L, bool selfAdjoint,
                                  const gsVector<T> & tangentU0, const T tangentL0, analysis & result) const;

    /// \f$F_\mu(U,L) = -\mathrm{forcing}(U,L)\f$ (or \f$-\mathrm{Force}\f$ on the constant path).
    /// 1 forcing call (0 on the constant path). Non-finite U or L ⇒ InvalidInput before any
    /// callback; the result itself follows \a _forcingNeg: a non-finite/failing forcing callback
    /// ⇒ AssemblyFailed, a non-finite constant \a Force ⇒ InvalidInput.
    typename status::type Fmu    (const gsVector<T> & U, const T L, gsVector<T> & result) const;
    /// \f$F_{\mu\mu} = [F_\mu(U,L+\varepsilon)-F_\mu(U,L-\varepsilon)]/(2\varepsilon)\f$, central
    /// difference, error \f$O(\varepsilon^2)\f$, step \a FDStep, 2 forcing calls. EXACTLY zero with
    /// no callback on the constant-Force path (F_µ is then independent of L by construction).
    /// Non-finite U or L ⇒ InvalidInput before any callback. On the constant path, a non-finite
    /// \a Force ⇒ InvalidInput. On the callback path, a non-finite/failing forcing callback ⇒
    /// AssemblyFailed (via \a _forcingNeg); a non-finite finite-difference result ⇒ InvalidInput.
    typename status::type Fmumu  (const gsVector<T> & U, const T L, gsVector<T> & result) const;
    /// \f$F_{\psi\mu}a = [\mathrm{jac}(U,L+\varepsilon)-\mathrm{jac}(U,L-\varepsilon)]a/(2\varepsilon)\f$,
    /// central difference, error \f$O(\varepsilon^2)\f$, step \a FDStep, 2 Jacobian assemblies.
    /// `a == 0` returns zeros with no callback.
    /// @warning a Jacobian callback that ignores L (the default gsALMBase::_assembleBranchJacobian)
    /// returns exactly 0 here.
    /// Non-finite U, L or \a a ⇒ InvalidInput before any callback (before the `a == 0`
    /// short-circuit, since a NaN a would otherwise fail that check silently and fall through);
    /// non-finite result ⇒ InvalidInput.
    typename status::type FpsiMu (const gsVector<T> & U, const T L, const gsVector<T> & a, gsVector<T> & result) const;
    /// \f$F_{\psi\psi}[a,b] = [\mathrm{jac}(U+ha,L)-\mathrm{jac}(U-ha,L)]b/(2h)\f$ with
    /// \f$h=\varepsilon/\|a\|_2\f$, so the perturbation always has norm \a FDStep: the result is
    /// homogeneous in \a a, bitwise so under power-of-two scaling. Error \f$O(\varepsilon^2)\f$
    /// truncation plus \f$O(\mathrm{eps}/\varepsilon)\f$ roundoff, 2 Jacobian assemblies. `a == 0`
    /// returns zeros with no callback.
    /// Non-finite U, L, \a a or \a b ⇒ InvalidInput before any callback and before the `a == 0`
    /// short-circuit; non-finite result ⇒ InvalidInput.
    typename status::type Fpsipsi(const gsVector<T> & U, const T L, const gsVector<T> & a, const gsVector<T> & b,
                                  gsVector<T> & result) const;
    /// \f$D^3F[a,b,c] = [\mathrm{jac}(U+ha+hb)-\mathrm{jac}(U+ha-hb)-\mathrm{jac}(U-ha+hb)+\mathrm{jac}(U-ha-hb)]c/(4h^2)\f$,
    /// all at \a L, the 4-point polarised form (jac(U) cancels), always used -- a == b is NOT
    /// special-cased at runtime: on the diagonal this reduces to a second difference of step 2h,
    /// but a runtime switch would silently change the error constant.
    /// \f$h=\varepsilon_3/\max(\|a\|,\|b\|)\f$ with \f$\varepsilon_3\f$ = \a FDStep3; error
    /// \f$O(h^2)\f$ truncation plus \f$O(\mathrm{eps}/h^2)\f$ roundoff, 4 Jacobian assemblies.
    /// `a == 0` or `b == 0` returns zeros with no callback.
    /// @note this is the ψ-only third derivative, sufficient at k = 3 when κ^(1) = 0
    /// (thesis-errata "k = 3 recipe"); the λ-direction components of \f$D^3_\Psi F\f$ are not
    /// provided.
    /// Non-finite U, L, \a a, \a b or \a c ⇒ InvalidInput before any callback and before the
    /// `a == 0`/`b == 0` short-circuit; non-finite result ⇒ InvalidInput.
    typename status::type D3F    (const gsVector<T> & U, const T L, const gsVector<T> & a, const gsVector<T> & b,
                                  const gsVector<T> & c, gsVector<T> & result) const;

private:
    BranchJacobian_t m_jac;
    ALForce_t        m_forcing;   // empty => constant m_Force
    gsVector<T>      m_Force;
    std::string      m_solverName;
    gsOptionList     m_options;   // initialised from defaultOptions() in both constructors

    // -- stateless private helpers; every one reads only its arguments and m_options/m_solverName --

    /// K = jac(U,L), wrapped in try/catch. AssemblyFailed if the callback returns false, throws,
    /// or returns a matrix that is not U.size() x U.size(). InvalidInput if m_jac is empty.
    typename status::type _assemble(const gsVector<T> & U, const T L, gsSparseMatrix<T> & K) const;
    /// f = F_µ(U,L) = -forcing(U,L), or -m_Force on the constant path (see the constructors' docs
    /// for how an empty forcing on that path still yields InvalidInput without extra state).
    typename status::type _forcingNeg(const gsVector<T> & U, const T L, gsVector<T> & f) const;
    /// Shift ladder (re-implementation of the diagonal shift retried inside gsALMBase's
    /// extended-system factorisation, non-throwing): factorises \a M on \a solver, unshifted
    /// first, then M + σI (σ = 1e-12·max(1,max_k|M_kk|), ×100/attempt, 3 attempts). A rung is
    /// accepted only when compute() reports success AND solve(\a V0) is finite in every column;
    /// \a W0 receives that (already computed) first-sweep solve so the caller does not repeat it,
    /// and \a shift receives σ (0 if unshifted).
    typename status::type _ladder(const typename gsSparseSolver<T>::uPtr & solver, const gsSparseMatrix<T> & M,
                                  const gsMatrix<T> & V0, gsMatrix<T> & W0, T & shift) const;
    /// In-place modified Gram-Schmidt with one full reorthogonalisation pass ("twice is enough").
    void _orthonormalize(gsMatrix<T> & V) const;
    /// Deterministic n×p start block: one continuous LCG stream (the Numerical Recipes constants
    /// gsALMBase::_computeCriticalMode seeds its own critical-mode iteration with), filled
    /// column-major, so column 0 is bit-identical to that start vector and every column is a
    /// distinct, uncorrelated draw from the same stream.
    gsMatrix<T> _lcgBlock(index_t n, index_t p) const;
    /// True for solvers that read only one triangle of the matrix (gsALMBase.hpp's dynamic_cast
    /// list): SimplicialLDLT/LLT, CGDiagonal, CGIdentity, and under GISMO_WITH_PARDISO
    /// PardisoLDLT/LLT.
    bool _isSelfAdjointOnly(const typename gsSparseSolver<T>::uPtr & solver) const;
    /// Forces `result.outcome`, `result.type` and `result.multiplicity` to the failure state
    /// (Unresolved,-1) required of every non-Success return, and returns \a code.
    typename status::type _fail(analysis & result, typename status::type code) const;
    /// Shared implementation of both public analyse() overloads: \a tangentU0 == nullptr selects
    /// the no-tangent (4-argument, AssumedNoTangent) path, a non-null \a tangentU0 the tangent
    /// (6-argument, hybrid-rule) path. See analyse()'s doxygen for the full algorithm.
    typename status::type _analyse(const gsVector<T> & U, const T L, bool selfAdjoint,
                                   const gsVector<T> * tangentU0, const T tangentL0, analysis & result) const;
};

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsALMBranching.hpp)
#endif
