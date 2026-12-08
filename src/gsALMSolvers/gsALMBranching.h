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
    \f$\mathrm{rhs}\in R(K)\f$: the solve projects the rhs onto \f$R(K)\f$ by itself
    (fundamental theorem of linear algebra, as used in Wouters (2019) p. 227 with Strang's text as
    the reference; Strang not verified against the text).

    The factorisation depends on \f$\check\Phi\f$ and \f$\Phi\f$ only through their spans: any
    orthogonal rotation of \f$\check\Phi\f$ leaves \a v unchanged and rotates \a c. This lets a
    caller reuse one factorisation for several back-solves against rotated bases -- e.g. a (7.20)
    rotation of \f$\check\varphi\f$ needs only re-solving for its \f$-z_i^{(2)}\f$ right-hand
    sides, not a fresh compute(). Home-made; derived at the back-solves in _computeCoefficients.

    The same bordered construction: BifurcationKit.jl `src/LinearBorderSolver.jl` (MatrixBLS);
    pde2path `libs/mbif/qswibra.m` applies the same projection (proNperp) without a bordered LU.
    Bordered-system theory: Chan (1984), SIAM J. Sci. Stat. Comput. 5:121-134; Govaerts (1991),
    SIAM J. Matrix Anal. Appl. 12(3):469-483 (both cited by Wouters (2019); not verified against
    the text).
*/
// GISMO_EXPORT on the class (not just on gsALM_.cpp's CLASS_TEMPLATE_INST) is required: gsALMBase
// names gsALMBranching<T> as a complete type in branchPointDiagnostics, so gsALMBase<real_t>'s
// explicit instantiation -- which precedes gsALMBorderedSolver's/gsALMBranching's own in gsALM_.cpp
// -- implicitly instantiates this class first, under ambient (hidden, -fvisibility=hidden) linkage.
// GCC then reports "type attributes ignored after type is already defined" at the later
// CLASS_TEMPLATE_INST line and does not apply its GISMO_EXPORT. Marking the class itself keeps
// every member default-visibility from that first, implicit instantiation onward.
template <class T>
class GISMO_EXPORT gsALMBorderedSolver
{
public:
    /// Default-constructs an unfactorised solver: size() == 0, kernelDim() == 0, solve() always
    /// returns false until compute() succeeds.
    gsALMBorderedSolver();

    /// Factorises \f$ B = \begin{bmatrix} K & s\check\Phi_{\rm Left} \\ s\Phi^T & 0\end{bmatrix} \f$,
    /// an \f$(n+m)\times(n+m)\f$ sparse LU (never LDLT: the zero block makes \a B indefinite).
    /// \a s = max(\f$\|K\|_1\f$,\f$\|K\|_\infty\f$), 1 when \a K is the zero matrix, keeps the unit-norm
    /// borders commensurate with a stiffness matrix whose norm may be ~1e6--1e9, which otherwise
    /// degrades the pivoting.
    ///
    /// Home-made engineering constant: the border scale \a s. The reason for its value is the
    /// sentence above; no measurement of the pivoting effect is recorded.
    /// Home-made (derived below): \a s only rescales the border rows and columns of \a B. For
    /// \f$s>0\f$ the two block rows read \f$Kv + s\check\Phi_{\rm Left}\hat c = \mathrm{rhs}\f$ and
    /// \f$s\Phi^Tv = 0\f$; with \f$c := s\hat c\f$ (the un-scaling done by solve()) they become
    /// \f$Kv + \check\Phi_{\rm Left}c = \mathrm{rhs}\f$ and \f$\Phi^Tv = 0\f$, which contain no \a s.
    /// In exact arithmetic \f$(v,c)\f$ therefore does not depend on \a s.
    ///
    /// Returns false on a non-square \a K, a size mismatch between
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

    Difference from Wouters (2019): the thesis deflates the null vectors of continuous symmetries
    (Alg. 7.2 l.4, 13); this class does not, so they are counted in d.

    ### References
    - M. Wouters, Automatic exploration techniques for the numerical continuation of large-scale nonlinear systems, PhD thesis, Universiteit Antwerpen, 19 Sep 2019, https://repository.uantwerpen.be/docman/irua/dbe220/161765.pdf
    - H. B. Keller, *Numerical solution of bifurcation and nonlinear eigenvalue problems*, in
      Applications of Bifurcation Theory (Rabinowitz, ed.), Academic Press 1977, pp. 359-384.
    - A. D. Jepson, A. Spence, *Folds in solutions of two parameter systems and their calculation.
      Part I*, SIAM J. Numer. Anal. 22(2) (1985) 347-368.
    - D. W. Decker, H. B. Keller, *Multiple limit point bifurcation*, J. Math. Anal. Appl. 75(2)
      (1980) 417-430.

    ### Options table (defaultOptions(), read at call time, never cached)

    | name | type | default | meaning |
    |---|---|---|---|
    | `MaxKernelDim` | int | 2 | requested multiplicity; block size p = min(MaxKernelDim+1,n). One extra column measures the gap. < 1 gives InvalidInput |
    | `KernelMaxIt` | int | 50 | maximum block (subspace) inverse-iteration sweeps |
    | `KernelIterTol` | real | 1e-8 | stop the sweep once EITHER the rotation-blind full-block subspace change is below this, OR both the certified-span change (certifiedChange) and the trailing-σ relative change (trailingSigmaChange) are below this; see computeKernel() |
    | `KernelTol` | real | 1e-6 | residual sigma_i/normK below which phi_i counts as a kernel vector. Must exceed the location error of (U*,L*): at a bisected point sigma ~ \|dlambda/dL\|*\|L-L*\| |
    | `RangeTol` | real | 1e-4 | the Ratio fallback's threshold: rangeResidual <= this decides F_mu in R(F_psi) only when the incoming tangent is inconclusive (share <= LoadShareTol) and F_mu is above the ZeroForceTol noise floor. Same quantity and default as gsALMBase's cosine test SingularPointTestTol |
    | `LoadShareTol` | real | 1e-2 | the incoming tangent's Euclidean load share, share = \|Ldot\| / sqrt(\|Udot\|^2+Ldot^2); share > LoadShareTol selects the Tangent rule, under which F_mu in R(F_psi) EXACTLY (curve argument, see analyse()), whatever rangeResidual says. Same default as gsALMBase's BranchTangentTol. The units of U and L are mixed: meaningful only when U and L are commensurately scaled; invariant under a joint rescaling (c*Udot,c*Ldot), c != 0. Under a secant of arclength ds at a fold, share ~= kappa*ds/2 (kappa = d^2L/ds^2 along the incoming branch); the secant reaches the fallback only while kappa*ds <~ 2e-2 with the default. Home-made engineering constant; see analyse() |
    | `ZeroForceTol` | real | 1e-12 | the NoiseFloor rule, applied only when the tangent is inconclusive: \|F_mu\|_2 <= ZeroForceTol*normK*max(\|U\|_2,1) counts F_mu as round-off, i.e. 0, which lies in every range. normK*\|U\| has the units of a force, so the max(\|U\|_2,1) mix is meaningful only when U is O(1)-scaled; for \|U\|<1 (e.g. the trivial branch U=0) the floor falls back to ZeroForceTol*normK, the units of K. F_mu is a sum of element contributions each up to about \|K\|*\|U\| in magnitude, so its round-off is about c*eps*\|K\|*\|U\| with c <~ 100 summed contributions per entry (FEM) and eps the machine epsilon; 1e-12 ~= 4500*eps leaves a ~50x margin over that round-off. Home-made engineering constant; see analyse() |
    | `FDStep` | real | eps^(1/3) (~6.06e-6 for double) | state-scaled step (units of U, or of L for the lambda-derivatives, times s_U resp. s_L -- see FDScaleFloor below) for the first-difference FD kit (Fmumu, FpsiMu, Fpsipsi) (Wouters (2019) (5.2)-(5.5), p. 110) |
    | `FDStep3` | real | eps^(1/4) (~1.22e-4 for double) | state-scaled step (times s_U -- see FDScaleFloor below) for D3F and D3FMixed (Wouters (2019) p. 111, after (5.8)) |
    | `FDScaleFloor` | real | 1 | state-scale floor for the whole FD kit (Fmumu, FpsiMu, Fpsipsi, D3F, D3FMixed): s_U = max(‖U‖₂,FDScaleFloor), s_L = max(\|L\|,FDScaleFloor); FDStep and FDStep3 are multiplied by s_U (displacement steps) or s_L (load steps), so the relative perturbation per entry is ≈ FDStep/FDStep3 whenever ‖U‖₂ ≥ FDScaleFloor (resp. \|L\| ≥ FDScaleFloor). Units caveat: the floor is ABSOLUTE, in the units of U (and of L); it is meaningful only for O(1)-scaled variables, the same convention as the ZeroForceTol floor max(‖U‖₂,1). Mesh caveat: at U* = 0 (e.g. the CH trivial branch) the floor governs, so a unit-2-norm perturbation has per-entry size ≈ FDStep/sqrt(n), which SHRINKS under mesh refinement; for a mesh comparison the caller should keep the per-entry step fixed, e.g. FDScaleFloor ∝ sqrt(n). A non-finite or ≤ 0 value, or a non-finite s_U/s_L (e.g. ‖U‖₂ overflowing from finite entries), is InvalidInput, checked before any callback. With FDScaleFloor = 1 and ‖U‖₂,\|L\| ≤ 1 (s_U = s_L = 1) every step is bit-identical to the unscaled kit |

*/
// GISMO_EXPORT on the class is required here for the same reason as gsALMBorderedSolver above:
// gsALMBase::branchPointDiagnostics names this class as a complete type, so it is implicitly
// instantiated (hidden visibility) before gsALM_.cpp's own CLASS_TEMPLATE_INST line is reached.
template <class T>
class GISMO_EXPORT gsALMBranching
{
public:
    /// Assembles the Jacobian \f$K=\mathrm{jac}(U,L)\f$ of the residual w.r.t. \a U at \f$(U,L)\f$.
    typedef std::function<bool(const gsVector<T> &, const T, gsSparseMatrix<T> &)> BranchJacobian_t;
    /// \f$f(U,\Lambda)=-\partial R/\partial\Lambda\f$ (gsStructuralAnalysisTypes.h): hence
    /// \f$F_\mu(U,L) = -\mathrm{forcing}(U,L)\f$, or \f$-\mathrm{Force}\f$ for a constant dead load.
    typedef typename gsStructuralAnalysisOps<T>::ALForce_t                          ALForce_t;

    /// Computational outcome of every public method.
    ///
    /// A non-finite Jacobian returned by the jac callback is never Success, with one exception: at
    /// a degree-3 FD point inside diagnose() it surfaces as a kit InvalidInput and, like an
    /// overflow, drops that step set's degree-3 block (`cubicComputed = false`) with Success.
    /// In computeKernel() / analyse() it surfaces as InvalidInput (via the non-finite-normK check) or
    /// FactorizationFailed (via the shift ladder or sweep finiteness tests) -- WHICH of the two
    /// depends on how NaN propagates through normInf1()'s running max/maxCoeff, so neither is
    /// promised. In the FD kit (Fmumu/FpsiMu/Fpsipsi/D3F/D3FMixed) it surfaces as InvalidInput
    /// from the result guard, or from the FDScaleFloor/state-scale guard that precedes every
    /// callback (see \a FDScaleFloor). diagnose() forwards the first non-Success status from
    /// analyse() or the coefficient kit unchanged, except that inside diagnose()'s degree-3 block
    /// an InvalidInput from the kit, or a non-finite bordered back-solve, is treated as an overflow
    /// and drops the degree-3 block (see diagnose()) rather than failing. A non-finite callback
    /// Jacobian at a degree-3 FD point cannot be told apart from an overflow there and takes the
    /// same path.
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
                                 ///< normK (possibly from a non-finite callback Jacobian -- see above), a
                                 ///< non-finite or ≤ 0 FDScaleFloor or non-finite state-scale s_U/s_L, or a
                                 ///< non-finite FD result / analyse / diagnose diagnostic from finite inputs
    }; };

    /// Branch-point classification, Wouters (2019) Def. 7.2 (p. 205) / Def. 7.3; d = kernel dimension of F_ψ.
    /// F_µ ∈ R(F_ψ) is `analysis::FmuInRange`, decided or assumed by analyse() -- see its doxygen for the
    /// hybrid rule (Tangent / NoiseFloor / Ratio / AssumedNoTangent) that sets it.
    /// Difference from Wouters (2019): the thesis deflates the null vectors of continuous symmetries
    /// (Alg. 7.2 l.4, 13); this class does not, so they are counted in d.
    ///
    /// Home-made (derived below): the multiplicity of each type. F_Ψ = [F_ψ, F_µ] is n×(n+1), so by
    /// rank-nullity dim N(F_Ψ) = n+1 − rank F_Ψ. With rank F_ψ = n−d, appending F_µ keeps the rank
    /// when F_µ ∈ R(F_ψ) and raises it by one otherwise; hence dim N(F_Ψ) = d+1 for F_µ ∈ R and d
    /// for F_µ ∉ R (the "m or m+1" of Wouters (2019), p. 206). Def. 7.2 (p. 205), mult =
    /// dim N̂(F_Ψ) − 1, then gives d (F_µ ∈ R) or d−1 (F_µ ∉ R): every row of the table below, and
    /// for d ≥ 3 `FmuInRange ? d : d-1` in analyse(). For d = 0, R(F_ψ) = ℝⁿ, so dim N(F_Ψ) = 1 and
    /// mult = 0. For d = 1 with F_µ ∉ R, dim N(F_ψ) = dim N(F_Ψ) = 1, which is Def. 7.3 (turning
    /// point). Def. 7.2 defines mult only for dim N̂(F_Ψ) ≥ 2; the value 0 for Regular and
    /// TurningPoint is the same formula applied outside that definition. Assumptions: no
    /// continuous-symmetry null vectors (see the difference noted above), and d is the numerically
    /// certified kernel dimension, taken as the exact rank deficiency.
    ///
    /// Home-made convention: the names DoubleKernelMultiplicityOne, HigherOrder and Unresolved are
    /// this class's own, and multiplicity −1 is the sentinel for "no classification". Unresolved
    /// covers d == p < n (the kernel may be larger than the block) and a left/right dimension
    /// mismatch: for square K, dim N(K) = n − rank K = n − rank Kᵀ = dim N(Kᵀ), so a mismatch can
    /// only be a tolerance effect.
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
        gsVector<T> ritzValues;     ///< p, signed Rayleigh quotients φ_iᵀ M φ_i of the refined Ritz
                                    ///< vectors. @warning these are Rayleigh quotients, NOT eigenvalues:
                                    ///< a TRAILING column (i ≥ dim) sitting in a near-degenerate ±λ pair
                                    ///< can report anything in [−λ,λ], depending on how the sweep
                                    ///< happens to rotate inside that pair. Only the CERTIFIED columns'
                                    ///< singular values (residual ≤ KernelTol) are meaningful as kernel
                                    ///< residuals.
        index_t     dim;            ///< d = number of leading columns with residual ≤ KernelTol
        T           normK;          ///< max(‖K‖_1, ‖K‖_∞)
        bool        gapMeasured;    ///< true iff 1 ≤ d < p
        T           gapRatio;       ///< σ_{d−1}/σ_d when gapMeasured, else 0 (meaningless)
        index_t     iterations;     ///< sweeps performed
        T           subspaceChange; ///< last sweep's rotation-blind subspace change
        bool        converged;      ///< true once EITHER subspaceChange ≤ KernelIterTol (the full-block
                                    ///< rotation-blind change) OR (certifiedChange ≤ KernelIterTol AND
                                    ///< trailingSigmaChange ≤ KernelIterTol) before KernelMaxIt. The
                                    ///< second clause lets the sweep stop once the CERTIFIED kernel span
                                    ///< and the trailing residual gap have both settled, even while a
                                    ///< near-degenerate trailing pair keeps rotating inside its own
                                    ///< eigenspace (see computeKernel()'s doxygen). Informational only:
                                    ///< kernel vectors are certified by their own residual, not by this
                                    ///< flag.
        T           shift;          ///< diagonal shift σ used by the ladder (0 = unshifted)
        T           certifiedChange;     ///< Frobenius change of the CERTIFIED leading-d_k refined-Ritz
                                    ///< columns between this sweep and the previous one, rotation-blind
                                    ///< (‖C_prev − C(Cᵀ C_prev)‖_F over those columns);
                                    ///< std::numeric_limits<T>::max() on the first sweep or whenever
                                    ///< d_k changed since the last sweep, 0 when d_k == 0. See
                                    ///< computeKernel()'s doxygen (the two-clause stop rule).
        T           trailingSigmaChange; ///< max over the TRAILING refined-Ritz columns (i ≥ d_k) of the
                                    ///< relative change |σ_i^{(k)} − σ_i^{(k−1)}|/σ_i^{(k)} between this
                                    ///< sweep and the previous one; 0 when there are no trailing
                                    ///< columns, std::numeric_limits<T>::max() on the first sweep, and a
                                    ///< term with σ_i^{(k)} = σ_i^{(k−1)} = 0 counts as 0. See
                                    ///< computeKernel()'s doxygen.

        kernelResult()
        : dim(0), normK(0), gapMeasured(false), gapRatio(0), iterations(0),
          subspaceChange(0), converged(false), shift(0), certifiedChange(0), trailingSigmaChange(0)
        {}
    };

    /// The rule that decided (or assumed) F_µ ∈ R(F_ψ); see analyse()'s doxygen for the hybrid
    /// decision table. First match wins, in this order: NotApplicable, Tangent, NoiseFloor, Ratio;
    /// AssumedNoTangent is exclusive to the 4-argument overload.
    struct rangeRule { enum type {
        AssumedNoTangent = 0, ///< no tangent given (4-argument analyse): F_µ ∈ R is ASSUMED, per pde2path's qswibra
        Tangent          = 1, ///< share = |L̇|/sqrt(‖U̇‖₂²+L̇²) > LoadShareTol: F_µ ∈ R EXACTLY (curve argument, see analyse())
        NoiseFloor       = 2, ///< tangent inconclusive (share ≤ LoadShareTol) and ‖F_µ‖₂ ≤ the ZeroForceTol floor: F_µ counts as 0, in every range
        Ratio            = 3, ///< tangent inconclusive and F_µ above the floor: rangeResidual ≤ RangeTol decides (Wouters (2019) ξ_j test)
        NotApplicable    = 4  ///< d = dim N(F_ψ) = 0: K is non-singular, so R(F_ψ) = ℝⁿ and the range
                              ///< question is vacuous. Overrides every other rule; `FmuInRange` is
                              ///< still set to true (trivially, R(K) is everything) and
                              ///< `rangeVerified` keeps its usual meaning (whether a tangent was given).
                              ///< Set only on a Success outcome.
                              ///<
                              ///< Home-made (derived below): d = 0 means that no column has
                              ///< σ_i/normK ≤ KernelTol, so K is treated as non-singular and
                              ///< R(K) = ℝⁿ ∋ F_µ. "Non-singular" is the tolerance decision of
                              ///< KernelTol, not an exact rank.
    }; };

    /**
        @brief Output of analyse.

        `outcome` always equals the value analyse returned. Fields are filled up to the point of
        failure; on any non-Success outcome, `type` is forced back to Unresolved and
        `multiplicity` to -1 even when a classification had already been computed earlier in the
        same call (e.g. the 6-argument overload's tangent cross-check failing after v^(0) already
        succeeded) -- a caller may trust type, multiplicity and `rule` only when outcome == Success.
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
        T            rangeResidualNorm;       ///< ‖Φ̆ᵀF_µ‖ / ‖F_µ‖ (rotation-invariant companion; same zero rules); diagnostic only. Home-made; derived in analyse()
        T            rangeResidualAbs;        ///< ‖Φ̆ᵀF_µ‖₂, UNnormalised (0 when d == 0 or `left.basis` has no columns); diagnostic only. Home-made; derived in analyse()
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
        gsVector<T>  v0FromTangent;           ///< (tangentU0/tangentL0) with the right kernel projected out.
                                              ///< Home-made; derived in analyse()
        T            v0TangentRelDiff;        ///< ‖v0FromTangent − v0‖ / max(‖v0‖,‖v0FromTangent‖), 0 if both 0.
                                              ///< Home-made; derived in analyse()

        analysis()
        : outcome(status::InvalidInput), type(pointType::Unresolved), multiplicity(-1),
          leftIsRight(false), rangeResidual(0), rangeResidualNorm(0), rangeResidualAbs(0),
          FmuInRange(false), rangeVerified(false), tangentLoadShare(-1), rule(rangeRule::AssumedNoTangent),
          v0Computed(false), v0FromTangentComputed(false), v0TangentRelDiff(0)
        {}
    };

    /**
        @brief Degree-2/3 reduced-system coefficients at ONE pair of FD steps, computed by
        diagnose() -- see that method's doxygen for the recipe, Wouters (2019) §7.6.1 (7.52)-(7.61)
        with the four differences from the printed thesis listed in diagnose()'s documentation.
        All quantities live in the (7.20)-rotated LEFT frame
        \f$\check\varphi_1,\check\varphi_2\f$; the index convention is that of Wouters (2019): a
        coefficient with index i multiplies \f$\alpha_1^i\alpha_2^{k-i}\f$, so i = 0 is the pure-
        \f$\alpha_2\f$ term.
    */
    struct coefficients
    {
        T FDStep, FDStep3;              ///< option values used for this step set (h, or 4h)
        T stepScaleU, stepScaleL;       ///< s_U, s_L (the state-scale floor applied to FDStep/FDStep3)
        bool        rotationDefined;    ///< ‖g‖ > 0 in the (7.20) rotation ψ̆ → φ̆; false ⇒ φ̆ = ψ̆
                                        ///< (unrotated) and b⁽¹⁾ = 0. Home-made; derived in diagnose()
        gsMatrix<T> PhiLeft;            ///< n×2, the rotated left basis (columns φ̆1, φ̆2)
        gsMatrix<T> y2;                 ///< n×3, y_i⁽²⁾ = ½F_ψψ[φ2,φ2], F_ψψ[φ1,φ2], ½F_ψψ[φ1,φ1] (i=0,1,2)
        gsVector<T> t0, t1, t2;         ///< t0 = ½F_ψψ[v⁽⁰⁾,v⁽⁰⁾]+F_ψµv⁽⁰⁾+½F_µµ; t_a = F_ψψ[φa,v⁽⁰⁾]+F_ψµφa (a=1,2)
        T b1, b2, b3;                   ///< b⁽¹⁾ = ⟨φ̆1,t1⟩, b⁽²⁾ = ⟨φ̆2,t2⟩, b⁽³⁾ = ⟨φ̆1,t2⟩
        gsMatrix<T> B;                  ///< 2×2, [[b1,b3],[0,b2]] -- the reduced-system's linear part
        T normB, Bratio, b1Rel, b2Rel;  ///< ‖B‖₂ (spectral norm); σ_min(B)/σ_max(B) (rotation-invariant
                                        ///< transversality; 0 ⇔ b1·b2 = 0); |b1|/‖t1‖, |b2|/‖t2‖ (0 when
                                        ///< the norm is 0).
                                        ///< Home-made (derived below): B is upper triangular, so
                                        ///< σ_max²σ_min² = det(BᵀB) = (b1b2)², i.e. σ_max·σ_min = |b1b2|,
                                        ///< and Bratio = 0 ⇔ b1b2 = 0, the failure of the thesis's
                                        ///< b⁽¹⁾ ≠ 0, b⁽²⁾ ≠ 0 ((7.15), (7.16), p. 212; p. 228). Basis
                                        ///< invariance: t_a = F_ψψ[φ_a,v⁽⁰⁾]+F_ψµφ_a is linear in φ_a, and v⁽⁰⁾
                                        ///< depends on Φ only through span Φ (F_ψv = −F_µ, Φᵀv = 0). So Φ → ΦR
                                        ///< (R orthogonal) and a left basis φ̆Q of the same span (Q orthogonal)
                                        ///< give B → QᵀBR, and (QᵀBR)ᵀ(QᵀBR) = Rᵀ(BᵀB)R has the eigenvalues of
                                        ///< BᵀB: normB and Bratio depend on neither basis, b1, b2, b3, b1Rel
                                        ///< and b2Rel do. Since ⟨φ̆2,t1⟩ = 0, |b1| = ‖φ̆ᵀt1‖₂, and φ̆φ̆ᵀ is the
                                        ///< orthogonal projector onto N(F_ψᵀ) = R(F_ψ)^⊥, so b1Rel =
                                        ///< dist(t1,R(F_ψ))/‖t1‖ ∈ [0,1]: how far t1 is from violating (7.15)
                                        ///< for j = 1. b2Rel = |⟨φ̆2,t2⟩|/‖t2‖ ∈ [0,1] by Cauchy–Schwarz with
                                        ///< ‖φ̆2‖ = 1: the relative size of the q3 of (7.20) that (7.16) needs
                                        ///< non-zero. Assumes Φ and ψ̆ span the exact kernels; the computed
                                        ///< bases are only approximate
        gsMatrix<T> a2;                 ///< 2×3, a2(j-1,i) = a_i^(2,j) = ⟨φ̆_j, y_i⁽²⁾⟩, i = 0,1,2
        gsVector<T> rel2, rel2Scaled;   ///< 4 entries each: the degree-2 Lemma 7.11 relation residuals,
                                        ///< raw and scaled by S_2 = ‖B‖₂·max_i‖y_i⁽²⁾‖₂ (0 when S_2 = 0).
                                        ///< Home-made; derived at _relationResiduals
        T maxRel2Scaled;                ///< max_i |rel2Scaled_i| -- the corrected test statistic
                                        ///< (reported, never thresholded: the relations hold iff
                                        ///< non-isolated solutions exist, Wouters (2019) Lemma 7.11)
        T thesisMin2;                   ///< the printed Alg. 7.7 statistic at k = 2, with the loop range
                                        ///< i = 0,1,2 and a₂ in the i = 2 relation (the thesis prints
                                        ///< i = 1,2,3 and a₀: Alg. 7.7 l.15, l.21, p. 237), raw and
                                        ///< unscaled: reported for comparison only. Its printed
                                        ///< use (stop when below a computed threshold, Step 5a p. 215) is
                                        ///< inconsistent with the thesis's own Lemma 7.11 and pp. 227-228:
                                        ///< the relations hold ⇔ non-isolated ⇒ continue, not stop
        T p2;                           ///< max_θ |det[Bê(θ),A2(ê(θ))]| / ‖B‖₂, ê = (cosθ,sinθ), sampled
                                        ///< at N = 3600 angles (π-periodic); 0 if ‖B‖₂ = 0. Invariant
                                        ///< under an orthogonal change of either kernel basis.
                                        ///< Home-made (derived below): by the identity at _relationResiduals,
                                        ///< det[Bê(θ),A2(ê(θ))] is the homogeneous polynomial whose
                                        ///< coefficients are rel2. A homogeneous polynomial that vanishes on
                                        ///< the unit circle vanishes everywhere, so, in exact arithmetic and
                                        ///< with the maximum over all θ, p2 = 0 ⇔ the degree-2 Lemma 7.11
                                        ///< relations hold. The determinant has degree 1+k in ê and
                                        ///< ê(θ+π) = −ê(θ), so it changes by (−1)^(k+1) and its modulus is
                                        ///< π-periodic: sampling [0,π) suffices. Left basis φ̆ → φ̆Q (Q
                                        ///< orthogonal): Bê → QᵀBê and A2 → QᵀA2, so the determinant changes by
                                        ///< det Qᵀ = ±1 and ‖B‖₂ does not change. Right basis Φ → ΦR:
                                        ///< A2(α) = φ̆ᵀ·½F_ψψ[Φα,Φα] (y_0 = ½F_ψψ[φ2,φ2], y_1 = F_ψψ[φ1,φ2],
                                        ///< y_2 = ½F_ψψ[φ1,φ1]) and Bα = φ̆ᵀ(F_ψψ[Φα,v⁽⁰⁾]+F_ψµΦα) are, in the
                                        ///< basis ΦR with coordinates α', the same functions of α = Rα'; R maps
                                        ///< the unit circle onto itself, so the maximum is unchanged. F → cF scales the
                                        ///< determinant by c² and ‖B‖₂ by c, so p2 ∝ c
                                        ///< (TEST(mustar_invariance_F_scale_and_phi_rescale) records p2 ×2 at
                                        ///< c = 2).
                                        ///< Home-made engineering constant: N = 3600 sample angles; no
                                        ///< calibration or measurement is recorded.
                                        ///< Home-made; derivation open: the relative sampling error of the
                                        ///< maximum stated at _relationResiduals. Bounding it needs a bound on the
                                        ///< second derivative of a trigonometric polynomial (a Bernstein-type
                                        ///< inequality), which no reference document holds
        T t0Abs;                        ///< max_j |⟨φ̆_j,t0⟩|
        T t0Effect;                     ///< 2·max(|κ0|,|κ1|)·t0Abs/‖B‖₂ -- the relative perturbation of
                                        ///< B that the degree-3 system (7.63) drops from (7.62) by
                                        ///< assuming (7.17); 0 when !cubicComputed or ‖B‖₂ = 0.
                                        ///< Home-made (derived below): with τ_j = ⟨φ̆_j,t0⟩, (7.62) differs
                                        ///< from (7.63) by E = 2[[κ1τ1, κ0τ1],[κ1τ2, κ0τ2]] added to B
                                        ///< (κ1 goes with the t1 column, κ0 with the t2 column, (7.61),
                                        ///< p. 228). So max_ij|E_ij| = 2·max(|κ0|,|κ1|)·max(|τ1|,|τ2|) =
                                        ///< t0Effect·‖B‖₂. For a 2×2 matrix max|E_ij| ≤ ‖E‖₂ ≤ ‖E‖_F ≤
                                        ///< 2·max|E_ij|, so t0Effect ≤ ‖E‖₂/‖B‖₂ ≤ 2·t0Effect: the relative
                                        ///< perturbation of B within a factor 2. τ = 0 exactly when (7.17)
                                        ///< holds, because t0 ∈ R(F_ψ) ⇔ ψ̆ᵀt0 = 0
        bool cubicComputed;             ///< b2 != 0 (exactly), κ0 and κ1 finite, AND every degree-3
                                        ///< intermediate and result finite (z⁽²⁾, q⁽¹⁾, the
                                        ///< back-solves, y⁽³⁾, a⁽³⁾, rel3, t0Effect, …).
                                        ///< Otherwise every field below is empty (matrices/vectors)
                                        ///< or 0 (scalars), κ included, and the degree-2 block above
                                        ///< is still reported with Success. The usual cause of the
                                        ///< second case is a huge but finite κ = −a^(2,2)/b⁽²⁾ at a
                                        ///< tiny non-zero b⁽²⁾: κ² overflows in z⁽²⁾. A non-finite
                                        ///< callback Jacobian at a degree-3 FD point also lands
                                        ///< here. b2 == 0 distinguishes the division guard from the
                                        ///< overflow case. A division/overflow guard, not a decision.
                                        ///< Home-made convention: κ_i⁽¹⁾ = −a_i^(2,2)/b⁽²⁾ (Wouters (2019)
                                        ///< Alg. 7.6 Step 5b, p. 215) is defined only for b⁽²⁾ ≠ 0, which the
                                        ///< thesis assumes ((7.16); p. 228). The test is exactly ≠ 0, with no
                                        ///< tolerance: a guard against division by zero, not a decision on
                                        ///< the size of b⁽²⁾. The finiteness checks are the overflow guard:
                                        ///< κ² enters z⁽²⁾, so a finite κ above about 1.3e154 (the square
                                        ///< root of the largest double, about 1.8e308) overflows. No
                                        ///< threshold is introduced
        T kappa0, kappa1;                ///< κ0⁽¹⁾ = −a0^(2,2)/b2, κ1⁽¹⁾ = −a1^(2,2)/b2
        gsMatrix<T> z2;                  ///< n×3, z_i⁽²⁾ = y_i + κ-combinations of t0,t1,t2 (7.56)
        gsMatrix<T> q1;                  ///< n×2, columns q0⁽¹⁾ = κ0 v⁽⁰⁾ + φ2, q1⁽¹⁾ = κ1 v⁽⁰⁾ + φ1
        gsMatrix<T> v2;                  ///< n×3, the three extra back-solves v_i⁽²⁾ on the stored
                                        ///< bordered factorisation, F_ψ v_i = −z_i − Φ̆c_i, ⟨φ_j,v_i⟩ = 0.
                                        ///< Home-made; derived in diagnose()
        gsMatrix<T> v2Multiplier;        ///< 2×3, the bordered multipliers c_i = Φ̆ᵀrhs (UNrotated left
                                        ///< basis); ≈ 0 iff z_i⁽²⁾ ∈ R(F_ψ), which -- under (7.17) --
                                        ///< happens iff the degree-2 Lemma 7.11 relations hold.
                                        ///< Home-made; derived in diagnose()
        gsMatrix<T> y3, y3FF, y3D3;      ///< n×4 each, the degree-3 coefficients y_i⁽³⁾ = F_ΨΨ[Q,V] terms
                                        ///< (y3FF, "Koiter-F" part) plus ⅙/½/½/⅙·D³[·,·,·] terms (y3D3,
                                        ///< "Koiter-D3" part); y3 = y3FF + y3D3.
                                        ///< Home-made convention: at k = 3 the middle sum of (7.28), p. 216,
                                        ///< is empty (k1 runs from 2 to 1), so y_i⁽³⁾ is the F_ΨΨ[(q;κ),(v;0)]
                                        ///< sum (y3FF) plus the j = 3 term (1/3!)ΣD³_ΨF (y3D3): the split is the
                                        ///< split of (7.28) into its first and last sums. The names "Koiter-F"
                                        ///< and "Koiter-D3" are labels only; no reference document defines them
        gsMatrix<T> a3, a3FF, a3D3;      ///< 2×4 each, a_i^(3,j) = ⟨φ̆_j,y_i⁽³⁾⟩ (Wouters (2019) Alg. 7.6, iteration Step 3) and its two Koiter-type
                                        ///< parts, i = 0..3. Home-made convention: a = φ̆ᵀy is linear, so
                                        ///< a3 = a3FF + a3D3 in exact arithmetic; each is projected from its
                                        ///< own y, so the identity holds to rounding
        gsMatrix<T> a3Cancellation;      ///< 2×4, |a3FF+a3D3|/(|a3FF|+|a3D3|) per cubic coefficient,
                                        ///< in [0,1] (defined as 1 when both parts are exactly 0);
                                        ///< values ≪ 1 mean heavy cancellation between the two Koiter-
                                        ///< type contributions (digits lost ≈ −log10 of the value).
                                        ///< Coefficients that vanish by symmetry show both parts at FD
                                        ///< noise -- the consumer filters those.
                                        ///< Home-made (derived below): by the triangle inequality
                                        ///< |FF+D3| ≤ |FF|+|D3|, so the value lies in [0,1]; the value 1 at
                                        ///< both parts 0 is a convention. Assume each part carries a relative
                                        ///< error ≤ ε (FD and rounding): the sum then has absolute error
                                        ///< ≤ ε(|FF|+|D3|) and relative error ≤ ε/value, so the error is
                                        ///< amplified by 1/value, i.e. by −log10(value) decimal digits. This
                                        ///< error model is an assumption, not a cited bound.
                                        ///< Home-made; derivation open: that coefficients vanishing by symmetry
                                        ///< show both parts at FD noise; nothing shows that each part vanishes
                                        ///< separately under the symmetry
        gsVector<T> rel3, rel3Scaled;    ///< 5 entries each, as rel2/rel2Scaled but at degree k = 3
        T maxRel3Scaled, thesisMin3, p3; ///< as the degree-2 counterparts, at k = 3.
                                        ///< Home-made; see p2. Home-made; derivation open: the right-basis
                                        ///< invariance of p3 (κ, q⁽¹⁾ and v⁽²⁾ are built in a frame fixed by
                                        ///< the (7.20) rotation); the left-basis invariance is that of p2
        bool muStarDefined;              ///< ‖B‖₂ > 0, p3 > 0 and p2²/(p3‖B‖₂) finite
        T muStar;                        ///< the m = 2 analogue of m = 1's near-cancellation measure
                                        ///< a2²/(a3·b): \f$\mu^* = p_2^2/(p_3\|B\|_2)\f$ when
                                        ///< `muStarDefined`, else 0. p3 = 0 (the quadratic always
                                        ///< governs), ‖B‖₂ = 0 and an overflowing quotient (e.g. a
                                        ///< subnormal p3) are undefined and store 0, so no infinity
                                        ///< is ever stored. p2 = 0 (the D4 case, where the quadratic
                                        ///< never selects a direction) is defined with µ* = 0,
                                        ///< unless p3·‖B‖₂ underflows to 0 (then 0/0 makes it
                                        ///< undefined too). If p3·‖B‖₂ overflows while p2² does not,
                                        ///< µ* = 0 is stored as defined: it is the limit, the true
                                        ///< value being below p2²/std::numeric_limits<T>::max(). Derivation: on
                                        ///< the reduced system A2(α)+βBα+A3(α) = 0 with α = ρê(θ), the
                                        ///< component of the polynomial PERPENDICULAR to Bê is β-free:
                                        ///< ρ²det[Bê,A2(ê)]+ρ³det[Bê,A3(ê)] = 0, so directions are
                                        ///< selected by the quadratic obstruction while ρ ≲ p2/p3 and by
                                        ///< the cubic beyond it; the β reached at that crossover scales
                                        ///< like ρ·p2, giving µ* = p2²/(p3‖B‖). Checked invariant under:
                                        ///< φ → sφ, φ̆ → s̆φ̆ (any s, s̆); orthogonal changes of either
                                        ///< kernel basis; F → cF; a U-unit rescaling U → γU; mesh
                                        ///< refinement (the same s, s̆ scalings). µ* ∝ η under a µ-unit
                                        ///< rescaling µ → ηµ -- it CARRIES THE UNITS of µ, like the
                                        ///< m = 1 quantity. µ* measures only the part of A2 perpendicular
                                        ///< to Bê, the direction-selecting part; the parallel part is
                                        ///< what κ absorbs (it tilts β linearly in ρ, β1 = κα), so
                                        ///< µ* = 0 (D4-type, relations hold) does NOT mean the quadratic
                                        ///< plays no role, only that it selects no direction. A
                                        ///< quadratic coefficient that MOVES between the `fine` and
                                        ///< `coarse` step sets is FD noise; one that does not move is
                                        ///< discretisation. Comparing µ* to the continuation step is the
                                        ///< caller's rule (outside this class, which applies no threshold).
                                        ///< Home-made (derived below; no analogue in BifurcationKit
                                        ///< `get_normal_formNd` or pde2path `qswibra`/`cswibra`, which
                                        ///< solve the reduced equations without comparing the quadratic
                                        ///< and cubic parts): the derivation above is checked
                                        ///< against the code, muStarVal = p2²/(p3‖B‖₂) when ‖B‖₂ > 0 and
                                        ///< p3 > 0, with the "store 0" cases listed above. Derived:
                                        ///< det[Bê,Bê] = 0 removes the β term of A2(α)+βBα+A3(α) = 0 at
                                        ///< α = ρê, which leaves the β-free equation
                                        ///< ρ²det[Bê,A2(ê)]+ρ³det[Bê,A3(ê)] = 0. With the maxima over θ as
                                        ///< the size of each term, the quadratic dominates while ρ ≲ p2/p3:
                                        ///< both p's are divided by the same ‖B‖₂, so p2/p3 is the ratio of
                                        ///< the maxima of the two determinants.
                                        ///< Home-made; derivation open: "the β reached at that crossover
                                        ///< scales like ρ·p2". The component of the system parallel to Bê
                                        ///< fixes β ≈ −ρ⟨Bê,A2(ê)⟩/‖Bê‖² + O(ρ²), the parallel part of A2 that
                                        ///< κ absorbs, while p2 measures the perpendicular part; so this
                                        ///< step is a dimensional estimate, not a derivation.
                                        ///< Home-made; derivation open: the m = 1 analogue a2²/(a3·b); no
                                        ///< reference document holds such a measure. The thesis has none, and
                                        ///< Mei & Schwarzer (1996), cited by Wouters (2019) as [73], was not
                                        ///< opened.
                                        ///< Recorded checks of the invariances listed after "Checked invariant
                                        ///< under": TEST(mustar_invariance_F_scale_and_phi_rescale) checks
                                        ///< F → cF and U → γU at factor 2; F → cF also follows from p2, p3 ∝ c
                                        ///< and ‖B‖₂ ∝ c (see p2); orthogonal changes of the left basis follow
                                        ///< from the invariance of p2, p3 and ‖B‖₂ under φ̆ → φ̆Q (see p2). No
                                        ///< test or derivation records the right-basis change (beyond p2),
                                        ///< µ → ηµ or mesh refinement: not recorded.
                                        ///< The fine/coarse sentence above: Home-made (derived at `coarse`)
        coefficients()
        : FDStep(0), FDStep3(0), stepScaleU(0), stepScaleL(0), rotationDefined(false),
          b1(0), b2(0), b3(0), normB(0), Bratio(0), b1Rel(0), b2Rel(0),
          maxRel2Scaled(0), thesisMin2(0), p2(0), t0Abs(0), t0Effect(0),
          cubicComputed(false), kappa0(0), kappa1(0),
          maxRel3Scaled(0), thesisMin3(0), p3(0),
          muStarDefined(false), muStar(0)
        {}
    };

    /**
        @brief Output of diagnose(): both step sets' coefficients() PLUS the analyse() they share.
    */
    struct diagnostics
    {
        typename status::type outcome; ///< == the value diagnose() returned
        analysis     point;            ///< the analyse() result, ONE run shared by both step sets
        bool         computed;         ///< true iff `point.type == Double && point.v0Computed` AND both
                                       ///< step sets were computed successfully (then `outcome ==
                                       ///< Success`, and `fine`/`coarse` are filled). false otherwise,
                                       ///< in particular on any failure: `fine` may then be filled or
                                       ///< partial and `coarse` empty -- do not read either when
                                       ///< `computed` is false.
        coefficients fine;             ///< computed at the option FDStep/FDStep3
        coefficients coarse;           ///< computed at 4·FDStep, 4·FDStep3 (same kernel/v⁽⁰⁾/factorisation).
                                       ///< Home-made engineering constant: the factor 4; no calibration or
                                       ///< measurement is recorded, and TEST(overloads_and_step_sets) checks it
                                       ///< as a value only.
                                       ///< Home-made (derived below), the rule that a coefficient moving between
                                       ///< `fine` and `coarse` is FD noise: truncation errors scale like h² and
                                       ///< round-off like machineEps/h (first differences) or machineEps/h²
                                       ///< (second differences), see the FDStep and FDStep3 options. At step 4h a
                                       ///< truncation error is ×16 and a round-off error ×1/4 (first) or ×1/16
                                       ///< (second). The exact derivative, including the mesh discretisation error
                                       ///< of the model, does not depend on h. So, to leading order, a coefficient
                                       ///< whose value changes between the two sets carries an FD error: the
                                       ///< change is of the size of the larger of the two sets' FD errors
                                       ///< (15/16 of the coarse-set error when truncation dominates, 3/4 (first) or
                                       ///< 15/16 (second differences) of the fine-set error when round-off
                                       ///< dominates), and the fine-set error can be 15 times smaller than the
                                       ///< change. One that does not change is dominated by
                                       ///< h-independent parts. Assumption: `coarse` reuses `point`, so errors of
                                       ///< the kernel, v⁽⁰⁾ and the factorisation are the same in both sets; a
                                       ///< coefficient dominated by them does not move either, and the rule would
                                       ///< read it as discretisation
        diagnostics() : outcome(status::InvalidInput), computed(false) {}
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
        block (subspace) inverse iteration. Inverse iteration with nearly singular matrices:
        Peters & Wilkinson (1979), SIAM Rev. 21(3) 339-360 (not verified against the text).

        Home-made (derived below): the action of one sweep. If Mx = 0 then (M+σI)x = σx, so one
        solve multiplies the component along x by 1/σ; if Mx = λx then (M+σI)⁻¹x = x/(λ+σ). One
        sweep therefore amplifies a kernel component by |λ+σ|/σ relative to the component along an
        eigenvector with eigenvalue λ; unshifted (σ = 0, near-singular M) the ratio is |λ|/|λ_min|.
        The shift only changes what is amplified: the residuals are measured with the UNshifted M,
        so it does not loosen the kernel test. Assumption: M has a basis of eigenvectors. The
        convergence of the iteration is not derived here.
        Home-made engineering constant: MaxKernelDim = 2, because Double (multiplicity 2) is the
        only type a multiplicity-2 branch-switching analysis applies to.
        Home-made engineering constant: p = MaxKernelDim+1, the extra column measures the gap (see `gapRatio`).
        Home-made engineering constant: KernelMaxIt = 50, no calibration or measurement is recorded.
        Home-made engineering constant: KernelIterTol = 1e-8; its record is the comment above the
        stop test in computeKernel's body (one recorded case,
        TEST(kernel_stop_clause2_and_first_sweep); no other calibration is recorded).

        Complexity: 1 to 4 factorisations (the shift ladder), KernelMaxIt·p back-solves, O(n p^2)
        per sweep, PLUS O(nnz p + n p^2) per sweep for the per-sweep refined-Ritz extraction that
        drives the stop rule below, and one more O(nnz p + n p^2) for the final extraction after
        the loop -- p = min(MaxKernelDim+1,n).

        Algorithm:
        -# normK = max(‖K‖_1,‖K‖_∞), one O(nnz) pass over the nonzeros (max abs column sum, max
           abs row sum). This is at least as permissive as a residual measured in the 2-norm, and at most
           sqrt(max(m_r,m_c)) times more permissive (m_r, m_c: the largest number of nonzeros in a
           row, in a column; derived below). The first half holds since
           ‖K‖_2 ≤ sqrt(‖K‖_1‖K‖_∞) ≤ normK (a standard norm inequality, e.g.
           Golub & Van Loan; not verified against the text); for FEM matrices with a bounded nonzero count
           per row it stays within a factor sqrt(nnz/row) of ‖K‖_2, INDEPENDENT of n. The
           Frobenius norm, by contrast, grows like sqrt(n)‖K‖_2 under mesh refinement, which would
           silently loosen KernelTol with mesh size.

           Home-made (derived below): normK as the residual scale. sqrt(ab) ≤ max(a,b) gives
           ‖K‖_2 ≤ normK, hence σ_i/normK ≤ σ_i/‖K‖_2: the test σ_i/normK ≤ KernelTol accepts
           everything the 2-norm-relative test σ_i/‖K‖_2 ≤ KernelTol accepts, and possibly more.
           Bound on how much more: with m_r the largest number of nonzeros in a row, Cauchy–Schwarz
           gives Σ_j|K_ij| ≤ sqrt(m_r)‖Kᵀe_i‖₂ ≤ sqrt(m_r)‖K‖_2, so ‖K‖_∞ ≤ sqrt(m_r)‖K‖_2; likewise
           ‖K‖_1 ≤ sqrt(m_c)‖K‖_2 with m_c the largest number of nonzeros in a column. So
           normK ≤ sqrt(max(m_r,m_c))‖K‖_2: the test is at most that factor looser than the 2-norm
           test, a factor that does not depend on n.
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
           Gram-Schmidt PLUS one full reorthogonalisation pass ("twice is enough": shown for classical
           Gram-Schmidt by Giraud, Langou, Rozložník & van den Eshof (2005), Numer. Math. 101; not
           verified for the modified variant used here; NOT single-pass
           classical GS). Next to an exact kernel the shifted solve amplifies kernel components by
           up to ‖K‖/σ ~ 1e12: the columns become nearly parallel and single-pass classical GS
           loses orthogonality completely, while MGS2 keeps about eps·1e12 ~ 1e-4 relative accuracy
           in the non-kernel column -- enough for the gap ratio.

           Home-made; derivation open: the estimate "MGS2 keeps about eps·1e12 ~ 1e-4" is not
           derived. With eps = 2.2e-16 for double, eps·1e12 ≈ 2.2e-4; the factor 1e12 is the
           one-sweep amplification |λ|/σ of a kernel component over a component along an eigenvector
           with eigenvalue λ, |λ| ≈ ‖K‖_2, on the first shifted rung σ = 1e-12·dmax. Since
           |M_kk| = |e_kᵀMe_k| ≤ ‖M‖_2, dmax ≤ max(1,‖K‖_2), so the ratio is ≈ 1e12 only when
           dmax ≈ ‖K‖_2 ≥ 1; on the later rungs it is 1e10 and 1e8, and unshifted it is
           ‖K‖_2/|λ_min|, without bound. That the non-kernel column keeps a relative error of the
           order of eps times this amplification is a floating-point error bound for (re)orthogonalised
           Gram-Schmidt that is not derived here: Giraud et al. (2005) treat the orthogonality of
           classical Gram-Schmidt with reorthogonalisation, not the accuracy of this column.

           The subspace change is the
           rotation- and sign-blind `dist = ‖V_prev − V_new(V_new^T V_prev)‖_F` (bounds the sine of
           the largest principal angle from above, exactly 0 for equal spans); do NOT use
           sqrt(1-cos^2), which cancels below ~1e-8. THEN, every sweep, a refined-Ritz pass on the
           just-updated V (`Zw = M·V`, ascending SVD as in the post-loop extraction below) gives
           this sweep's certified dimension `d_k` (leading columns with σ_i/normK ≤ KernelTol) and
           its certified block `C^{(k)}`. Two more quantities are formed from consecutive sweeps:
           `certifiedChange` = the rotation-blind Frobenius change of the leading `d_k` columns of
           `C^{(k)}` versus the previous sweep's (only when `d_k ≥ 1` and unchanged from the
           previous sweep; std::numeric_limits<T>::max() on the first sweep or whenever `d_k`
           changed; 0 when `d_k == 0`), and `trailingSigmaChange` = the max relative change
           |σ_i^{(k)}−σ_i^{(k−1)}|/σ_i^{(k)} over the TRAILING columns i ≥ d_k (0 with none, max()
           on the first sweep). Stop (`converged = true`) as soon as EITHER dist ≤ KernelIterTol
           (the full-block rule) OR (`certifiedChange` ≤ KernelIterTol AND
           `trailingSigmaChange` ≤ KernelIterTol). The second clause is what lets the sweep stop at
           a branch point whose trailing column sits in a near-degenerate ±λ pair of M: σ = ‖Mb‖
           is constant however b rotates inside that pair, so σ
           converges quadratically in the rotation angle while `dist` (which sees the rotation
           itself) does not settle -- a 1e-8 σ-change already certifies a ~1e-4 vector-angle
           accuracy, ample for a KernelTol-scale residual test. Non-convergence never fails the
           call -- it only sets `converged = false`. This is EXPECTED when p < n at an (almost)
           exactly singular K: the p-th, non-kernel column jitters at ~eps·‖K‖/|λ_min|, and kernel
           vectors are certified by their own residual, not by this flag.
        -# Refined-Ritz extraction (refined Ritz vectors: Jia (1997), Linear Algebra Appl. 259;
           reference not verified): Z = M·V (dense n×p), `svd = Z.jacobiSvd(ComputeFullV)` reversed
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

        Home-made (derived below): the dimension rule. Let φ be a unit column of `block`,
        σ = ‖Mφ‖₂ and ρ = φᵀMφ (`ritzValues`). Cauchy–Schwarz gives |ρ| ≤ σ, and
        ‖Mφ−ρφ‖₂² = σ² − 2ρ² + ρ² = σ² − ρ² ≤ σ² for any real M, symmetric or not. The single test
        σ/normK ≤ KernelTol therefore bounds both the residual norm ‖Mφ−ρφ‖₂ and |ρ| of the pair
        (ρ,φ) by KernelTol·normK, the two conditions with which Wouters (2019) Alg. 3.3 l.20-21
        (p. 43) accepts a Ritz pair (residual estimate γ ≤ ε_eig1 and |L_Hjj| ≤ ε_eig2, two absolute
        tolerances), here with ε_eig1 = ε_eig2 = KernelTol·normK; dim is the number of accepted
        pairs there (Alg. 7.2 l.5-6, p. 231). The converse is not claimed. `residuals` is ascending,
        so counting leading columns counts exactly the columns that pass. The warning above: for a
        unit eigenvector x of a square M with eigenvalue λ, ‖Mx‖ = |λ|, so σ_min(M) ≤ |λ|, while
        σ_i ≥ σ_min(M) for every unit φ_i. Assume λ(L) is a simple eigenvalue of K(U(L),L),
        differentiable in L, with λ(L*) = 0; a first-order Taylor step gives
        |λ(L)| = |∂λ/∂L|·|L−L*| + O(|L−L*|²), hence σ_min ≲ |∂λ/∂L|·|L−L*|, with equality to first
        order for symmetric K (σ_min = min|λ|). A KernelTol·normK below that value rejects the true
        kernel vector; for non-symmetric K the expression is an upper bound on σ_min only.
        Home-made engineering constant: KernelTol = 1e-6, no calibration or measurement of the
        default is recorded; the location-error bound above is the stated requirement.
    */
    typename status::type computeKernel(const gsSparseMatrix<T> & K, bool transpose, kernelResult & result) const;

    /**
        @brief Assembles K = jac(U,L), computes its (left and) right kernel, decides or assumes
        F_µ ∈ R(F_ψ) (see Theory below), classifies the point and, when the classification calls
        for it, solves for v^(0).

        ### Theory: deciding F_µ ∈ R(F_ψ) (the hybrid rule)

        **Curve argument** (our own one-line derivation). Let c(s) = (U(s),L(s)) be a solution
        curve through the point, R(c(s)) = 0. Differentiating: \f$F_\psi \dot U + F_\mu \dot L = 0\f$.
        - If \f$\dot L \neq 0\f$, then \f$F_\mu = -F_\psi(\dot U/\dot L) \in R(F_\psi)\f$ EXACTLY --
          a theorem about the curve, independent of how small ‖F_µ‖ is. A structurally zero F_µ
          whose computed value is round-off is classified correctly by this rule alone.
        - If \f$\dot L = 0\f$, then \f$\dot U \in N(F_\psi)\f$, which says nothing about F_µ: the
          tangent is INCONCLUSIVE. Both a fold (or the two-cylinder point, Wouters (2019) §2.3, F_µ ∉ R,
          reached along an ellipse) and a pitchfork/D4 double point reached along a
          symmetry-broken arm (e.g. the axis arm µ ∝ x², F_µ ∈ R) arrive with L̇ = 0, so the
          fallback below decides on F_µ itself, not on the tangent.

        That F_µ ∈ R(F_ψ), i.e. ψᵀF_µ = 0 for the left null vector ψ, marks a bifurcation and
        F_µ ∉ R a limit point is Keller (1977), test (6.6), p. 378; Jepson & Spence (1985), p. 349;
        Decker & Keller (1980), (2.9), p. 419.

        **No tangent** (4-argument overload): pde2path's `swibra`/`qswibra` ASSUME F_µ ∈ R without
        a tangent; this overload does the same. Consequence: @warning the 4-argument overload
        NEVER returns TurningPoint or DoubleKernelMultiplicityOne (no fallback is available to
        find F_µ ∉ R without a tangent) -- a fold analysed without a tangent is reported as Simple.

        **Fallback** (6-argument overload, only when the tangent is inconclusive):
        - Home-made engineering constant: ZeroForceTol, the NoiseFloor rule.
          ‖F_µ‖₂ ≤ ZeroForceTol·normK·max(‖U‖₂,1) counts F_µ as round-off, i.e. 0,
          which lies in every range (the trivial-branch case, F_µ ≡ 0 structurally). normK·‖U‖ has
          the units of a force; the max(‖U‖₂,1) mix is meaningful only when U is O(1)-scaled -- for
          ‖U‖ < 1 (in particular the trivial branch U = 0) the floor falls back to
          ZeroForceTol·normK, the units of K. F_µ is a sum of element contributions each up to about
          ‖K‖·‖U‖ in magnitude, so its round-off is about c·eps·‖K‖·‖U‖ with c the number of summed
          contributions per entry (c ≲ 100 for FEM) and eps the machine epsilon; the default
          ZeroForceTol = 1e-12 ≈ 4500·eps leaves a margin of ~50× over that round-off.
          Arithmetic: eps = 2.22e-16 for double, 1e-12/eps ≈ 4.5e3, and 4.5e3/100 ≈ 45. The
          round-off model is an estimate, not a cited bound, and no measurement of the round-off
          level of F_µ is recorded; no calibration of the default is recorded.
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

        Home-made engineering constant: LoadShareTol = 1e-2, the same default as gsALMBase's
        BranchTangentTol. It decides how coarse a secant may be and still reach the fallback
        (κΔs ≲ 2e-2, above). No calibration of the value is recorded.

        Home-made (derived below): share ≈ κΔs/2. Let c(s) = (U(s),L(s)) be parametrised by
        Euclidean arclength in the (U,L) norm of the share, with the fold at s = 0, L′(0) = 0 and
        κ = L″(0) ≠ 0, and take the incoming secant from c(−Δs) to c(0). Taylor expansion gives
        L(0) − L(−Δs) = −κΔs²/2 + O(Δs³), and the chord has length ‖c(0) − c(−Δs)‖ = Δs + O(Δs³).
        Hence share = |ΔL|/chord = |κ|Δs/2 + O(Δs²), which is the quotient |L̇|/sqrt(‖U̇‖₂²+L̇²)
        that analyse() evaluates for the secant.

        ### Decision table (first match wins; `rule` records which one fired)

        | rule | condition | FmuInRange | rangeVerified |
        |---|---|---|---|
        | NotApplicable | d = right.dim == 0 and the call succeeds (K non-singular, R(K) = ℝⁿ) | true (trivially) | unchanged (still whether a tangent was given) |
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
        -# `left = selfAdjoint ? right : computeKernel(K,true,·)`; `leftIsRight = selfAdjoint`
           (Wouters (2019) Alg. 7.2 l.7-15; p. 206: φ̆_i = φ_i may be chosen when F_ψ is
           self-adjoint).
        -# `Fmu = F_µ(U,L)`.
        -# Diagnostics with \f$\check\Phi\f$ = `left.basis`: `rangeResidual = max_j
           |⟨φ̆_j,F_µ⟩|/‖F_µ‖`, `rangeResidualNorm = ‖Φ̆^T F_µ‖/‖F_µ‖` (both 0 when ‖F_µ‖ == 0 or
           d == 0), `rangeResidualAbs = ‖Φ̆^T F_µ‖` (0 when d == 0 or `left.basis` has no columns;
           does not need ‖F_µ‖ > 0). @warning max_j depends on the arbitrary rotation inside a
           degenerate kernel, by up to sqrt(d) -- that is why the rotation-invariant
           `rangeResidualNorm` is also reported. On the tangent path, a non-finite noise floor
           ZeroForceTol·normK·max(‖U‖₂,1) (e.g. ‖U‖₂ overflowed) is InvalidInput, before the rule is
           chosen. The hybrid rule above decides `rule` and `FmuInRange`; `rangeVerified` is set to
           whether a tangent was given at all.

           Home-made (derived below): `rangeResidualNorm` and `rangeResidualAbs` as rotation-
           invariant companions of `rangeResidual`. Φ̆ = `left.basis` is n×d with orthonormal
           columns spanning N(Kᵀ) = R(K)^⊥; the computed kernel is only approximate (residual
           σ_i ≤ KernelTol·normK), so every equality below holds up to that error. For any
           orthogonal d×d matrix Q, ‖(Φ̆Q)ᵀF_µ‖₂ = ‖QᵀΦ̆ᵀF_µ‖₂ = ‖Φ̆ᵀF_µ‖₂, so these two do not
           depend on the basis chosen inside the kernel, whereas the maximum over the components
           does. With x = Φ̆ᵀF_µ, ‖x‖_∞ ≤ ‖x‖₂ ≤ sqrt(d)‖x‖_∞, so rangeResidual ≤ rangeResidualNorm
           ≤ sqrt(d)·rangeResidual: the "by up to sqrt(d)" above. Φ̆Φ̆ᵀ is the orthogonal projector
           onto R(K)^⊥, so `rangeResidualAbs` = ‖Φ̆Φ̆ᵀF_µ‖₂ is the distance from F_µ to R(F_ψ), and
           `rangeResidualNorm` = that distance/‖F_µ‖ is the sine of the angle between F_µ and
           R(F_ψ). The code evaluates `proj.norm()` and `proj.norm()/‖F_µ‖` with
           proj = Φ̆ᵀF_µ.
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

           Home-made (derived below): the cross-check. Assume (U̇,L̇) is the exact tangent with
           L̇ ≠ 0, F_µ ∈ R(F_ψ) (so the multiplier c = 0), and that Φ = `right.basis` spans N(F_ψ)
           exactly with ΦᵀΦ = I. Dividing the curve relation F_ψU̇ + F_µL̇ = 0 by L̇ gives
           F_ψ(U̇/L̇) = −F_µ; subtracting F_ψv^(0) = −F_µ gives U̇/L̇ − v^(0) ∈ N(F_ψ) = span Φ. The
           matrix I − ΦΦᵀ annihilates span Φ and leaves v^(0) unchanged, because Φᵀv^(0) = 0 (the
           constraint row of the bordered system), so (I − ΦΦᵀ)(U̇/L̇) = v^(0): `v0FromTangent`
           equals v^(0) and `v0TangentRelDiff` is 0 in exact arithmetic. A non-zero value measures
           the tangent error, amplified by 1/|L̇|, plus the kernel and solve errors; because of the
           max() in the denominator it lies in [0,2]. The projection uses the RIGHT basis, the same
           Φ as the constraint row of gsALMBorderedSolver::compute().
           @warning an incoming SECANT is O(Δs) off the true tangent, and a small |L̇| amplifies
           that error -- this is a diagnostic, not the source of v^(0).
        -# A non-finite `rangeResidual`, `rangeResidualNorm`, `rangeResidualAbs`, ‖F_µ‖ or
           `v0TangentRelDiff` from otherwise-finite inputs is InvalidInput.
        -# Only on Success (after every check above): when right.dim == 0, rule = NotApplicable and
           FmuInRange = true override the hybrid rule (K is non-singular, so R(K) = ℝⁿ trivially).
           A call that fails at d = 0 keeps the rule the hybrid rule chose.
    */
    typename status::type analyse(const gsVector<T> & U, const T L, bool selfAdjoint, analysis & result) const;
    /// @copydoc analyse(const gsVector<T>&,const T,bool,analysis&)const
    /// The incoming tangent (tangentU0,tangentL0) drives the range decision (Tangent rule when
    /// conclusive, the NoiseFloor/Ratio fallback otherwise -- see above) and is cross-checked
    /// against v^(0) when both are computed.
    typename status::type analyse(const gsVector<T> & U, const T L, bool selfAdjoint,
                                  const gsVector<T> & tangentU0, const T tangentL0, analysis & result) const;

    /**
        @brief At a double branch point (analyse() type == Double, v⁽⁰⁾ computed), computes and
        REPORTS the degree-2/3 reduced-system coefficients -- NO decision or threshold is applied
        here; the caller decides what to do with the numbers.

        ### Source and recipe
        Wouters (2019) §7.6.1 (7.52)-(7.61), the explicit k = 3 closed form, with four differences
        from the printed thesis:
        - the stop rule (Lemma 7.11 relations hold iff non-isolated solutions exist, see Honesty
          note 3);
        - the loop range i = 0,1,2 of the degree-2 coefficients a_i^(2,j) (Wouters (2019) Alg. 7.6
          Step 3, p. 215; the printed Alg. 7.7 l.15, p. 237, loops i = 1,2,3, a misprint);
        - a₂ in the i = 2 relation, where the thesis prints a₀ (Alg. 7.7 l.21, p. 237; the general
          loop at l.52 is correct);
        - v⁽⁰⁾ and v_i are taken in im F_ψ^*: the thesis prints R(F_ψ^*) for v⁽⁰⁾ at (7.19), p. 213,
          im F_ψ^* for v⁽⁰⁾ on p. 226 and for v_i on p. 228, but R(F_ψ) for v_i in Alg. 7.6
          Step 1 of the iteration, p. 216.

        The recipe:
        - Degree 2 (Alg. 7.7 l.6-11, (7.54)): y_i⁽²⁾ = ½F_ψψ[φ2,φ2], F_ψψ[φ1,φ2], ½F_ψψ[φ1,φ1];
          t_a = F_ψψ[φa,v⁽⁰⁾]+F_ψµφa (a=1,2); t0 = ½F_ψψ[v⁽⁰⁾,v⁽⁰⁾]+F_ψµv⁽⁰⁾+½F_µµ.
        - The (7.20) rotation, ALWAYS performed: with g_j = ⟨ψ̆_j,t1⟩, ‖g‖ > 0 ⇒
          φ̆1 = (g1ψ̆1+g2ψ̆2)/‖g‖, φ̆2 = (−g2ψ̆1+g1ψ̆2)/‖g‖ (a proper rotation, so ⟨φ̆2,t1⟩ = 0 exactly
          and b⁽¹⁾ = ‖g‖ > 0); ‖g‖ = 0 ⇒ φ̆ = ψ̆, `rotationDefined = false`. Self-adjointness does
          NOT make this unnecessary: skipping it drops β·α1⟨φ̆2,t1⟩ and makes κ wrong.
          Home-made (derived below): the explicit formula; the thesis states only the condition
          ((7.20), p. 214; p. 227). The matrix R = ‖g‖⁻¹[[g1,g2],[−g2,g1]] has RRᵀ = I and det R = 1,
          so φ̆ = (φ̆1,φ̆2) is an orthonormal basis of the span of the orthonormal ψ̆
          (`kernelResult::basis`). ⟨φ̆2,t1⟩ = (−g2g1+g1g2)/‖g‖ = 0: t1 has no φ̆2 component, the
          condition of p. 227. ⟨φ̆1,t1⟩ = (g1²+g2²)/‖g‖ = ‖g‖ > 0: the q1 ≠ 0 of (7.20), and
          b⁽¹⁾ = ‖g‖. The q3 ≠ 0 of (7.20), i.e. b⁽²⁾ ≠ 0, is not produced by the construction; it is
          assumption (7.16), guarded by `cubicComputed`. ‖g‖ = 0 means ⟨ψ̆_j,t1⟩ = 0 for both j, so
          t1 ∈ R(F_ψ) (R(K)^⊥ = N(Kᵀ)), which violates (7.15) for j = 1: the code keeps ψ̆ and
          reports b⁽¹⁾ = 0. The dropped term β·α1⟨φ̆2,t1⟩ is the term of (7.55), p. 226, that (7.56)
          omits.
        - b⁽¹⁾ = ⟨φ̆1,t1⟩, b⁽²⁾ = ⟨φ̆2,t2⟩, b⁽³⁾ = ⟨φ̆1,t2⟩, a_i^(2,j) = ⟨φ̆_j,y_i⁽²⁾⟩ for i = 0,1,2
          (Wouters (2019) Alg. 7.6 Step 3, p. 215; the printed Alg. 7.7 l.15 loops
          i = 1,2,3, a misprint).
        - κ, z, q (Alg. 7.7 l.29-36, second equation of (7.56)), ONLY when b⁽²⁾ ≠ 0 exactly and the
          results are finite: κ0 = −a0^(2,2)/b⁽²⁾, κ1 = −a1^(2,2)/b⁽²⁾; z0 = y0+κ0t2+κ0²t0,
          z1 = y1+κ0t1+κ1t2+2κ0κ1t0, z2 = y2+κ1t1+κ1²t0; q0 = κ0v⁽⁰⁾+φ2, q1 = κ1v⁽⁰⁾+φ1. Otherwise,
          and also when any degree-3 quantity overflows (see Behaviour), `cubicComputed = false`
          and only the degree-2 block is reported.
        - Three extra back-solves `bordered->solve(-z_i,v_i,c_i)`, reusing the ONE factorisation
          from `point`: F_ψ v_i = −z_i−Φ̆c_i, ⟨φ_j,v_i⟩ = 0 (7.49). `c_i` is stored as
          `v2Multiplier` (unrotated left basis). A non-finite back-solve (an overflow; the
          factorisation itself already succeeded in analyse()) drops the degree-3 block, see
          Behaviour.
          Home-made (derived below): the thesis solves F_ψv = −z, v ∈ im F_ψ^*, by deflated GMRES
          (Wouters (2019) Alg. 7.6 iteration Step 1, p. 216); here one direct factorisation is
          reused for every right-hand side. The bordered solve gives Kv + ψ̆c = −z and Φᵀv = 0, with
          ψ̆ the unrotated left basis (code: `_analyse`, `bordered->compute(K, left.basis,
          right.basis)`). Φᵀv = 0 is (7.49) and places v in N(F_ψ)^⊥ = im F_ψ^*, the space the thesis
          asks for. Multiplying the first row by ψ̆ᵀ, with ψ̆ᵀK = 0 (ψ̆ spans N(Kᵀ)) and ψ̆ᵀψ̆ = I, gives
          c = −ψ̆ᵀz and Kv = −z + ψ̆ψ̆ᵀz = −(I−ψ̆ψ̆ᵀ)z. So v solves F_ψv = −z exactly when c = 0, i.e.
          when z ∈ R(F_ψ); otherwise it solves the equation with z replaced by its projection onto
          R(F_ψ), and c reports the removed part. Assumes that ψ̆ spans N(F_ψᵀ) exactly.
        - Degree 3, with Q0=(q0;κ0), Q1=(q1;κ1), V_i=(v_i;0), F_ΨΨ[(q;κ),(v;0)] =
          F_ψψ[q,v]+κF_ψµv: y0⁽³⁾=F_ΨΨ[Q0,V0]+⅙D³[Q0,Q0,Q0], y1⁽³⁾=F_ΨΨ[Q0,V1]+F_ΨΨ[Q1,V0]
          +½D³[Q0,Q0,Q1], y2⁽³⁾=F_ΨΨ[Q0,V2]+F_ΨΨ[Q1,V1]+½D³[Q0,Q1,Q1], y3⁽³⁾=F_ΨΨ[Q1,V2]
          +⅙D³[Q1,Q1,Q1] (re-checked against (7.51) at k=3). F_ΨΨ[Q,V] = Fpsipsi(U,L,q,v) +
          κ·FpsiMu(U,L,v), with the FpsiMu call SKIPPED (not multiplied by 0) when κ == 0 exactly.
          The D³ terms use D3FMixed with the repeated argument in the two differenced slots:
          ⅙D³[Q0,Q0,Q0]=⅙D3FMixed(Q0,Q0,Q0), ½D³[Q0,Q0,Q1]=½D3FMixed(Q0,Q0,Q1),
          ½D³[Q0,Q1,Q1]=½D3FMixed(Q1,Q1,Q0), ⅙D³[Q1,Q1,Q1]=⅙D3FMixed(Q1,Q1,Q1). The two
          Koiter-type parts are kept separately as `y3FF` (the F_ΨΨ sum) and `y3D3` (the D³ term),
          y⁽³⁾ = y3FF+y3D3; a_i^(3,j) = ⟨φ̆_j,y_i⁽³⁾⟩, similarly a3FF, a3D3. At D4, κ = 0 ⇒ Q = (φ;0)
          and only ψ-directions are differenced.

        ### Honesty notes (true statements about what this computes, not decisions)
        1. The degree-3 construction assumes the k = 2 relations hold: κ comes from the second
           equation of (7.56) alone. When they do not hold (e.g. a D3-type point), the degree-3
           numbers are well defined but have NO theoretical meaning; `v2Multiplier` ≠ 0 shows it.
        2. The degree-3 system (7.63) reuses B = [[b⁽¹⁾,b⁽³⁾],[0,b⁽²⁾]] and drops the 2κ⟨φ̆_j,t0⟩
           terms of (7.62). It therefore assumes (7.17); `t0Effect` measures what is dropped.
        3. **Stop rule**: the Lemma 7.11 relations hold **iff non-isolated solutions exist**
           (Wouters (2019) Lemma 7.11, pp. 224-225, and p. 227) ⇒ **continue** to the next degree.
           The thesis's main text Step 4/5a (p. 215; likewise Alg. 7.7 l.19-23, 50-55, with
           d = min) says stop there; that step is inconsistent with the thesis's own Lemma 7.11 and
           pp. 227-228. This method applies NO rule; it only reports
           `rel2`/`rel3`/`maxRel2Scaled`/`maxRel3Scaled` and `thesisMin2/3`.

        ### Cross-check identities (hold to rounding)
        Home-made (derived below):
        - c_i = −ψ̆ᵀz_i, so ‖c_i‖₂ = ‖(⟨φ̆1,z_i⟩,⟨φ̆2,z_i⟩)‖₂.
        - With τ_j := ⟨φ̆_j,t0⟩: ⟨φ̆_j,z0⟩ = a0^(2,j)+κ0⟨φ̆_j,t2⟩+κ0²τ_j; ⟨φ̆_j,z1⟩ =
          a1^(2,j)+κ0⟨φ̆_j,t1⟩+κ1⟨φ̆_j,t2⟩+2κ0κ1τ_j; ⟨φ̆_j,z2⟩ = a2^(2,j)+κ1⟨φ̆_j,t1⟩+κ1²τ_j.
          ONLY when τ ≈ 0 (i.e. only when (7.17) holds) do these reduce, in the rotated frame
          (⟨φ̆2,t1⟩ = 0), to ⟨φ̆2,z0⟩ ≈ 0, ⟨φ̆2,z1⟩ ≈ 0 (by construction of κ), ⟨φ̆1,z0⟩ ≈ −rel0⁽²⁾/b⁽²⁾,
          ⟨φ̆1,z1⟩ ≈ −rel1⁽²⁾/b⁽²⁾, ⟨φ̆1,z2⟩ ≈ −(rel2⁽²⁾−b⁽³⁾a2^(2,2))/b⁽²⁾, ⟨φ̆2,z2⟩ ≈ a2^(2,2) =
          rel3⁽²⁾/b⁽¹⁾ -- so, under (7.17), the k = 2 relations hold ⇔ z⁽²⁾ ∈ R(F_ψ) ⇔
          v2Multiplier ≈ 0. A test of "exactly 0" is wrong whenever κ ≠ 0, because τ is FD-computed.
        Assumptions: b⁽¹⁾ ≠ 0 and b⁽²⁾ ≠ 0 ((7.15), (7.16); b⁽²⁾ ≠ 0 is what `cubicComputed` guards);
        the left basis spans N(F_ψᵀ) exactly; c_i = −ψ̆ᵀz_i (the back-solve derivation above). Then
        φ̆ᵀz_i = 0 for all i ⇔ all rel_i⁽²⁾ = 0, and ‖c_i‖ = ‖ψ̆ᵀz_i‖ = ‖φ̆ᵀz_i‖ because φ̆ is ψ̆ rotated.

        ### µ* (see coefficients::muStar for the full derivation)
        \f$\mu^* = p_2^2/(p_3\|B\|_2)\f$ is the m = 2 analogue of m = 1's near-cancellation measure
        a2²/(a3b). On A2(α)+βBα+A3(α) = 0 with α = ρê(θ), the component perpendicular to Bê is
        β-free, ρ²det[Bê,A2(ê)]+ρ³det[Bê,A3(ê)] = 0, so the quadratic selects directions while
        ρ ≲ p2/p3; µ* is the load-parameter distance β ~ ρ·p2/‖B‖₂ reached at that crossover, and
        it carries the units of µ. Invariant under φ → sφ, φ̆ → s̆φ̆, orthogonal changes of either
        kernel basis, F → cF and U → γU; µ* ∝ η under µ → ηµ; under mesh refinement it changes
        only through discretisation error.

        ### Behaviour
        -# `result = diagnostics()`; run the matching `analyse` overload once via the shared
           private `_diagnose` (the same tangent-pointer pattern as `_analyse`). A non-Success
           `analyse` returns that status, with `outcome` set accordingly.
        -# If the analysis succeeded but `point.type != Double` or `!point.v0Computed`: return
           Success with `computed = false` (`point` is still filled).
        -# Otherwise compute `fine` by the private coefficient routine on `*this` (options as
           configured), and `coarse` by the SAME routine on a local COPY of `*this` whose
           `FDStep`/`FDStep3` options are multiplied by 4. The kernel, v⁽⁰⁾ and the factorisation
           come from `point` in BOTH -- only the FD-dependent quantities are recomputed. `computed`
           is set to true only after BOTH succeed.
        -# A non-finite DEGREE-2 number from finite inputs is InvalidInput. A non-finite DEGREE-3
           intermediate or result is not a failure: that step set drops its degree-3 block
           (`cubicComputed = false`, the degree-3 fields empty/0, the degree-2 block kept) and
           returns Success. An InvalidInput from a degree-3 kit call and a non-finite back-solve
           count as such an overflow (a non-finite callback Jacobian at a degree-3 FD point is
           included: it cannot be told apart from an overflow there). `muStar`/`muStarDefined`
           never store infinity. A jac/forcing
           callback that fails anywhere returns AssemblyFailed. On any failure, `outcome` equals
           the returned value.

        Cost per step set: 46 Jacobian assemblies when κ = 0 (y⁽²⁾: 6, t1/t2: 8, t0: 4 [Fpsipsi 2
        + FpsiMu 2] plus Fmumu's 2 forcing calls, the six F_ΨΨ terms: 12, D³: 16), up to 58 when
        κ ≠ 0 (the six F_ΨΨ terms become 24, i.e. +12, from FpsiMu's 2 assemblies per term), plus
        D3FMixed's forcing calls (up to 16) when its cL ≠ 0; twice that in total (fine + coarse),
        plus one `analyse()`.
    */
    typename status::type diagnose(const gsVector<T> & U, const T L, bool selfAdjoint, diagnostics & result) const;
    /// @copydoc diagnose(const gsVector<T>&,const T,bool,diagnostics&)const
    /// The incoming tangent drives analyse()'s range decision, as in the 6-argument analyse().
    typename status::type diagnose(const gsVector<T> & U, const T L, bool selfAdjoint,
                                   const gsVector<T> & tangentU0, const T tangentL0, diagnostics & result) const;

    /// \f$F_\mu(U,L) = -\mathrm{forcing}(U,L)\f$ (or \f$-\mathrm{Force}\f$ on the constant path).
    /// 1 forcing call (0 on the constant path). Non-finite U or L ⇒ InvalidInput before any
    /// callback; the result itself follows \a _forcingNeg: a non-finite/failing forcing callback
    /// ⇒ AssemblyFailed, a non-finite constant \a Force ⇒ InvalidInput.
    ///
    /// Home-made convention: the sign of F_µ. The module's arc-length residual is
    /// R(U,Λ) = F_int(U) − Λ·F_ext (ALResidual_t) and its forcing is f(U,Λ) = −∂R/∂Λ (ALForce_t,
    /// gsStructuralAnalysisTypes.h). With F(ψ,µ) := R(U,Λ), F_µ = ∂R/∂Λ = −f. Together with
    /// K = jac = ∂R/∂U, the pair (F_ψ,F_µ) = (jac,−forcing) are the partial derivatives of one
    /// residual, provided the jac and forcing callbacks differentiate the same R.
    typename status::type Fmu    (const gsVector<T> & U, const T L, gsVector<T> & result) const;
    /// \f$F_{\mu\mu} = [F_\mu(U,L+\varepsilon)-F_\mu(U,L-\varepsilon)]/(2\varepsilon)\f$, central
    /// difference, error \f$O(\varepsilon^2)\f$, step \f$\varepsilon=\mathtt{FDStep}\cdot s_L\f$
    /// (\f$s_L=\max(|L|,\mathtt{FDScaleFloor})\f$, the state-scaled step, see \a FDScaleFloor),
    /// 2 forcing calls. EXACTLY zero with no callback on the constant-Force path (F_µ is then
    /// independent of L by construction).
    ///
    /// Home-made (derived below): a first difference of F_µ with the cube-root step, where
    /// Wouters (2019) (5.8), p. 111, takes a 3-point second difference of F with the fourth-root
    /// step; both approximate the same F_µµ = ∂_L F_µ = F_pp. The forcing callback evaluates F_µ
    /// directly, so the central difference (5.4), p. 110, applied to F_µ instead of F reads
    /// \f$[F_\mu(U,L+\varepsilon)-F_\mu(U,L-\varepsilon)]/(2\varepsilon) = F_{\mu\mu} +
    /// (\varepsilon^2/6)\,\partial_L^3F_\mu + O(\varepsilon^4)\f$. Per entry this is Allgower & Georg,
    /// Introduction to Numerical Continuation Methods, (10.3.24), p. 110, with
    /// ψ(ε) := F_µ(U,L+ε)_i, so their balance (10.3.25)-(10.3.27) gives ε ∼ eps^(1/3): the FDStep
    /// rule, scaled by s_L. Assumption: the forcing callback returns ∂R/∂L to round-off; if it is
    /// itself a finite difference, this error analysis does not hold.
    /// Non-finite U or L ⇒ InvalidInput before any callback; likewise a non-finite/non-positive
    /// \a FDScaleFloor or a non-finite \f$s_L\f$. On the constant path, a non-finite \a Force ⇒
    /// InvalidInput. On the callback path, a non-finite/failing forcing callback ⇒ AssemblyFailed
    /// (via \a _forcingNeg); a non-finite finite-difference result ⇒ InvalidInput.
    typename status::type Fmumu  (const gsVector<T> & U, const T L, gsVector<T> & result) const;
    /// \f$F_{\psi\mu}a = [\mathrm{jac}(U,L+\varepsilon)-\mathrm{jac}(U,L-\varepsilon)]a/(2\varepsilon)\f$,
    /// central difference, error \f$O(\varepsilon^2)\f$, step
    /// \f$\varepsilon=\mathtt{FDStep}\cdot s_L\f$ (state-scaled, see \a FDScaleFloor), 2 Jacobian
    /// assemblies. `a == 0` returns zeros with no callback.
    /// pde2path `libs/mbif/getfg.m` approximates the same F_ψµ by a different central
    /// difference: it perturbs U along φ_j and differences F_µ (getfg.m:7-11,
    /// `Glamd=0.5*deli*(Glamp-Glamm)`), which equals F_ψµφ_j only through the symmetry of
    /// mixed second derivatives; its step del is fixed, default 1e-6 (cswibra.m:50). Its
    /// `Gud*chi` half is the counterpart of Fpsipsi, not of FpsiMu.
    /// Wouters (2019) (5.7) uses a 4-point mixed difference of F.
    /// @warning a Jacobian callback that ignores L (the default gsALMBase::_assembleBranchJacobian)
    /// returns exactly 0 here.
    /// Non-finite U, L or \a a ⇒ InvalidInput before any callback (before the `a == 0`
    /// short-circuit, since a NaN a would otherwise fail that check silently and fall through);
    /// likewise a non-finite/non-positive \a FDScaleFloor or a non-finite \f$s_L\f$; non-finite
    /// result ⇒ InvalidInput.
    typename status::type FpsiMu (const gsVector<T> & U, const T L, const gsVector<T> & a, gsVector<T> & result) const;
    /// \f$F_{\psi\psi}[a,b] = [\mathrm{jac}(U+ha,L)-\mathrm{jac}(U-ha,L)]b/(2h)\f$ with
    /// \f$h=(\mathtt{FDStep}\cdot s_U)/\|a\|_2\f$ (\f$s_U=\max(\|U\|_2,\mathtt{FDScaleFloor})\f$,
    /// state-scaled, see \a FDScaleFloor), so the perturbation always has norm
    /// \f$\mathtt{FDStep}\cdot s_U\f$ (as LOCA's epsVector, which also divides by ‖a‖): the result is
    /// homogeneous in \a a, bitwise so under power-of-two scaling.
    /// The central difference of Wouters (2019) (5.2), applied to the Jacobian instead of F (the
    /// same operator). Error \f$O(\varepsilon^2)\f$ truncation plus
    /// \f$O(\mathrm{eps}/\varepsilon)\f$ roundoff, 2 Jacobian assemblies. `a == 0` returns zeros
    /// with no callback.
    /// Non-finite U, L, \a a or \a b ⇒ InvalidInput before any callback and before the `a == 0`
    /// short-circuit; likewise a non-finite/non-positive \a FDScaleFloor or a non-finite
    /// \f$s_U\f$; non-finite result ⇒ InvalidInput.
    typename status::type Fpsipsi(const gsVector<T> & U, const T L, const gsVector<T> & a, const gsVector<T> & b,
                                  gsVector<T> & result) const;
    /// \f$D^3F[a,b,c] = [\mathrm{jac}(U+ha+hb)-\mathrm{jac}(U+ha-hb)-\mathrm{jac}(U-ha+hb)+\mathrm{jac}(U-ha-hb)]c/(4h^2)\f$,
    /// all at \a L, the 4-point polarised form (jac(U) cancels), always used -- a == b is NOT
    /// special-cased at runtime: on the diagonal this reduces to a second difference of step 2h,
    /// but a runtime switch would silently change the error constant.
    /// Same formula as pde2path `libs/mbif/getcjkl.m` (del = 1e-6); Wouters (2019) (5.6) is the
    /// same form for F_xx.
    /// \f$h=(\mathtt{FDStep3}\cdot s_U)/\max(\|a\|,\|b\|)\f$ (state-scaled, see \a FDScaleFloor);
    /// error \f$O(h^2)\f$ truncation plus \f$O(\mathrm{eps}/h^2)\f$ roundoff, 4 Jacobian
    /// assemblies. `a == 0` or `b == 0` returns zeros with no callback.
    /// @note this is the ψ-only third derivative, sufficient at k = 3 when κ^(1) = 0
    /// (see diagnose(): at κ = 0, Q = (φ;0)); for the λ-direction components of \f$D^3_\Psi F\f$, see
    /// \a D3FMixed.
    /// Non-finite U, L, \a a, \a b or \a c ⇒ InvalidInput before any callback and before the
    /// `a == 0`/`b == 0` short-circuit; likewise a non-finite/non-positive \a FDScaleFloor or a
    /// non-finite \f$s_U\f$; non-finite result ⇒ InvalidInput.
    typename status::type D3F    (const gsVector<T> & U, const T L, const gsVector<T> & a, const gsVector<T> & b,
                                  const gsVector<T> & c, gsVector<T> & result) const;
    /**
        @brief The λ-direction third derivative: \f$D^3_\Psi F[(a;a_L),(b;b_L),(c;c_L)] =
        \partial_A\partial_B G\f$ at \f$(U,L)\f$, where \f$G(U,L)=\mathrm{jac}(U,L)\cdot c +
        c_L\cdot F_\mu(U,L)\f$ and \f$F_\mu=-\mathrm{forcing}\f$ -- the companion of \a D3F that
        also differences the λ-direction, needed at degree 3 whenever \f$\kappa^{(1)}\neq 0\f$.

        Home-made (derived below): the extension of the 4-point second difference F_XX of
        Wouters (2019), p. 111 (F_X(v,q) = F_x v + qF_p, "other derivatives are defined
        analogously"), to a third derivative in the combined (ψ,µ) direction. The thesis defines
        only the second-order F_XX, and pde2path's cubic (`libs/mbif/getdijkl.m`, `cbe.m`) covers
        only the ψ-direction. The Taylor steps follow the error statement below.

        The first two arguments \f$A=(a;a_L)\f$, \f$B=(b;b_L)\f$ are differenced by the 4-point
        polarised form, exactly as \a D3F: \f$[G(X+tA+tB)-G(X+tA-tB)-G(X-tA+tB)+G(X-tA-tB)]/(4t^2)\f$
        with \f$X=(U,L)\f$ -- ψ-points \f$U+ta+tb\f$ etc. (same expression order as \a D3F),
        λ-points \f$L+ta_L+tb_L\f$ etc. The THIRD argument \f$C=(c;c_L)\f$ is contracted EXACTLY
        (it defines \a G, not differenced).

        Step: \f$\nu(A)=\max(\|a\|_2,|a_L|\,s_U/s_L)\f$,
        \f$t=(\mathtt{FDStep3}\cdot s_U)/\max(\nu(A),\nu(B))\f$, so \f$\|ta\|\le\mathtt{FDStep3}\cdot
        s_U\f$ and \f$|ta_L|\le\mathtt{FDStep3}\cdot s_L\f$. With \f$a_L=b_L=c_L=0\f$ this is
        BIT-IDENTICAL to \a D3F: same \a t expression (since \f$\nu(A)=\|a\|\f$), \f$L+t\cdot0+t\cdot0=L\f$
        exactly, and no forcing call is made.

        Includes the \f$F_{\psi\psi\psi}\f$, \f$F_{\psi\psi\mu}\f$, \f$F_{\psi\mu\mu}\f$ and
        \f$F_{\mu\mu\mu}\f$ contributions; the L-dependence enters through both \a jac and
        \a forcing. Error: truncation \f$(t^2/6)(D^4G[A,A,A,B]+D^4G[A,B,B,B])=O(t^2)\f$, plus
        roundoff \f$O(\mathrm{eps}\|G\|/t^2)\f$, hence the \f$\mathrm{eps}^{1/4}\f$ step (as
        \a D3F). Cost: 4 Jacobian assemblies, plus 4 forcing calls when \f$c_L\neq0\f$.
        \f$(a;a_L)=0\f$ or \f$(b;b_L)=0\f$ returns zeros with no callback.

        Derivation. Assume G is six times continuously differentiable near \f$X\f$, so the
        remainders below hold. G(X) = jac(X)c + c_L F_µ(X) = F_X(X)(c,c_L) is linear in
        \f$C=(c;c_L)\f$, so \f$D^2G[A,B] = D^3_\Psi F[A,B,C]\f$ with C contracted exactly. With
        \f$u=A+B\f$ and \f$w=A-B\f$ the numerator is
        \f$[G(X+tu)+G(X-tu)] - [G(X+tw)+G(X-tw)]\f$, and each bracket is even in t:
        \f$2G + t^2D^2G[\cdot,\cdot] + (t^4/12)D^4G[\cdot,\cdot,\cdot,\cdot] + O(t^6)\f$. Since
        \f$D^2G[u,u]-D^2G[w,w] = 4D^2G[A,B]\f$ and
        \f$D^4G[u^4]-D^4G[w^4] = 8(D^4G[A,A,A,B]+D^4G[A,B,B,B])\f$, division by \f$4t^2\f$ gives
        \f$D^2G[A,B] + (t^2/6)(D^4G[A,A,A,B]+D^4G[A,B,B,B]) + O(t^4)\f$, the error stated above.
        The four evaluations of G carry round-off of about eps‖G‖ each, so the round-off of the
        quotient is about eps‖G‖/t² against a truncation error proportional to t²; balancing them
        gives t ∼ eps^(1/4), the FDStep3 rule (see defaultOptions()). Step normalisation: because
        ν(A) ≥ |a_L|s_U/s_L, \f$t|a_L| = \mathtt{FDStep3}\,s_U|a_L|/\max(\nu(A),\nu(B)) \le
        \mathtt{FDStep3}\,s_L\f$, and likewise \f$\|ta\|\le\mathtt{FDStep3}\,s_U\f$; this is the
        bound on \f$\|ta\|\f$ and \f$|ta_L|\f$ stated above.

        Validation mirrors \a D3F, plus finiteness of \a aL, \a bL, \a cL (and the
        \a FDScaleFloor / \f$s_U,s_L\f$ guards); a non-finite result is InvalidInput.

        @warning a Jacobian callback that ignores L (the default
        gsALMBase::_assembleBranchJacobian) silently drops every L-derivative of \a jac here.
    */
    typename status::type D3FMixed(const gsVector<T> & U, const T L,
                                   const gsVector<T> & a, const T aL,
                                   const gsVector<T> & b, const T bL,
                                   const gsVector<T> & c, const T cL, gsVector<T> & result) const;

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
    /// In-place modified Gram-Schmidt with one full reorthogonalisation pass ("twice is enough"; Giraud et al. (2005), shown for classical
    /// GS, not verified for MGS).
    void _orthonormalize(gsMatrix<T> & V) const;
    /// Deterministic n×p start block: one continuous LCG stream (the Numerical Recipes ranqd1
    /// constants, §7.1 eq. (7.1.6), as listed by a secondary source and not verified against the
    /// book; the same constants gsALMBase::_computeCriticalMode seeds its own critical-mode
    /// iteration with), filled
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
    /// State-scale factors s_U = max(‖U‖₂,FDScaleFloor), s_L = max(|L|,FDScaleFloor) for the FD
    /// kit's steps. InvalidInput on a non-finite or ≤ 0 FDScaleFloor, or a non-finite s_U/s_L
    /// (e.g. ‖U‖₂ overflowing from finite entries) -- run before any callback by every FD method.
    typename status::type _stepScale(const gsVector<T> & U, const T L, T & sU, T & sL) const;
    /// Shared implementation of both public diagnose() overloads: \a tangentU0 == nullptr selects
    /// the no-tangent (4-argument analyse) path, a non-null \a tangentU0 the tangent (6-argument
    /// analyse) path -- the same pattern as \a _analyse. Runs \a analyse once into `result.point`,
    /// then, when `point.type == Double && point.v0Computed`, computes `result.fine` on `*this`
    /// and `result.coarse` on a local copy of `*this` with FDStep/FDStep3 multiplied by 4. See
    /// diagnose()'s doxygen for the full algorithm.
    typename status::type _diagnose(const gsVector<T> & U, const T L, bool selfAdjoint,
                                    const gsVector<T> * tangentU0, const T tangentL0, diagnostics & result) const;
    /// Computes ONE coefficients() block (the degree-2/3 recipe) at the FDStep/FDStep3 currently
    /// held by \a m_options, from the kernel/v⁽⁰⁾/factorisation already computed in \a point. See
    /// diagnose()'s doxygen for the recipe; called once per step set (fine on `*this`, coarse on
    /// a scaled copy) by \a _diagnose.
    typename status::type _computeCoefficients(const gsVector<T> & U, const T L, const analysis & point,
                                               coefficients & result) const;
    /// Lemma 7.11 relation residuals, the corrected Alg. 7.7 test statistic, and the reduced
    /// system's max-over-angle amplitude, at ANY degree k -- shared between the
    /// degree-2 and degree-3 blocks of \a _computeCoefficients. \a B = [[b1,b3],[0,b2]]; \a a is
    /// 2x(k+1) with row j-1, column i = a_i^(k,j); \a y is n x (k+1), the coefficient family the
    /// relations and the scale S_k = ||B||_2*max_i||y_i||_2 are built from.
    ///
    /// rel_i^(k) = b1*a_{i-1}^(k,2) + b3*a_i^(k,2) - b2*a_i^(k,1), a_{-1}=a_{k+1}=0, i = 0..k+1
    /// (this is exactly the i-th coefficient of det[B*alpha, A_k(alpha)] expanded in
    /// alpha1^i*alpha2^(k+1-i), Lemma 7.11 with a₂ at i = 2, where the thesis prints a₀
    /// (Alg. 7.7 l.21, p. 237)).
    ///
    /// Home-made (derived below): the unified formula for rel_i (including i = 0 and i = k+1) and
    /// the scale S_k. The code evaluates A_k as sum_i a_i^(k,.) cos^i(theta) sin^(k-i)(theta), so
    /// alpha1 = cos theta, alpha2 = sin theta, and index i multiplies alpha1^i*alpha2^(k-i).
    /// Let B*alpha = (b1*alpha1 + b3*alpha2, b2*alpha2) and A_k(alpha) = (A^(1)(alpha), A^(2)(alpha)),
    /// A^(j)(alpha) = sum_i a_i^(k,j) alpha1^i alpha2^(k-i). Then
    /// det[B*alpha, A_k(alpha)] = (b1*alpha1 + b3*alpha2)*A^(2)(alpha) - b2*alpha2*A^(1)(alpha),
    /// and the coefficient of alpha1^i*alpha2^(k+1-i) is b1*a_{i-1}^(k,2) + b3*a_i^(k,2) -
    /// b2*a_i^(k,1) = rel_i, the line the code evaluates (a_{-1} = a_{k+1} = 0). Lemma 7.11
    /// (pp. 224-225) with a_i = a_i^(k,1), c_i = a_i^(k,2), b = beta*b1, e = beta*b3, d = beta*b2
    /// (the reduced systems (7.23), p. 215, and (7.63), p. 228; beta /= 0 cancels from each
    /// relation) reads: d*a_0 = e*c_0 is rel_0 = 0; d*a_i = b*c_{i-1} + e*c_i is rel_i = 0 for
    /// i = 1..k; c_k = 0 is rel_{k+1} = b1*a_k^(k,2) = 0, given b1 /= 0. So, for b1 /= 0, the
    /// relations hold iff every rel_i = 0 iff det[B*alpha, A_k(alpha)] = 0 identically, i.e. A_k(alpha)
    /// is parallel to B*alpha for every alpha.
    /// The scale: |a_i^(k,j)| = |<phi_j,y_i>| <= ||y_i||_2 by Cauchy-Schwarz with ||phi_j|| = 1,
    /// and |b_l| <= ||B||_2 because |B_ij| = |e_i^T B e_j| <= ||B||_2. Each rel_i has at most three
    /// terms, so |rel_i| <= 3 ||B||_2 max_i||y_i||_2 = 3 S_k and |relScaled_i| <= 3. Units: F -> cF
    /// multiplies B, y and a by c, so rel and S scale like c^2 and relScaled is unchanged. With the
    /// load rescaled mu~ = eta*mu, F_mu, F_psimu and v^(0) scale by 1/eta, so t_a -> t_a/eta
    /// while y is unchanged; then B, rel and S scale by 1/eta and relScaled is unchanged. The
    /// thesis tests the absolute relations (Alg. 7.7, d against "comp"); the scaling is
    /// home-made.
    ///
    /// thesisMin is the printed Alg. 7.7 statistic with the loop range
    /// i = 0,1,2 and a₂ at i = 2 (reported for comparison only: its printed
    /// stop-if-below use, Step 5a p. 215, is inconsistent with Lemma 7.11 and pp. 227-228). p is max_theta |det[B*e(theta),A_k(e(theta))]| /
    /// ||B||_2, e = (cos theta,sin theta), sampled at N = 3600 angles over [0,pi)
    /// (|det| is pi-periodic: A_k is homogeneous of degree k and B*e of degree 1, so the
    /// determinant changes by (-1)^(k+1) under theta -> theta+pi). Sampling
    /// error on the max is <~ 2e-6 relative. Static: no gsALMBranching state needed.
    static void _relationResiduals(const gsMatrix<T> & B, const gsMatrix<T> & a, const gsMatrix<T> & y,
                                   gsVector<T> & rel, gsVector<T> & relScaled, T & maxRelScaled,
                                   T & thesisMin, T & p);
};

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsALMBranching.hpp)
#endif
