 /** @file gsALMBase.h

    @brief Base class to perform the arc length method to solve a nonlinear equation system.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)

    TODO (June 2023):
    *    Change inputs to const references!
*/

#pragma once
#include <functional>

#include <gsCore/gsLinearAlgebra.h>
#include <gsCore/gsMemory.h>

#ifdef gsSpectra_ENABLED
#include <gsSpectra/gsSpectra.h>
#endif
#include <gsIO/gsOptionList.h>
#include <gsStructuralAnalysis/src/gsStructuralAnalysisTools/gsStructuralAnalysisTypes.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsStabilityAnalysis.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsContinuationDriver.h>

namespace gismo
{

/**
    @brief Performs the arc length method to solve a nonlinear system of equations.

    One step is one step of a gsContinuationDriver, which factorizes the
    tangent once per Jacobian and reports failure through a status instead of
    exceptions. The path constraint that defines the method is installed with
    \a setConstraint, normally in the constructor of a subclass (the presets
    gsALMLoadControl, gsALMRiks, gsALMCrisfield and gsALMConsistentCrisfield).
    Without a constraint, \a step returns gsStatus::OtherError and sets a note.

    The state lives in a gsStateSpace. The class either owns a
    gsVectorStateSpace and a gsContinuationProblem built from the Jacobian and
    residual operators of the first two constructors, or refers to a caller's
    problem and state space (non-owning constructor).

    <b>Sign convention.</b> The operators passed to the legacy constructors
    use the residual \f$F_{int}-\lambda F_{ext}\f$ and the Newton correction
    solves \f$K\,\delta U=-R\f$. The driver works with
    \f$R=\lambda F_{ext}-F_{int}\f$ and solves \f$K\,\delta U=R\f$, so the
    problem built from the legacy operators negates the residual (exactly) and
    passes the tangent through. The non-owning constructor expects a problem
    that is already in the driver convention.

    The class is not copyable: the operators of the owned problem refer to the
    object itself.

    \tparam T coefficient type

    \ingroup gsStructuralAnalysis
*/
template <class T>
class gsALMBase
{
protected:

    typedef typename gsStructuralAnalysisOps<T>::ALResidual_t    ALResidual_t;
    typedef typename gsStructuralAnalysisOps<T>::Jacobian_t      Jacobian_t;
    typedef typename gsStructuralAnalysisOps<T>::dJacobian_t     dJacobian_t;

public:

    virtual ~gsALMBase() {};

    /// Constructor. The class owns the state space and the problem that
    /// wrap \a Jacobian, \a ALResidual and \a Force.
    gsALMBase(  const Jacobian_t   & Jacobian,
                const ALResidual_t & ALResidual,
                const gsVector<T>  & Force )
    : m_residualFun(ALResidual),
      m_forcing(Force)
    {
        m_jacobian  = Jacobian;
        m_djacobian = [this](gsVector<T> const & x, gsVector<T> const & /*dx*/, gsSparseMatrix<T> & m) -> bool
        {
            return m_jacobian(x,m);
        };

        this->_constructOwned(Force);
        this->_initMembers(false);
    }

    /// Constructor using the jacobian that takes the solution and the solution step
    gsALMBase(  const dJacobian_t &  dJacobian,
                const ALResidual_t & Residual,
                const gsVector<T>  & Force )
    : m_residualFun(Residual),
      m_forcing(Force)
    {
        m_djacobian  = dJacobian;

        this->_constructOwned(Force);
        this->_initMembers(false);
    }

    /**
       @brief Constructor on a caller's problem and state space (non-owning).

       No Jacobian or residual operator of the legacy signature exists. A path
       constraint must be installed (see \a setConstraint) for \a step to
       run; without one, \a step returns gsStatus::OtherError.

       @param[in] problem the problem, already in the driver convention
                  \f$R=\lambda F-F_{int}\f$, \f$K=\partial F_{int}/\partial U\f$;
                  nothing is negated. Must outlive the solver.
       @param[in] space   the state space; must outlive the solver. The
                  solution vector \a solutionU(), \a setSolution, \a setPrevious,
                  \a isBifurcation and \a switchBranch need a copyable space;
                  \a computeSingularPoint also needs chartJacobian and
                  tangentMap of the space, unless it exports vectors of the
                  tangent size.
    */
    gsALMBase(  gsContinuationProblem<T> & problem,
                gsStateSpace<T>          & space )
    : m_forcing(problem.F)
    {
        m_problem = &problem;
        m_space   = &space;
        this->_initMembers(true);
    }

// General functions
public:

    virtual gsStatus status() { return m_status; }

    // Returns the number of DoFs
    virtual index_t numDofs() {return m_forcing.size();}

    /// Returns the current length (the length of the step controller)
    virtual T getLength();

    /**
       @brief Perform one arc-length step.

       Runs one gsContinuationDriver step: one factorization per assembled
       Jacobian and no exception on the step path. A failed step leaves the
       solution and the stability unchanged.

       With the \a BifurcationMethod Determinant or Eigenvalue the stability
       of the new point is computed once per accepted step, from one assembly
       and factorization of the tangent at the committed point (the converged
       point, not the last iterate). The next predictor reuses that
       factorization when its constraint needs the load tangent (load control,
       Crisfield), so from the second step on such a step costs no more than
       without the stability evaluation; the first step, and the first step
       after anything that discards the committed tangent (\a initialize,
       \a resetStep, \a switchBranch, \a computeSingularPoint, a change of
       options), pays one assembly and factorization more. The Riks and the
       consistent Crisfield predictors need no tangent, so they pay one
       assembly and factorization more per step. With
       the Determinant method the LDL^T pivots of that factorization are
       classified, with the Eigenvalue method the dense eigenvalue problem of
       that tangent is solved. A committed step cannot be undone, so a
       failing stability evaluation does not change the returned status
       (gsStatus::Success); \a note reports it and \a stability keeps its
       previous value. With the method Nothing no extra work is done.

       If \a setInitialGuess was called with a guess that differs from the
       current point in \f$\lambda\f$ or in \f$U\f$, the guess is applied before the step by
       \a applyInitialGuess. If that step does not return gsStatus::Success
       (an exception included), the step history is the one from before the
       guess was applied. A history that the guess changed is put back through
       gsContinuationDriver::setHistory, which re-arms the load secant
       predictor (gsContinuationDriver::setSecantPredictor) if the history is
       usable; only a guess that left the history alone has no such side effect.

       If a callback was set with \a onStepAccepted, it is called after every
       accepted step, after the solution has been refreshed.

       @return the status, also available as \a status()
    */
    virtual gsStatus step();

    /// Initialize the arc-length method, computes the stability of the initial configuration if \a stability is true.
    /// The solution is reset to zero (an owned state space) or taken from the
    /// state space (a caller's state space), and the step history is cleared.
    /// Without an installed constraint the stability is not computed (a warning is printed).
    virtual void initialize(bool stability = true);

    /// Set arc length to \a length
    virtual void setLength(T length);

    /// Set arc length to \a length, enables \a adaptive steps
    virtual void setLength(T length, bool adaptive);

    /// Set arc length to \a length, enables \a adaptive steps aiming for \a iterations number of iterations per step
    virtual void setLength(T length, bool adaptive, index_t iterations);

    /// Set arc length to \a length, enables adaptive steps aiming for \a iterations number of iterations per step
    virtual void setLength(T length, index_t iterations);

    /// Sets the function that is called after every accepted step with the
    /// number of steps accepted before it (0, 1, ...; reset by \a initialize)
    /// and the load factor of the new point. An empty function clears it.
    /// It is not called for the trial steps of the bisection inside
    /// computeSingularPoint.
    virtual void onStepAccepted(const std::function<void(index_t, T)> & f) { m_onAccepted = f; }

    // Output
    /// True if the Arc Length method converged
    virtual bool converged() const {return m_converged;}

    /// Returns the number of corrector iterations of the last step.
    /// After computeSingularPoint it still holds the count of the last
    /// corrector solve made by a step (with "SingularPointComputeTolB" > 0,
    /// that of the last bisection trial step); the extended-system iteration
    /// does not change it, see numExtendedIterations().
    virtual index_t numIterations() const { return m_numIterations;}

    /// Returns the number of iterations of the last extended-system solve of
    /// computeSingularPoint, converged or stopped, including one that a failure
    /// interrupts. It is reset at the start of each solve; it is 0 before the
    /// first solve and after a solve that failed before its first iteration.
    virtual index_t numExtendedIterations() const { return m_numExtendedIterations;}

    /// Returns the tolerance value used
    virtual T tolerance() const {return m_tolerance;}

    /// Returns the error after solving the nonlinear system
    virtual T residue()   const {return m_residue;}

    /// Returns the value of the Determinant or other indicator
    virtual T indicator() const {return m_indicator;}
    virtual void setIndicator(T indicator) {m_indicator = indicator; m_stability = this->stability();}

    /// Return the solution vector and factor.
    /// \a solutionU is a member buffer, refreshed in place from
    /// gsStateSpace::exportWorking after every accepted step; it is empty for
    /// a state space that is not copyable.
    virtual const gsVector<T> & solutionU() const {return  m_U;}
    virtual const gsVector<T> & solutionDU() const {return  m_DeltaU;}
    virtual T  solutionL() const {return  m_L;}
    virtual T  solutionDL() const {return  m_DeltaL;}
    virtual const gsVector<T> & solutionV() const {return  m_V;}

    /// Returns true iff the last computed (or set, see @ref setIndicator) stability is +1.
    /// It is false if the solution is unstable, or if the stability has not been computed
    /// (after construction, or after @ref initialize with \a stability = false).
    virtual bool isStable() const {return m_stability > 0;}

    // /// Returns the value of the deterimant of the jacobian
    // virtual T determinant() const
    // {
    //     return m_jacobian(m_U).toDense().determinant();
    // }

    /// Resets the step. This clears the step history, so the next step uses
    /// the first-step predictor.
    virtual void resetStep();

    // Set initial guess for solution
    virtual void setInitialGuess(const gsVector<T> & Uguess, const T & Lguess) {m_Uguess = Uguess; m_Lguess = Lguess;}

    /// Sets the previous solution. Call it after \a setSolution: the previous step
    /// is the difference between the present and the previous solution,
    /// \a solutionDifference(U, Uprev).
    virtual void setPrevious(const gsVector<T> & Uprev, const T & Lprev);

    /**
       @brief Sets the solution.

       The solution is imported into the state space, which requires a
       copyable state space (GISMO_ENSURE); @a U is a vector in the exported
       coordinates of \a solutionU() (without an installed constraint only the
       mirror is set). The step history becomes the state-space difference
       (\a solutionDifference) between the new and the previous solution, with the previous
       step length, as long as a previous solution is known (after an
       accepted step or \a setPrevious); otherwise it is cleared.
       Note that after accepted steps, a call without a following \a setPrevious
       sets the history to \f$U-U_{prev}\f$ also for the Crisfield method.

       On an initialized solver the stability is evaluated once at the new
       point (once per call, not per step), by the same assembly and
       factorization of the tangent at the committed point as after an
       accepted step, with every \a BifurcationMethod. It is stored as the
       previous stability of the next step, so that a bifurcation in the
       first step after the call is detected, and the factorization is reused
       by the predictor of that step when its constraint needs the load
       tangent. Not evaluated for the trial
       steps of the bisection in \a computeSingularPoint.
    */
    virtual void setSolution(const gsVector<T> & U, const T & L);

    /// Sets the solution step
    virtual void setSolutionStep(const gsVector<T> & DU, const T & DL);

    /// Access the options
    virtual gsOptionList & options() {return m_options;};

    /// Set the options to \a options
    virtual void setOptions(gsOptionList options) {m_options.update(options,gsOptionList::addIfUnknown); this->getOptions(); };

    /// Return the options into \a options
    virtual void options_into(gsOptionList options) {options = m_options;};

    /// Apply the options
    virtual void applyOptions() {this->getOptions(); }

    /// Distance of the increment (\a DeltaU, \a DeltaL) in the metric of the
    /// installed path constraint; not implemented without one. It is defined
    /// before the first step.
    virtual T distance(const gsVector<T>& DeltaU, const T DeltaL) const;

    /// Tangent-size difference @a d of two solutions in the exported coordinates
    /// of solutionU(), with Ub (+) d = Ua (gsStateSpace::difference; Ua - Ub for a
    /// vector space). distance(d, La - Lb) is then the arc length between the two
    /// points in the metric of the path constraint. \a d is exactly zero if the
    /// two vectors are identical and finite (no tolerance); the cost is O(n) on top of the
    /// difference. False if the state space refuses the vectors (e.g. a size
    /// mismatch), in which case \a d is unchanged.
    virtual bool solutionDifference(const gsVector<T> & Ua, const gsVector<T> & Ub, gsVector<T> & d) const;

    /// Frozen arc-length scaling \f$\varphi_0\f$ of the run, for methods that freeze one
    /// (gsALMConsistentCrisfield with automatic "Scaling"); 0 otherwise.
    /// Solvers that continue one path in pieces (e.g. the workers of gsAPALM) exchange it
    /// so that every piece uses the same arc metric.
    virtual T frozenScaling() const { return T(0); }

    /// True iff a frozen scaling is set (see \a frozenScaling). Default: false.
    virtual bool hasFrozenScaling() const { return false; }

    /// Imposes the frozen scaling \a phi0 (> 0, finite) obtained from another solver's
    /// \a frozenScaling. Methods without a frozen scaling ignore it (default).
    virtual void setFrozenScaling(T /*phi0*/) { }

// ------------------------------------------------------------------------------------------------------------
// ---------------------------------------Singular point methods-----------------------------------------------
// ------------------------------------------------------------------------------------------------------------
public:


    /**
     * @brief      Calculates the singular point.
     *
     * @param[in]  singTol       The tolerance for convergence
     * @param[in]  kmax          The maximum number of iterations for the initial power method
     * @param[in]  U             The point to start (displacements)
     * @param[in]  L             The point to start (loads)
     * @param[in]  tolE          The tolerance for the extended iterations
     * @param[in]  tolB          The tolerance for the bisection method
     * @param[in]  switchBranch  Switches branch if true
     * @param[in]  jacobian      Evaluate the Jacobian?
     *
     * The extended system is solved in chart coordinates \f$c\f$ around the
     * start point \f$U\f$: the iterate is \f$U\oplus c\f$, built through the
     * state space, and the unknowns are \f$c\f$, the load factor and the
     * eigenvector \f$\varphi\f$ in the same fixed chart. Jacobians assembled
     * at \f$U\oplus c\f$ are pulled back to the chart at \f$U\f$ with
     * \a chartJacobian, so that the iteration is Newton's method for
     * \f$[\tilde R(c);\,\tilde K(c)\varphi;\,|\varphi|-1]\f$ on
     * \f$\mathbb{R}^n\f$. The second derivative is formed by a finite
     * difference of the Jacobian along \f$\varphi\f$ at the point
     * \f$(U\oplus c)\oplus\epsilon\,T(c)\varphi\f$, with \f$T(c)\f$ the
     * \a tangentMap of the state space. The eigenvector stored for
     * \a solutionV() and \a switchBranch is pushed forward with \a tangentMap
     * to the resulting point. An additive state space (identity
     * \a chartJacobian and \a tangentMap, or, when either of them is
     * unavailable, an exported vector of the tangent size; both are then
     * taken as the identity) gets exactly the additive
     * arithmetic \f$(U+c)+\epsilon\varphi\f$.
     * The state space must be copyable, otherwise a warning is printed and
     * gsStatus::OtherError is returned. It must also provide \a chartJacobian
     * and \a tangentMap, or export vectors of the tangent size; otherwise the
     * same warning/status applies.
     * The pulled-back Jacobian \f$\tilde K = K\,T(c)\f$ is unsymmetric on a
     * non-additive space even where \f$K\f$ is symmetric: such a space needs
     * an unsymmetric \a Solver (e.g. "LU"), because the tangent factorizations
     * of the extended iterations use it, and with "SingularPointBordered" false
     * a symmetric solver gives wrong extended solves (a warning is printed
     * when the space does not export
     * vectors of the tangent size and the Solver is "SimplicialLDLT" or
     * "SimplicialLLT").
     * The resulting point is imported into the state space and the driver
     * (load factor and step history, see \a setSolution). The trial steps of the
     * bisection do not call the \a onStepAccepted callback.
     *
     * Each Newton step of the extended iterations is computed with one
     * sparse LU factorization of the bordered \f$(2n+1)\f$ system (option
     * "SingularPointBordered", default true), which is non-singular at a
     * simple limit point (at a simple bifurcation point, where the forcing is
     * orthogonal to the eigenvector, it is singular). With "SingularPointBordered" false
     * the step is formed by block elimination with the factorization of
     * \f$\tilde K\f$, which loses accuracy close to the singular point. The
     * bordered LU is unsymmetric and does not use the option "Solver".
     * The finite-difference step is
     * \f$\epsilon = r\max(1,\|\hat x\|_2)/\|\varphi\|_2\f$ with
     * \f$r\f$ = "SingularPointFDStepRelative" (default
     * \f$\sqrt{\epsilon_{mach}}\f$) and \f$\hat x\f$ the
     * \a gsStateSpace::magnitude of the evaluated point (\f$\hat x = 0\f$ if
     * the state space provides none); with \f$r = 0\f$ the absolute step
     * "SingularPointFDStep" (default 1e-8) is used. The values
     * "SingularPointBordered" = false, "SingularPointFDStepRelative" = 0,
     * "SingularPointFDStep" = 1e-8 and "SingularPointDivergenceGuard" = false
     * reproduce the block-elimination solve with the absolute step 1e-8 and no
     * guard.
     *
     * A converged extended solve marks the point as located for \a switchBranch,
     * which then uses the normal form of the branch point.
     *
     * Cost of an extended iteration: three Jacobian assemblies, each with its
     * \f$n\times n\f$ factorization, and one further \f$n\times n\f$
     * factorization at the updated point. Bordered: plus one sparse LU of the \f$(2n+1)\f$
     * matrix (about three times the nonzeros of \f$\tilde K\f$ plus \f$2n\f$).
     * Elimination: plus two further \f$n\times n\f$ factorizations and four
     * back-solves.
     *
     * With "SingularPointDivergenceGuard" on (default), the extended
     * iteration is stopped as diverged when an iterate or increment is not
     * finite, or when the iteration limit is reached and the norm of
     * \f$[\tilde R;\,\tilde K\varphi;\,|\varphi|-1]\f$ is larger than at the
     * start. The start point (the point reached by the bisection if
     * "SingularPointComputeTolB" > 0) is then kept, whatever "SingularPointFailure"
     * is, and the branch is not switched.
     *
     * @return With "SingularPointDivergenceGuard" on, after every extended
     * solve: gsStatus::Success if the extended iterations converged,
     * gsStatus::NotConverged if they did not. After a divergence the start
     * point is kept; otherwise the last iterate is kept and, if requested, the
     * branch is switched when "SingularPointFailure" is 1, and the start point
     * is kept when it is 0. With the guard off the status is not set by the
     * extended iterations, it keeps the value of the last step. The status is
     * not set either when no extended solve runs (\a testPoint true and the
     * singular-point test classifies the point as a limit point). A failed
     * assembly or factorization gives gsStatus::AssemblyError or
     * gsStatus::SolverError with the start point kept. A state space that
     * refuses an import, apply or export during the extended iterations gives
     * gsStatus::AssemblyError; gsStatus::OtherError is given by a
     * non-copyable state space, missing chart operations, a failed import of
     * the result into the state space, or an exception that is not an
     * integer.
     */
    virtual gsStatus computeSingularPoint(const gsVector<T> & U, const T & L, bool switchBranch=false, bool jacobian=false, bool testPoint=true);

    /// Returns true if the point is a bifurcation. The state
    /// space must be copyable; otherwise a warning is printed and false is returned. Without \a jacobian the stored
    /// tangent is used: after an accepted step with the \a BifurcationMethod
    /// Determinant or Eigenvalue (or after \a setSolution) the tangent at the
    /// committed point; with the method Nothing the last assembled tangent of
    /// that step; after a failed step the last tangent of the failed attempt.
    virtual bool isBifurcation(bool jacobian = false);

    /// Checks if the stability of the system changed since the previously known solution.
    /// It is false while either the current or the previous stability is unknown (0).
    ///
    /// The previous stability of a step is the one stored at the end of the previous
    /// accepted step (or evaluated by \a setSolution), at the committed point (from
    /// the tangent assembled there, never from the last Newton iterate); it is
    /// never recomputed at the start of a step and does not depend on the verbosity.
    /// After \a switchBranch it is unknown, so the first step after a branch switch
    /// reports no change and only seeds the stored value (as AUTO and pde2path do).
    virtual bool stabilityChange() const;

    /**
     * @brief      Calculates the stability of the solution \a x
     *
     * note; The shift is needed to ensure that a negative eigenvalue is found
     *
     * @param[in]  x         Solution vector
     * @param[in]  jacobian  Compute the jacobian?
     * @param[in]  shift     The shift to apply
     */
    virtual gsStatus computeStability(bool jacobian=true, T shift = -1e2);

    /// Computes the stability: -1 if unstable, +1 if stable
    virtual index_t stability() const;

    /**
     * @brief      Switches branches at a singular point.
     *
     * Two paths, whose stored stability is the same: it becomes unknown (0), so
     * \a stabilityChange is false in the first step after the switch, whose
     * accepted value seeds the stored stability. Needs a copyable state space.
     *
     * <b>Normal-form switch.</b> It applies when the point was just located as a
     * simple branch point by a converged \a computeSingularPoint, the option
     * "BranchSwitchNormalForm" is on (default), and the null-vector test
     * \f$\|K_0\zeta\|\le \mathrm{tol}\,\|K_0\|_F\f$ and the fold test hold, with
     * \f$\mathrm{tol}\f$ = "BranchSwitchTol", \f$K_0\f$ the tangent at the point
     * (pulled back to its chart), \f$\zeta,\psi\f$ its right and left null vectors
     * (bordered solves with the eigenvector of \a solutionV(), which is not
     * modified) and \f$F\f$ the forcing. The coefficients of the
     * one-dimensional normal form of \f$G = F_{int}-\lambda F\f$ at the point,
     * \f$b_{11}\f$, \f$b_{20}\f$, \f$b_{30}\f$ and, for a transcritical point,
     * \f$a_{02}\f$, are formed as in BifurcationKit.jl (\c get_normal_form1d) by
     * central finite differences of the Jacobian in the fixed chart at the point,
     * so that every copyable state space works; \f$d^2G/d\lambda^2\f$ is neglected
     * in \f$a_{02}\f$ (exact for dead loads). The fold test is relative: with
     * \f$a=\psi^T F\f$ (normalised by \f$\psi^T\zeta=1\f$) the reduced equation
     * is \f$a\delta+b_{11}x\delta+\dots=0\f$, so a point at the offset
     * \f$x_{off}\f$ along \f$\zeta\f$ from a point with \f$a=0\f$ has
     * \f$a\approx b_{11}x_{off}\f$, and \f$x_{off}=|a|/|b_{11}|\f$ is in units of the
     * state (\f$\|\zeta\|=1\f$ in the tangent space). Here \f$b_{11}\f$ is formed
     * with the tangent \f$u_t=K_0^+F\f$ of the fundamental branch as the bordered
     * solve gives it, without aligning its \f$\zeta\f$ component with the incoming
     * chord: at a fold the chord is parallel to \f$\zeta\f$ with a vanishing load
     * increment, so that component is unbounded and would hide the fold. At a fold
     * \f$x_{off}\f$ is the length over which the tangent changes by its own size, not
     * a solve error. The \f$\zeta\f$ component of \f$u_t\f$ is set by the bordering
     * vector (the located eigenvector) and enters \f$b_{11}\f$ through
     * \f$b_{20}\ne0\f$, so \f$x_{off}\f$ at a fold depends on it: measured with the
     * located eigenvector, decoupled fold \f$F_{int}=(u-u^3/3,\,v-S)\f$:
     * \f$b_{11}=0\f$, \f$x_{off}\f$ infinite; coupled fold
     * \f$F_{int}=(u-u^3/3,\,v-u^2/2,\,w-S)\f$: \f$x_{off}=0.95\f$, the same for every
     * \f$S\f$ from 0 to 1e4. The point is a branch point if
     * \f$x_{off}\le \mathrm{tol}_f\,\|\Delta U_{prev}\|\f$, with \f$\|\Delta U_{prev}\|\f$
     * the tangent-space norm of the last accepted increment before the located point
     * (read when \a computeSingularPoint is entered): the resolution of the path at
     * the point, the length it can tell apart. With no previous step the state
     * magnitude \f$\|\hat x\|\f$ (1 if the space gives none) replaces it, and the
     * warning says so. A point whose cosine \f$|\psi^T F|/(\|\psi\|\|F\|)\f$ is at
     * most "BranchSwitchTol", or whose \f$b_{11}\f$ is not finite, is a branch point
     * as well; a zero \f$b_{11}\f$ with a larger cosine is a fold. A located point is
     * only as exact as the extended solve, which is ill conditioned at a singular
     * point and not tied to "SingularPointComputeTolE": the toy pitchfork located
     * from \f$(1-10^{-4},10^{-3})\f$ with tolerance 1e-10 is 6.4e-5 off the
     * fundamental branch, 1.3e-3 of the last increment (0.05). The default
     * \f$\mathrm{tol}_f\f$ = "BranchSwitchFoldTol" = 0.1 lies between that and the
     * smallest fold measured (coupled fold above: 12.4 of the last increment), about
     * 80 and 120 times from each; the rod Euler column is located with an offset
     * below 1e-30 of the last increment. Limitation: the scale is the last accepted
     * increment, so after a step-length reduction far below the accuracy of the
     * located point (here 6e-5) a genuine branch point is classified as a fold,
     * which gives the legacy switch with the fold warning; a fold whose curvature
     * radius is below a tenth of the last increment is not resolved by the path and
     * classified as a branch point. Whenever the normal-form switch does not apply to
     * a located point (fold, regular point, degenerate data, a constraint or state
     * space that cannot take the seed, an exception) a warning gives the reason
     * before the legacy switch is used.
     * The point is a pitchfork iff
     * \f$100|b_{20}/2|<|b_{30}/6|\f$, otherwise transcritical. The predicted
     * point \f$(\Delta U,\Delta\lambda)\f$ of the new branch,
     * \f$\Delta U = \delta\Psi_{01}+x\zeta\f$ with \f$\Psi_{01}\f$ the tangent of
     * the fundamental branch (its \f$\zeta\f$ component taken from the incoming
     * branch when known), is sized such that the distance of the path constraint
     * is the present arc length. A pitchfork has
     * \f$\delta=\sigma t,\ x=\pm\sqrt{6t|b_{11}/b_{30}|}\f$,
     * \f$\sigma=-\mathrm{sign}(b_{11}b_{30})\f$; a transcritical point
     * \f$\delta=\pm t,\ x=\rho\delta\f$, \f$\rho\f$ the root of
     * \f$b_{20}\rho^2/2+b_{11}\rho+a_{02}/2=0\f$ of larger modulus. If the normal form is
     * singular the seed is \f$\pm t\zeta\f$ (with a warning). The bifurcation point
     * stays the committed point, and the seed is the step history: the first step
     * after the switch is a secant step from the point along the new branch (Riks,
     * consistent Crisfield). Constraints whose predictor needs the tangent of
     * the committed point (Crisfield, load, displacement control) get the seed through
     * gsContinuationDriver::setFirstStepPredictor instead: the first step
     * then uses the secant \f$\Delta U/\Delta\lambda\f$ of the seed in place of
     * \f$K^{-1}F\f$, and the ordinary predictor resumes afterwards. Load
     * control follows the new branch only for increasing load and a seed
     * with a load increment; otherwise the legacy switch is used, with a warning.
     * <b>Both halves.</b> The seed follows one half of the new branch, the one of
     * "BranchSwitchDirection" (\a branchSwitchSide). After its first step
     * \a switchBranchSide(-\a branchSwitchSide()) commits the bifurcation point
     * again and seeds the other half from the stored normal form, with no
     * assembly; the first step after it is checked as after \a switchBranch.
     * It needs a normal-form switch since \a initialize, and the legacy switch
     * ends it.
     *
     * \a setLength before or after \a switchBranch re-sizes the seed to the new length
     * (\a resetLength too); \a reduceLength does not, the secant predictor scales the
     * seed linearly. \a setSolution, \a setPrevious, \a setSolutionStep,
     * \a resetStep, \a initialize and \a computeSingularPoint end the pending
     * seed. The first accepted step after the switch checks that it left the
     * fundamental branch, see \a branchSwitchCheck; a step that returns to it keeps
     * the status Success and prints a warning.
     *
     * <b>Legacy switch.</b> Used in every other situation (the option is off, no
     * singular point was just located, the point is a limit point or not
     * singular, the normal form cannot be formed, the path constraint cannot take
     * the seed, or anything throws). The increment \f$\xi\phi\f$ with
     * \f$\xi=|\phi|\f$/"Perturbation" is applied to the present
     * point through the state space (\a phi is the eigenvector of the last
     * singular-point test, a tangent vector at the present point), the new
     * point is committed and the step history is cleared, so the next step uses the
     * first-step predictor of the constraint.
     *
     * Options: "BranchSwitchNormalForm" (switch, true), "BranchSwitchAmpFactor"
     * (real, 1; multiplies the amplitude \f$x\f$), "BranchSwitchDirection" (+1 or -1,
     * 1; sign of \f$x\f$ along \f$\zeta\f$ for a pitchfork, with
     * \f$\zeta^T\f$\a solutionV() > 0, and of \f$\delta\f$ for a transcritical
     * point), "BranchSwitchFDStepRelative" (real, \f$\epsilon_{mach}^{1/4}\f$; the
     * steps are \f$r\max(1,\|\hat x\|)\f$ along the unit null vector and along
     * \f$\Psi_{01}/\|\Psi_{01}\|\f$, and \f$r\max(1,|\lambda|)\f$ in the load),
     * "BranchSwitchTol" (real, 1e-6; null-vector test), "BranchSwitchFoldTol"
     * (real, 0.1; fold test above), "BranchSwitchCheckRatio" (real, 0.1; the
     * post-switch check accepts a step whose component along \f$\zeta\f$ is at
     * least this fraction of the predicted one) and "Perturbation".
     *
     * Cost of the normal-form path: at most seven Jacobian assemblies and
     * pull-backs (at the point, at \f$\pm\epsilon\zeta\f$, with load
     * \f$\lambda\pm\epsilon_\lambda\f$ unless the operators ignore the load, at
     * \f$\pm\epsilon_u\Psi_{01}\f$ at a transcritical point only: three at a pitchfork with legacy
     * operators, five with a load-dependent tangent), two sparse LUs of size
     * \f$n+1\f$, four bordered solves, and O(n) per evaluation of the distance
     * (at most about 400 in the pitchfork bisection). The fold test needs the
     * coefficients, so a located limit point costs the same assemblies before the
     * legacy switch is used; a point failing the null-vector test costs one assembly
     * and two LUs; without a located point nothing.
     */
    virtual void switchBranch();

    /// Outcome of the check made by the first accepted step after a normal-form branch switch:
    /// +1 the step left the fundamental branch, -1 it returned to it (a warning is printed),
    /// 0 no check was made (no normal-form switch since initialize, or its first step is pending)
    index_t branchSwitchCheck() const { return m_BSCheck; }

    /// True if the last \a switchBranch was a normal-form switch whose first step
    /// has not been taken yet (the committed point is then the branch point,
    /// not a point of the new branch)
    bool branchSwitchPending() const { return m_BSPending; }

    /// Restarts the last normal-form branch switch on the half \a side (+1 or -1, in the convention of the option
    /// "BranchSwitchDirection") of the new branch: the bifurcation point of that switch is committed again and the seed
    /// for the present arc length is formed from the stored normal form (no assembly; O(n) per distance evaluation, as
    /// in switchBranch). The first step after it is checked as after switchBranch (branchSwitchCheck). Returns false if
    /// no normal-form switch was made since the last legacy switch or initialize, if \a side is not +-1, or if the seed
    /// cannot be formed (then no seed is pending and the committed point is the bifurcation point).
    bool switchBranchSide(index_t side);

    /// Half of the new branch of the pending or last normal-form seed (+1 or -1)
    index_t branchSwitchSide() const { return m_BSSide; }

    /// Reduce the length by multiplication with a factor \a fac
    virtual T reduceLength(T fac = 0.5);

    /// Reset the length
    virtual T resetLength();

protected:

    /// See \a computeStability
    virtual void _computeStability(const gsVector<T> & x, bool jacobian=true, T shift = -1e2);

    /// See \a computeSingularPoint
    virtual void _computeSingularPoint(const gsVector<T> & U, const T & L, bool switchBranch=false, bool jacobian=false, bool testPoint=true);

    /**
     * @brief      Tests if a point is a bifurcation point
     *
     * @param[in]  jacobian  Evaluate the Jacobian?
     *
     * @return     True if it is a bifurcation point
     */
    virtual bool _testSingularPoint(bool jacobian=false);

    /// Perform an extended system iteration
    virtual void _extendedSystemIteration();

    /// Returns the objective function for the bisection method given solution \a x
    virtual index_t _bisectionObjectiveFunction(const gsVector<T> & x, bool jacobian=true);
    /// Returns the termination function for the bisection method given solution \a x
    virtual T       _bisectionTerminationFunction(const gsVector<T> & x, bool jacobian=true);

    /// Perform an extended system solve to find a singular point
    virtual bool _extendedSystemSolve(const gsVector<T> & U, const T L, const T tol);

    /// Perform a bisection system solve to find a singular point
    virtual bool _bisectionSolve(const gsVector<T> & U, const T L, const T tol);

    /// Initialize the output for extended iterations
    virtual void _initOutputExtended();

    /// Step output for extended iterations
    virtual void _stepOutputExtended();

// ------------------------------------------------------------------------------------------------------------
// ---------------------------------------Computations---------------------------------------------------------
// ------------------------------------------------------------------------------------------------------------
protected:
    /// Set default options
    virtual void defaultOptions();

    /// Apply options; ends by mapping them to the driver (convergence test,
    /// step controller, corrector, tangent solver), so subclasses that override
    /// it call this version first
    virtual void getOptions();

    /// Initialize the solver
    virtual void init(bool stability);

    /// Factorize the matrix \a M
    virtual void factorizeMatrix(const gsSparseMatrix<T> & M);

    /// Solve the system with right-hand side \a F
    virtual gsVector<T> solveSystem(const gsVector<T> & F);

    /// Compute the residual (sign of ALResidual_t). Without legacy operators (solver
    /// built on a caller's problem) the residual is evaluated through the state
    /// space at \a U, which costs O(n) extra per call.
    virtual gsVector<T> computeResidual(const gsVector<T> & U, const T & L);
    virtual void computeResidual();

    /// Compute the residual error norms; \a first selects whether the
    /// reference norms are defined (first iteration) or reused
    virtual void computeResidualNorms(bool first);

    /// Compute and factorize the jacobian matrix at the displacement \a U for
    /// the trial increment \a m_DeltaL, i.e. at the load factor \a m_L + \a m_DeltaL
    /// (use \a _computeJacobianAt for a given load factor). Without legacy
    /// operators (solver built on a caller's problem) the tangent is evaluated
    /// through the state space, which costs O(n) extra per call.
    virtual gsSparseMatrix<T> _computeJacobian(const gsVector<T> & U, const gsVector<T> & dU);
    /// Compute and factorize the jacobian matrix at the displacement \a U and
    /// the load factor \a L, with \a dU the latest corrector update. Operators
    /// built on the legacy signatures do not depend on \a L. Evaluations at a
    /// committed point (stability, singular points) pass the committed load
    /// factor \a m_L.
    gsSparseMatrix<T> _computeJacobianAt(const gsVector<T> & U, const gsVector<T> & dU, T L);
    virtual gsSparseMatrix<T> computeJacobian(const gsVector<T> & U, const gsVector<T> & dU);
    virtual gsSparseMatrix<T> computeJacobian(const gsVector<T> & U);
    virtual gsSparseMatrix<T> computeJacobian();

    /// Compute the adaptive arc-length
    virtual void computeLength();

    /// Compute \f$\u_t\f$
    virtual void computeUt();
    /// Compute \f$\bar_u\f$
    virtual void computeUbar();

// ------------------------------------------------------------------------------------------------------------
// ---------------------------------------Driver mode----------------------------------------------------------
// ------------------------------------------------------------------------------------------------------------
protected:

    /**
       @brief Installs the path constraint that defines the method.

       The constraint is handed to the driver, whose setup is marked dirty.
       Install it before \a initialize. Subclasses call it in their
       constructors and map their options to the constraint in \a getOptions
       (after calling the base \a getOptions, which configures the driver).

       @param[in] c the constraint; must not be null (GISMO_ENSURE)
    */
    void setConstraint(const typename gsPathConstraint<T>::Ptr & c);

    /// The installed path constraint; null until \a setConstraint is called
    const typename gsPathConstraint<T>::Ptr & constraint() const { return m_constraint; }

    /**
       @brief The continuation driver; exists from construction on.

       When the facade owns its problem (constructed from the Jacobian and
       residual operators), the driver's pure
       step(from, hist, length, to, histOut) is not supported: the Jacobian of
       the owned problem is evaluated with the corrector update deltaU of the
       driver's stateful context(), which the pure step, running on its own
       context, does not update. Use the facade's step() instead. A facade
       constructed on a caller's gsContinuationProblem is not affected.
    */
    gsContinuationDriver<T> &       driver()       { return *m_driver; }
    /// The continuation driver; exists from construction on
    const gsContinuationDriver<T> & driver() const { return *m_driver; }

    /// The state space of the driver
    gsStateSpace<T> &       stateSpace()       { return *m_space; }
    /// The state space of the driver
    const gsStateSpace<T> & stateSpace() const { return *m_space; }

    /**
       @brief Applies the initial guess before a step.

       The default sets the step history to
       \f$(U_{guess}-U,\ \lambda_{guess}-\lambda)\f$ with the previous step
       length, so that a secant predictor scales it by \f$s/s_{prev}\f$ (the
       behaviour of the Riks and consistent Crisfield methods). The guess is
       not cleared by the default, so a guess that is not replaced is applied
       again at the next step while it differs from the current point.
       Subclasses refine it, e.g. load control uses the load difference as a
       one-off step.

       If the step in which the guess was applied fails (an exception included,
       also one thrown here), \a step restores the step history to the one from
       before this call, but only if it was changed, and through
       gsContinuationDriver::setHistory, which re-arms the load secant
       predictor. An override that changes anything else (the controller, the
       constraint) has to undo that itself after a failed step, as
       gsALMLoadControl::step and gsALMCrisfield::step do.

       @param[in] Uguess guess of the solution
       @param[in] Lguess guess of the load factor
    */
    virtual void applyInitialGuess(const gsVector<T> & Uguess, T Lguess);

    /// Reset hook called first by \a initialize; subclasses reset their method state (e.g. the frozen scaling)
    virtual void initMethods() {}

protected:

    // Number of degrees of freedom
    index_t m_numDof;

    Jacobian_t      m_jacobian;
    dJacobian_t     m_djacobian;
    const ALResidual_t    m_residualFun;
    const gsVector<T>     m_forcing;

    mutable typename gsSparseSolver<T>::uPtr m_solver; // Cholesky by default

public:


    struct bifmethod
    {
        enum type
        {
            Nothing = -1,
            Determinant = 0,
            Eigenvalue  = 1,
        };
    };

    struct solver
    {
        enum type
        {
            LDLT = 0,
            CG  = 1, // The CG solver is robust for membrane models, where zero-blocks in the matrix might occur.
        };
    };

    struct SPfail
    {
        enum type
        {
            Without  = 0,
            With     = 1,
        };
    };

  protected:
    mutable gsOptionList m_options;


    /// Number of Arc Length iterations performed
    index_t m_numIterations;

    /// Number of iterations of the last extended-system solve (computeSingularPoint),
    /// reset at the start of each solve
    index_t m_numExtendedIterations;

    /// Maximum number of Arc Length iterations allowed
    index_t m_maxIterations;

    /// Number of desired iterations
    index_t m_desiredIterations;

    /// Length of the step in the u,f plane
    T m_arcLength;
    T m_arcLength_prev;
    T m_arcLength_ori;
    bool m_adaptiveLength;

    /// Tolerance value to decide convergence
    T m_tolerance;

    /// Tolerance value to decide convergence - Force criterion
    T m_toleranceF;

    /// Tolerance value to decide convergence - Displacement criterion
    T m_toleranceU;

    /// Tolerance on the normalised path-constraint residual (constraintResidual())
    /// that an iterate must satisfy, in addition to the force and displacement
    /// criteria, to be accepted
    T m_toleranceC;

    bool m_verbose;
    bool m_initialized;

    bool m_quasiNewton;
    index_t m_quasiNewtonInterval;

    std::string m_note;

    gsStatus m_status;

protected:

    /// Convergence result
    bool m_converged;

    /// Force residuum
    T m_residue;

    /// Force residuum
    T m_residueF;
    T m_basisResidualF;

    /// Displacement residuum
    T m_residueU;
    T m_basisResidualU;

    /// Load residuum
    T m_residueL;

    /// Singular point
    T m_residueKTPhi;
    T m_basisResidualKTPhi;

    /// Indicator for bifurcation
    T m_indicator;
    index_t m_negatives;

    /// Relaxation factor
    T m_relax;

protected:

    // Previous update
    gsVector<T> m_DeltaUold;
    real_t m_DeltaLold;
    /// Displacement vector (present, at previously converged point)
    gsVector<T> m_U, m_Uprev;
    /// Update of displacement vector
    gsVector<T> m_DeltaU;
    /// u_bar
    gsVector<T> m_deltaUbar;
    /// u_t
    gsVector<T> m_deltaUt;
    /// Update of update of displacement vector
    gsVector<T> m_deltaU;

    /// Lambda (present, at previously converged point)
    T m_L, m_Lprev;
    /// Update of lambdaGeneralizedSelfAdjointEigenSolver
    T m_DeltaL;
    /// Update of update of lambda
    T m_deltaL;
    /// Vector with lambda updates
    gsVector<T> m_deltaLs;

    gsVector<T> m_Uguess;
    T m_Lguess;

    /// Jacobian matrix
    gsSparseMatrix<T> m_jacMat;
    T m_detKT;

    /// Value of residual function
    gsVector<T> m_resVec;

    // eigenvector
    gsVector<T> m_V;
    // step eigenvector
    gsVector<T> m_deltaV;
    gsVector<T> m_deltaVbar;
    gsVector<T> m_deltaVt;
    gsVector<T> m_DeltaV;

    // Stability indicator
    gsVector<T> m_stabilityVec;
    gsStabilityAnalysis<T> m_stabilityAnalysis;

    // Stability of the point: -1 unstable, +1 stable, 0 not computed (see isStable)
    index_t m_stabilityPrev; //previous step
    index_t m_stability; //current step
    // Method to check if a point is a bifurcation point
    index_t m_bifurcationMethod;

    // What to do after computeSingularPoint fails?
    index_t m_SPfail;

    // Number of iterations and the tolerance for the singular point test
    index_t m_SPTestIt;
    T m_SPTestTol;

    // Singular point computation tolerances
    T m_SPCompTolE; // extended iterations
    T m_SPCompTolB; // bisection method

    // Extended Newton step: bordered direct solve (false: block elimination)
    bool m_SPBordered;
    // Relative finite-difference step r (0: use the absolute step m_SPFDStep)
    T m_SPFDStepRel;
    // Absolute finite-difference step
    T m_SPFDStep;
    // Divergence guard of the extended iterations
    bool m_SPGuard;
    // True if the divergence guard stopped the last extended solve
    bool m_SPDiverged;

    // Legacy branch switch parameter: the kick is |phi|/m_tau
    T m_tau;

    // Normal-form branch switch (see switchBranch)
    /// True between a converged extended solve of computeSingularPoint and the next switchBranch or accepted step
    bool m_SPLocated;
    /// True from a normal-form switch to the first accepted step after it
    bool m_BSPending;
    /// Option "BranchSwitchNormalForm"
    bool m_BSNormalForm;
    /// True if the seed is also given to the driver as first-step predictor
    bool m_BSSlot;
    /// 0 none or legacy, 1 pitchfork, 2 transcritical, 3 seed along the null vector
    index_t m_BSType;
    /// 1 pitchfork or 2 transcritical: the classification of the stored normal form (\a m_BSType is 3 while a seed falls back to the null vector)
    index_t m_BSTypeNF;
    /// Option "BranchSwitchDirection"
    index_t m_BSDirection;
    /// Half (+1 or -1) of the new branch that the seed in use follows, see \a switchBranchSide
    index_t m_BSSide;
    /// Post-switch check: +1 left the fundamental branch, -1 returned to it, 0 not made
    index_t m_BSCheck;
    /// Options "BranchSwitchAmpFactor", "BranchSwitchFDStepRelative", "BranchSwitchTol", "BranchSwitchFoldTol", "BranchSwitchCheckRatio"
    T m_BSAmpFactor, m_BSFDStepRel, m_BSTol, m_BSFoldTol, m_BSCheckRatio;
    /// Normal-form coefficients: a = |psi^T F|/(|psi||F|), b11, b20, b30, a02, and the zeta component c0 of Psi01 taken from the incoming branch
    T m_BSa, m_BSb11, m_BSb20, m_BSb30, m_BSa02, m_BSc0;
    /// b11 formed with the tangent of the fundamental branch before its zeta component is aligned with the incoming chord (the fold test)
    T m_BSb11u;
    /// Length (tangent norm) of the last accepted increment before the located point, 0 if unknown
    T m_BSStepLen;
    /// Load of the point, predicted ratio |zeta^T DU|/|DU| of the seed, magnitude norm at the point
    T m_BSLstar, m_BSRatioPred, m_BSXhat;
    /// Right null vector zeta (psi^T zeta = 1, zeta^T solutionV() > 0), left null vector psi, tangent Psi01 of the fundamental branch
    gsVector<T> m_BSzeta, m_BSpsi, m_BSpsi01;
    /// The point (exported) at which the switch was made, and the seed (DU, DL) of the present length
    gsVector<T> m_BSUstar, m_BSDeltaU;
    T m_BSDeltaL;

protected:

    /// Problem built from the legacy operators (legacy constructors)
    gsContinuationProblem<T>                  m_ownProblem;
    /// State space owned by the legacy constructors
    memory::unique_ptr<gsVectorStateSpace<T> > m_ownSpace;
    /// The problem the driver works on: \a m_ownProblem or the caller's
    gsContinuationProblem<T> *                m_problem;
    /// The state space the driver works on: \a m_ownSpace or the caller's
    gsStateSpace<T> *                         m_space;
    /// The driver, built on \a m_problem and \a m_space
    memory::unique_ptr<gsContinuationDriver<T> > m_driver;
    /// The installed path constraint; null until \a setConstraint is called
    typename gsPathConstraint<T>::Ptr         m_constraint;
    /// True if the driver configuration changed since its last setup()
    bool                                      m_driverDirty;
    /// True if \a m_Uprev, \a m_Lprev hold a previous solution
    bool                                      m_prevKnown;
    /// Number of accepted steps since \a initialize
    index_t                                   m_numAccepted;
    /// Callback of \a onStepAccepted
    std::function<void(index_t, T)>           m_onAccepted;

private:

    gsALMBase(const gsALMBase &);
    gsALMBase & operator=(const gsALMBase &);

    /// Builds the owned state space and problem from the legacy operators
    void _constructOwned(const gsVector<T> & Force);
    /// Initialises the members, builds the driver and its observer
    void _initMembers(bool readOptions);
    /// Maps the options to the driver, called at the end of \a getOptions
    void _configureDriver();
    /// One step
    gsStatus _stepDriver();
    /// Driver-mode part of \a initialize
    void _initializeDriver();
    /// Re-reads the solution mirror \a m_U from the state space
    void _refreshMirror();
    /// True if the state space is copyable and exports a vector of the tangent size
    bool _vectorLike() const;
    /// Imports \a m_U, \a m_L into the state space and the driver; false if the state space refuses \a m_U
    bool _importMirror();
    /// Writes the step history (\a DU, \a DL, previous length) into the driver
    void _setHistory(const gsVector<T> & DU, T DL);
    /// Sets the history from the mirrors: present minus previous solution, or cleared if the latter is unknown
    void _setHistoryFromMirror();
    /// Keeps the step size of a valid history equal to the previous controller length
    void _syncHistoryStep();
    /// Legacy switch: the kick |phi|/m_tau along the eigenvector, committed, history cleared
    void _switchBranchLegacy();
    /// Normal-form switch at the point just located, see \a switchBranch; false
    /// (nothing changed that the legacy switch reads, \a why holds the reason)
    /// if it does not apply
    bool _switchBranchNormalForm(std::string & why);
    /// Computes the seed of the normal-form switch for the present step length
    /// and writes it to the step history (and the first-step predictor of the
    /// driver if \a m_BSSlot); false if it cannot be formed
    bool _seedBranchSwitch();
    /// Post-switch check of the first accepted step, sets \a m_BSCheck
    void _checkBranchSwitch();
    /// Ends the pending seed of a normal-form switch, also in the driver
    void _dropBranchSeed() { m_BSPending = false; m_driver->clearFirstStepPredictor(); }
    /// K at the exported point \a P and the load \a L, not factorized; false if the evaluation fails
    bool _jacobianAt(const gsVector<T> & P, T L, gsSparseMatrix<T> & K);
    /// Evaluates the residual (legacy sign) or Jacobian at \a U through the state space
    bool _evaluateAt(const gsVector<T> & U, T L, gsVector<T> * R, gsSparseMatrix<T> * K);
    /// Exported point m_U (+) c, or (m_U (+) c) (+) s*w when w is given, built through the state space
    /// (importCommitted(m_U), apply(c,1)[, apply(*w,s)], exportWorking); throws 2 if the space refuses. O(export size).
    void _chartPoint(const gsVector<T> & c, gsVector<T> & P, const gsVector<T> * w = NULL, T s = T(0));
    /// K <- pull-back of a Jacobian assembled at m_U (+) d to the chart at m_U (chartJacobian with the working state m_U); identity if m_chartIdentity
    void _chartPullBack(const gsVector<T> & d, gsSparseMatrix<T> & K);
    /// w <- push-forward of the chart vector v at m_U (+) d (tangentMap with the working state m_U); w may alias v; w = v if m_chartIdentity
    void _chartPushForward(const gsVector<T> & d, const gsVector<T> & v, gsVector<T> & w);
    /// Solves the bordered (2n+1) system of an extended Newton step with the
    /// pulled-back tangent \a K, the finite-difference matrix \a B, the
    /// eigenvector \a phi, \a m_forcing and \a m_resVec; the solution is stored
    /// in \a m_deltaU, \a m_deltaV and \a m_deltaL. Throws 3 if the factorization fails.
    void _borderedStep(const gsSparseMatrix<T> & K, const gsSparseMatrix<T> & B, const gsVector<T> & phi);
    /// Prints the verbose output of a driver event
    void _observe(const gsStepEvent<T> & ev) const;
    /// Stability of the point just accepted: \a _stabilityAtCommitted, or
    /// \a computeStability(false) on the last tangent with the method Nothing
    void _stabilityAfterStep();
    /// Stability at the committed point after an external \a setSolution:
    /// \a _stabilityAtCommitted, stored as current and previous stability
    void _stabilityAtSolution();
    /// Assembles and factorizes the tangent at the committed point through the
    /// driver (reused by the next predictor), stores it in \a m_jacMat and sets
    /// the stability from the LDL^T pivots (Determinant) or from \a m_jacMat
    /// (otherwise); false if the assembly or the analysis fails
    bool _stabilityAtCommitted();

    /// True while the bisection of \a computeSingularPoint makes its trial steps
    bool                                      m_inBisection;
    /// True when the state space lacks chartJacobian or tangentMap and exports vectors of the tangent size: both are taken as the identity
    bool                                      m_chartIdentity;
};


} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsALMBase.hpp)
#endif
