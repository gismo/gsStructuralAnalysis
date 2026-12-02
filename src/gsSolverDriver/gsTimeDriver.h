 /** @file gsTimeDriver.h

    @brief Generalized-alpha time integration of the solver driver: a stateful
    step and a pure step over a gsStateSpace and a gsDynamicProblem.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)
*/

#pragma once
#include <functional>
#include <string>
#include <vector>

#include <gsCore/gsLinearAlgebra.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsSolverDriverTypes.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsStateSpace.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsContinuationProblem.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsConvergenceTest.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsTangentSolver.h>

namespace gismo
{

/**
   @brief Generalized-\f$\alpha\f$ time driver: advances
   \f$M\ddot U + F_d(U,\dot U) + F_{int}(U) = F_{ext}(t)\f$ one time step at
   a time over a gsStateSpace and a gsDynamicProblem.

   <b>Scheme.</b> Arnold and Bruls, "Generalized-alpha time integration
   method for flexible multibody systems", Multibody Syst. Dyn. 2007, in the
   form of gsCosseratRodDynamicSolver (optional/gsCosseratRod). Per time level four tangent-size
   vectors are kept: \f$U\f$ (in the state space), the velocity \f$V\f$, the
   physical acceleration \f$A\f$ (what satisfies the equation of motion) and
   the algorithmic acceleration \f$\bar A\f$ of the recurrence. For a step
   \f$t_n \to t_1 = t_n + h\f$ with the parameters
   \f$(\alpha_m,\alpha_f,\beta,\gamma)\f$:
   \f[
     (1-\alpha_m)\bar A_{n+1} + \alpha_m \bar A_n = (1-\alpha_f) A_{n+1} + \alpha_f A_n,
   \f]
   \f[
     \Delta q = V_n + h(\tfrac12-\beta)\bar A_n + h\beta\bar A_{n+1},\quad
     U_{n+1} = U_n \oplus h\,\Delta q,
   \f]
   \f[
     V_{n+1} = V_n + h(1-\gamma)\bar A_n + h\gamma\bar A_{n+1},
   \f]
   \f[
     r(A_{n+1}) := R(t_1) - F_d - M A_{n+1} = 0,\quad
     R(t_1) = F_{ext}(t_1) - F_{int}(U_{n+1}),
   \f]
   where \f$\oplus\f$ is gsStateSpace::apply and \f$F_d\f$ is the damping
   force (default \f$C V_{n+1}\f$).

   <b>Newton iteration.</b> The unknown is the physical acceleration
   \f$A_{n+1}\f$; \f$\bar A_{n+1}\f$ follows affinely, \f$\delta\bar A = c\,\delta A\f$
   with \f$c = (1-\alpha_f)/(1-\alpha_m)\f$. With the retraction tangent
   approximated by the identity,
   \f$-\partial r/\partial A = M + h\gamma c\,C + h^2\beta c\,K = S/\beta'\f$ with
   \f[
     S = \beta' M + \gamma' C + K,\quad
     \beta' = \frac{1-\alpha_m}{h^2\beta(1-\alpha_f)},\quad
     \gamma' = \frac{\gamma}{h\beta},
   \f]
   so one update solves \f$S y = r\f$ and sets \f$\delta A = \beta' y\f$. The
   residual is the continuation one (\f$R = F_{ext} - F_{int}\f$), so the
   update has the sign of \f$r\f$. The predictor is \f$A_1 = 0\f$,
   \f$\bar A_1 = (\alpha_f A_n - \alpha_m\bar A_n)/(1-\alpha_m)\f$, with
   \f$V\f$ and \f$\Delta q\f$ from their recurrences. At every evaluation the
   configuration is re-applied from the committed state, <tt>rollback();
   apply(Delta q, h)</tt>, so the state never accumulates the Newton updates
   additively and manifold states are retracted exactly once per evaluation.

   <b>Newmark.</b> With \f$\alpha_m = \alpha_f = 0\f$ (so \f$c = 1\f$ and the
   predictor \f$\bar A_1 = 0\f$ exactly), \f$\beta\f$ = Newmark's alpha and
   \f$\gamma\f$ = Newmark's delta, the iterates have
   \f$\bar A \equiv A\f$ and \f$S/\beta' = M + h\gamma C + h^2\beta K\f$: the
   scheme of gsDynamicNewmark, up to round-off (U is formed as
   \f$U_n \oplus h\,\Delta q\f$, and the factorized matrix is scaled by
   \f$\beta'\f$). Initialise with setAcceleration(), which sets
   \f$A = \bar A\f$. makeNewmarkGate() builds the convergence tree of
   gsDynamicNewmark.

   <b>Protocol of one attempt.</b>
   -# rollback(), reset the step context; emit StepStarted;
   -# predictor, then the first evaluation: <tt>rollback(); apply(Delta q, h)</tt>,
      <tt>residual(t_1, R, gsEvalMode::Accept)</tt>, <tt>mass(t_1, M)</tt> and the
      damping force; form \f$r\f$ into the context;
   -# gsConvergenceTest::initStep() once, then test() at iteration 0;
   -# while the test is Unconverged: when refactorizeBefore() asks, assemble
      \f$K\f$ (and \f$C\f$ when <tt>dampingForce</tt> is given), form \f$S\f$
      and factorize it; solve, update \f$A,\bar A,V,\Delta q\f$, count the update,
      re-evaluate, test, emit IterationDone;
   -# Converged: commit() (the last residual evaluation was in Accept mode),
      emit StepAccepted; any failure: rollback(), emit StepRejected.

   Time, V, A and \f$\bar A\f$ are changed only by an accepted step.

   <b>Evaluation policy.</b> At every evaluation (the predictor and after each
   update) the driver calls <tt>residual</tt> in Accept mode and <tt>mass</tt>
   at \f$t_1\f$, and: when <tt>dampingForce</tt> is given it calls it, else when
   <tt>damping</tt> is given it calls that and uses \f$F_d = C V\f$. The
   <tt>jacobian</tt> (and <tt>damping</tt>, when <tt>dampingForce</tt> is given)
   is called only when \f$S\f$ is refactorized. Without quasi-Newton a step with
   N updates therefore costs N+1 residual and N jacobian calls, and N
   factorizations. The iteration matrix is always refactorized before the first
   update of a step, because \f$S\f$ depends on \f$h\f$.

   <b>Context field use</b> (tests and observers read the context):
   <tt>lambda</tt> = \f$t_n\f$, <tt>DeltaL</tt> = <tt>stepSize</tt> = \f$h\f$;
   <tt>R</tt> = the dynamic residual \f$r\f$; <tt>DeltaU</tt> = the accumulated
   acceleration \f$A_1\f$ (the predictor is 0, so it is \f$A_{n+1}\f$ itself);
   <tt>deltaU</tt> = \f$\delta A\f$ of the latest update; <tt>K</tt> = the
   stiffness from <tt>jacobian</tt> (not \f$S\f$, so gsRoundoffFloorTest keeps its
   stiffness meaning); <tt>Kversion</tt> = the stamp of the factorized \f$S\f$;
   <tt>iteration</tt> = updates applied; <tt>step</tt> = accepted steps.
   <tt>F</tt> stays empty: the LoadNorm reference of gsRelResidualTest, and the
   predictor basis of gsRelUpdateTest (the predictor \f$A_1 = 0\f$), are
   meaningless here; use gsGuardedRelResidualTest and gsCurrentRelUpdateTest.

   <b>Stale factorizations.</b> Every factorization of \f$S\f$ gets a version
   from one driver-wide counter, shared by the stateful and the pure path.
   gsTangentSolver::factorize() reuses a factorization of the same version, so a
   counter restarting per context would reuse the factor of another step size.

   <b>Failure policy.</b> No member raises an exception. Every operation returns
   a status and fills a gsSolverReport; GISMO_ENSURE is used only in the
   constructor, setters, makeNewmarkGate() and setup(). Termination is guaranteed by setup()
   requiring a MaxIter guard in the test tree. A failed attempt rolls the state
   back and leaves the time, V, A and \f$\bar A\f$ unchanged. For a failure
   inside an attempt report.step is the number of accepted steps and
   report.iteration the updates applied at the failing operation; a failure
   before any attempt (see the last rows) leaves both at -1, except the
   failed import of the pure step, which reports step 0.

   | event | status | failedOp |
   |---|---|---|
   | residual false, or size differs from n | AssemblyError | Residual |
   | mass false | AssemblyError | Mass |
   | damping / dampingForce false | AssemblyError | Damping |
   | jacobian false | AssemblyError | Jacobian |
   | factorize false | SolverError | Factorize |
   | solve false | SolverError | Solve |
   | test tree Exhausted (iteration limit) | NotConverged | None, note "iteration limit" |
   | test tree Failed (gsDivergedTest) | NotConverged | Test, note = test name |
   | apply / commit / rollback false | OtherError | Apply / Commit / Rollback |
   | pure step: not copyable / import false / export false | OtherError | Import / Import / Export |
   | setup() not called; non-positive or non-finite time step | OtherError | None |
   | pure step: V, A or Abar of the wrong size | OtherError | None |

   <b>Complexity.</b> Per update: one residual, mass (and damping)
   evaluation, at most one jacobian assembly and one factorization, one
   triangular solve pair, O(n) vector work, and one rollback plus apply.

   <b>Thread safety.</b> The work matrices, vectors and the tangent solver are
   mutable members: a driver is used by one thread at a time, also through the
   pure step. The driver does not own the problem or the state space; both
   must outlive it. It is not copyable.

   @tparam T coefficient type

   @ingroup gsStructuralAnalysis
*/
template<class T>
class gsTimeDriver
{
public:
    /// Observer of step events; cannot fail a step
    typedef std::function<void(const gsStepEvent<T> &)> Observer_t;

    /// Non-owning: @a P and @a S must outlive the driver. Parameters
    /// \f$(0,0,\tfrac14,\tfrac12)\f$ (trapezoidal Newmark), the test is
    /// makeNewmarkGate(1e-3, 1e-6, 100), quasi-Newton off. O(1).
    gsTimeDriver(gsDynamicProblem<T> & P, gsStateSpace<T> & S);

    /// Sets \f$(\alpha_m,\alpha_f,\beta,\gamma)\f$. Requires finite values
    /// with \f$\alpha_m < 1\f$, \f$\alpha_f < 1\f$, \f$\beta > 0\f$.
    void setParameters(T alphaM, T alphaF, T beta, T gamma);

    /// Sets the parameters of the dissipative family with spectral radius
    /// @a rho at infinite frequency (Chung and Hulbert, Arnold and Bruls):
    /// \f$\alpha_m = (2\rho-1)/(\rho+1)\f$, \f$\alpha_f = \rho/(\rho+1)\f$,
    /// \f$\gamma = \tfrac12+\alpha_f-\alpha_m\f$,
    /// \f$\beta = \tfrac14(\gamma+\tfrac12)^2\f$. Requires \f$0\le\rho\le1\f$.
    void setRhoInf(T rho);

    /// \f$\alpha_m\f$. O(1).
    T alphaM() const { return m_am; }
    /// \f$\alpha_f\f$. O(1).
    T alphaF() const { return m_af; }
    /// \f$\beta\f$. O(1).
    T beta() const { return m_be; }
    /// \f$\gamma\f$. O(1).
    T gamma() const { return m_ga; }

    /// Sets the convergence-test tree; invalidates setup(). Requires a non-null pointer.
    void setTest(const typename gsConvergenceTest<T>::Ptr & t);
    /// The convergence-test tree. O(1).
    const typename gsConvergenceTest<T>::Ptr & test() const { return m_test; }

    /**
       @brief The acceptance rule of gsDynamicNewmark as a test tree.

       Builds
       <pre>
       Any( All( MinIter(1),
                 GuardedRelResidual(tolF),
                 CurrentRelUpdate(tolU) ),
            MaxIter(maxIter) )
       </pre>
       reproducing, with the dynamic residual in the context:
       - residual measure \f$\|r\|/\|r_0\|\f$ with \f$r_0\f$ the residual at the
         predictor (1 when it is exactly 0), strictly against tolF;
       - update measure \f$\|\delta A\|/\|A\|\f$ (\f$\|\delta A\|\f$ when
         \f$A = 0\f$), strictly against tolU;
       - no acceptance at the predictor;
       - <tt>MaxIter = N</tt> gives N updates; an iterate that converges at
         update N is accepted; <tt>MaxIter = 0</tt> ends NotConverged without an update.

       Cost of one test(): O(n).
       @param[in] tolF tolerance of the relative residual
       @param[in] tolU tolerance of the relative update
       @param[in] maxIter number of updates, non-negative
    */
    static typename gsConvergenceTest<T>::Ptr makeNewmarkGate(T tolF, T tolU, index_t maxIter);

    /// Quasi-Newton: when @a quasi is true the iteration matrix is refactorized
    /// only before update i with refactorizeBefore(i, quasi, interval) true.
    /// The residual always uses the \f$C\f$ (or damping force) of its own
    /// evaluation, also in the iterations that reuse the factorization; this
    /// equals Newmark's stale \f$C\f$ whenever the damping does not depend on
    /// the state. @a interval <= 0 means "only before update 0". Default off,
    /// interval 1. O(1).
    void setQuasi(bool quasi, index_t interval);
    /// Whether quasi-Newton is on. O(1).
    bool quasi() const { return m_quasi; }
    /// The quasi-Newton refactorization interval. O(1).
    index_t quasiInterval() const { return m_quasiInterval; }

    /// Whether the iteration matrix is refactorized before update @a i
    /// (@a i updates already applied): <tt>!quasi || i == 0 || (interval > 0 &&
    /// i % interval == 0)</tt>. Newmark's 0-based rule, O(1).
    static bool refactorizeBefore(index_t i, bool quasi, index_t interval)
    { return !quasi || i == 0 || (interval > 0 && i % interval == 0); }

    /// The tangent solver (solver choice, equilibration, factorization counter). O(1).
    gsTangentSolver<T> & linearSolver() { return m_lin; }
    /// The tangent solver. O(1).
    const gsTangentSolver<T> & linearSolver() const { return m_lin; }

    /// Appends an observer; observers are called in insertion order. O(1).
    void addObserver(const Observer_t & f);
    /// Removes all observers. O(number of observers).
    void clearObservers() { m_observers.clear(); }

    /// Sets the time. O(1).
    void setTime(T t) { m_t = t; }
    /// Sets the velocity; the size must be the tangent size. O(n).
    void setVelocity(const gsVector<T> & V);
    /// Sets the physical acceleration and the algorithmic acceleration to
    /// @a A (the standard generalized-alpha initialisation); the size must be
    /// the tangent size. O(n).
    void setAcceleration(const gsVector<T> & A);
    /// Sets the algorithmic acceleration only, for restarts; the size must be
    /// the tangent size. O(n).
    void setAlgorithmicAcceleration(const gsVector<T> & Abar);

    /// Time of the last accepted step. O(1).
    T time() const { return m_t; }
    /// Velocity. O(1).
    const gsVector<T> & velocity() const { return m_V; }
    /// Physical acceleration. O(1).
    const gsVector<T> & acceleration() const { return m_A; }
    /// Algorithmic acceleration. O(1).
    const gsVector<T> & algorithmicAcceleration() const { return m_Abar; }

    /**
       @brief Checks the configuration and sizes the vectors.

       Requires (GISMO_ENSURE): the problem's residual, jacobian and mass are
       set; a test is set and its tree contains a MaxIter guard
       (gsConvergenceTest::maxIterations() >= 0); V, A and \f$\bar A\f$ are
       empty (then set to zero) or of the tangent size. The time, V, A,
       \f$\bar A\f$ and the step counter are not reset. Call it again after
       setTest().

       Cost: O(n).
    */
    bool setup();

    /// One time step of size @a dt from the current time, velocity and
    /// accelerations; no retry. Returns the status, also available in report().
    /// A non-positive or non-finite @a dt, or a missing setup(), returns
    /// OtherError without any operation call. Makes no export or import call.
    /// Cost: one attempt, see the class doc.
    gsStatus step(T dt);

    /**
       @brief Pure step: one attempt from (@a t, @a U, @a V, @a A, @a Abar)
       with step size @a dt.

       Needs a copyable state space. The committed state of the space is set
       to @a U, the attempt is run once, and on success @a U, @a V, @a A and
       @a Abar hold the state at @a t + @a dt. After a successful call the
       space's committed state is the new point; after a failed attempt it is
       the imported @a U, and @a U, @a V, @a A and @a Abar are untouched. A
       caller that shares the space with a stateful driver must re-import its
       state or use its own space. If exportWorking() fails after a converged
       attempt (failedOp Export) the space has committed the new point,
       @a U is unspecified and @a V, @a A, @a Abar are untouched. If setup()
       was not called, @a dt is invalid, a vector has the wrong size, the
       space is not copyable or importCommitted() fails, no attempt is run
       and the space is as the failed import (or the caller) left it.

       The driver's own time, velocity, accelerations, step counter, context
       and report are unchanged in every case; the factorization counter and
       the version stamp advance. The context of the attempt is local.

       @param[in] t time of the start point
       @param[in] dt time step
       @param[in,out] U state in exported coordinates
       @param[in,out] V velocity, tangent size
       @param[in,out] A physical acceleration, tangent size
       @param[in,out] Abar algorithmic acceleration, tangent size
       @param[out] report optional report

       Cost: one attempt plus O(n) for the import and export.
    */
    gsStatus step(T t, T dt, gsVector<T> & U, gsVector<T> & V, gsVector<T> & A,
                  gsVector<T> & Abar, gsSolverReport * report = NULL) const;

    /// Updates applied by the last stateful attempt (N after an iteration-limit failure). O(1).
    index_t numIterations() const { return m_ctx.iteration; }
    /// The step context of the stateful path. O(1).
    const gsStepContext<T> & context() const { return m_ctx; }
    /// Report of the last stateful call. O(1).
    const gsSolverReport & report() const { return m_ctx.report; }

private:
    gsTimeDriver(const gsTimeDriver &);
    gsTimeDriver & operator=(const gsTimeDriver &);

    gsStatus _attempt(gsStepContext<T> & ctx, T t, T h, const gsVector<T> & V,
                      const gsVector<T> & A, const gsVector<T> & Abar,
                      gsVector<T> & V1, gsVector<T> & A1, gsVector<T> & Abar1) const;
    gsStatus _fail(gsStepContext<T> & ctx, gsStatus st, gsDriverOp op, const std::string & note) const;
    void _emit(typename gsStepEvent<T>::Kind kind, const gsStepContext<T> & ctx) const;
    gsDriverOp _evaluate(gsStepContext<T> & ctx, T t1, T h, const gsVector<T> & dq,
                         const gsVector<T> & V1) const;
    gsDriverOp _tangent(gsStepContext<T> & ctx, T t1, const gsVector<T> & V1,
                        T bp, T gp) const;
    static gsStatus _statusOf(gsDriverOp op);
    static bool _notFinite(T x) { return !((x - x) == T(0)); }

    gsDynamicProblem<T> * m_P;
    gsStateSpace<T> * m_S;
    typename gsConvergenceTest<T>::Ptr m_test;
    mutable gsTangentSolver<T> m_lin;
    /// Driver-wide factorization version counter, shared by the stateful
    /// context and every context of a pure step: a context counting from zero
    /// would hand the tangent solver a version it already holds and reuse a
    /// stale factorization.
    mutable index_t m_Kstamp;
    mutable gsSparseMatrix<T> m_M, m_C, m_Smat;
    mutable gsVector<T> m_Rext, m_Fd, m_y;
    T m_am, m_af, m_be, m_ga;
    bool m_quasi;
    index_t m_quasiInterval;
    T m_t;
    gsVector<T> m_V, m_A, m_Abar;
    bool m_setup;
    std::vector<Observer_t> m_observers;
    gsStepContext<T> m_ctx;
};

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsTimeDriver.hpp)
#endif
