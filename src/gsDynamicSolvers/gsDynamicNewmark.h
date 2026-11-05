 /** @file gsDynamicNewmark.h

    @brief Class to perform time integration of second-order structural dynamics systems using Newmark's method

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)

    TODO (June 2023):
    *    Change inputs to const references!
*/

#pragma once
#include <gsCore/gsLinearAlgebra.h>

#include <gsStructuralAnalysis/src/gsDynamicSolvers/gsDynamicBase.h>
#include <gsIO/gsOptionList.h>

namespace gismo
{

/**
    @brief Newmark time integration of \f$M\ddot U + C\dot U + F_{int}(U) = F_{ext}(t)\f$.

    \tparam T   coefficient type
    \tparam _NL false: linear problem, one linear solve per step with the
                predictor-corrector form; true: nonlinear problem, Newton
                iteration on the acceleration.

    <b>Scheme (nonlinear case).</b> Newmark's method is the case
    \f$\alpha_m=\alpha_f=0\f$ of the generalized-\f$\alpha\f$ scheme of
    gsTimeDriver, with \f$\beta\f$ = option <tt>alpha</tt> and \f$\gamma\f$ =
    option <tt>delta</tt>:
    \f[ U_1 = U_0 + h V_0 + h^2\big((\tfrac12-\beta)A_0+\beta A_1\big),\quad
        V_1 = V_0 + h\big((1-\gamma)A_0+\gamma A_1\big), \f]
    with \f$A_1\f$ solved from \f$M A_1 + C V_1 = F_{ext}(t_1) - F_{int}(U_1)\f$
    by Newton's method started at \f$A_1=0\f$. The iteration matrix is
    \f$M + \gamma h C + \beta h^2 K\f$. The nonlinear step runs on a
    gsTimeDriver built locally on every call (state space, problem, driver
    and convergence tree are locals); the stateful step(dt) and the const
    step(t,dt,U,V,A) share this one code path and are bitwise identical.

    <b>Options.</b> <tt>alpha</tt> is \f$\beta\f$ and must be positive and
    finite in the nonlinear case (\f$\beta=0\f$, explicit Newmark, is not
    supported); <tt>delta</tt> is \f$\gamma\f$ and must be finite. Otherwise
    the step returns gsStatus::OtherError before any operator call.
    <tt>TolF</tt> and <tt>TolU</tt> are the tolerances of the converged
    test \f$\|R\|/\|R_0\|<\f$ TolF and \f$\|\delta A\|/\|A\|<\f$ TolU (at
    least one update is applied); <tt>MaxIter</tt> is the maximum number of
    updates (negative values act as 0). <tt>Quasi</tt> with
    <tt>QuasiIterations</tt> \f$q\f$ refreshes C and K only at updates
    \f$i=0,q,2q,\dots\f$; \f$q\le0\f$ means "once per step". <tt>Solver</tt>
    names the sparse solver, used as for a symmetric iteration matrix: a
    non-symmetric damping or tangent needs an LU solver. An unknown name
    throws. <tt>Verbose</tt> prints one row per update.

    <b>Residual.</b> The residual \f$F_{ext}-F_{int}\f$ is evaluated with the
    damping force \f$C(U)V\f$ at the current iterate, so a converged step
    satisfies \f$MA+C(U)V=R(U,t_1)\f$ at the accepted state. The mass is
    evaluated once per step at \f$t+dt\f$.

    <b>Failure contract.</b> The nonlinear step returns a status other than
    gsStatus::Success when an operator fails (AssemblyError), a factorization
    or solve fails (SolverError), the iteration limit is reached
    (NotConverged), or dt is not finite and positive, or the sizes of U, V, A
    differ, or an option is out of range (OtherError). Then U, V, A (and, for
    the stateful step, the time) are unchanged. numIterations() reports the
    updates applied.

    <b>Cost.</b> Per step, on top of the iterations: O(n) for the state
    space, one driver and a few small gate objects, one sparse-solver
    creation, one copy of M per evaluation and one damping call per
    evaluation. <b>Thread safety.</b> No state is shared between calls except
    the diagnostic numIterations().

    The linear case (<tt>_NL=false</tt>) is the predictor-corrector Newmark
    method with one linear solve and no failure guarantee.

    \ingroup gsStructuralAnalysis
*/
template <class T, bool _NL>
class gsDynamicNewmark : public gsDynamicBase<T>
{
    typedef gsDynamicBase<T> Base;

protected:

    typedef typename gsStructuralAnalysisOps<T>::Force_t     Force_t;
    typedef typename gsStructuralAnalysisOps<T>::TForce_t    TForce_t;
    typedef typename gsStructuralAnalysisOps<T>::Residual_t  Residual_t;
    typedef typename gsStructuralAnalysisOps<T>::TResidual_t TResidual_t;
    typedef typename gsStructuralAnalysisOps<T>::Mass_t      Mass_t;
    typedef typename gsStructuralAnalysisOps<T>::TMass_t     TMass_t;
    typedef typename gsStructuralAnalysisOps<T>::Damping_t   Damping_t;
    typedef typename gsStructuralAnalysisOps<T>::TDamping_t  TDamping_t;
    typedef typename gsStructuralAnalysisOps<T>::Stiffness_t Stiffness_t;
    typedef typename gsStructuralAnalysisOps<T>::Jacobian_t  Jacobian_t;
    typedef typename gsStructuralAnalysisOps<T>::TJacobian_t TJacobian_t;

public:

    virtual ~gsDynamicNewmark() {};

    /// Constructor
    gsDynamicNewmark(
                    const Mass_t        & Mass,
                    const Damping_t     & Damping,
                    const Stiffness_t   & Stiffness,
                    const Force_t       & Force
                )
    :
    Base(Mass,Damping,Stiffness,Force)
    {
        this->defaultOptions();
    }

    /// Constructor
    gsDynamicNewmark(
                    const Mass_t        & Mass,
                    const Damping_t     & Damping,
                    const Stiffness_t   & Stiffness,
                    const TForce_t      & TForce
                )
    :
    Base(Mass,Damping,Stiffness,TForce)
    {
        this->defaultOptions();
    }

    /// Constructor
    gsDynamicNewmark(
                    const Mass_t        & Mass,
                    const Damping_t     & Damping,
                    const Jacobian_t    & Jacobian,
                    const Residual_t    & Residual
                )
    :
    Base(Mass,Damping,Jacobian,Residual)
    {
        this->defaultOptions();
    }

    /// Constructor
    gsDynamicNewmark(
                    const Mass_t        & Mass,
                    const Damping_t     & Damping,
                    const Jacobian_t    & Jacobian,
                    const TResidual_t   & TResidual
                )
    :
    Base(Mass,Damping,Jacobian,TResidual)
    {
        this->defaultOptions();
    }

    /// Constructor
    gsDynamicNewmark(
                    const Mass_t        & Mass,
                    const Damping_t     & Damping,
                    const TJacobian_t   & TJacobian,
                    const TResidual_t   & TResidual
                )
    :
    Base(Mass,Damping,TJacobian,TResidual)
    {
        this->defaultOptions();
    }

    /// Constructor
    gsDynamicNewmark(
                    const TMass_t       & TMass,
                    const TDamping_t    & TDamping,
                    const TJacobian_t   & TJacobian,
                    const TResidual_t   & TResidual
                )
    :
    Base(TMass,TDamping,TJacobian,TResidual)
    {
        this->defaultOptions();
    }

    /// Set default options
    virtual void defaultOptions() override;

// General functions
protected:

    gsStatus _step(const T t, const T dt, gsVector<T> & U, gsVector<T> & V, gsVector<T> & A) const override;

    void _initOutput() const;
    void _stepOutput(const index_t it, const T resnorm, const T updatenorm) const;

    gsSparseMatrix<T> m_sysmat;

    using Base::_computeForce;
    using Base::_computeResidual;
    using Base::_computeMass;
    using Base::_computeMassInverse;
    using Base::_computeDamping;
    using Base::_computeJacobian;

protected:

    using Base::m_solver;

    using Base::m_numIterations;

    using Base::m_options;


private:
    template <bool _nonlinear>
    typename std::enable_if<(_nonlinear==false), gsStatus>::type 
    _step_impl(const T t, const T dt, gsVector<T> & U, gsVector<T> & V, gsVector<T> & A) const;

    template <bool _nonlinear>
    typename std::enable_if<(_nonlinear==true), gsStatus>::type 
    _step_impl(const T t, const T dt, gsVector<T> & U, gsVector<T> & V, gsVector<T> & A) const;
};

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsDynamicNewmark.hpp)
#endif
