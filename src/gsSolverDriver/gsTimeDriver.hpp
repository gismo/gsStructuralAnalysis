 /** @file gsTimeDriver.hpp

    @brief Implementation of the generalized-alpha time driver.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)
*/

#pragma once
#include <gsStructuralAnalysis/src/gsSolverDriver/gsTimeDriver.h>

namespace gismo
{

template<class T>
gsTimeDriver<T>::gsTimeDriver(gsDynamicProblem<T> & P, gsStateSpace<T> & S)
: m_P(&P), m_S(&S), m_Kstamp(0),
  m_am(0), m_af(0), m_be(T(0.25)), m_ga(T(0.5)),
  m_quasi(false), m_quasiInterval(1), m_t(0), m_setup(false)
{
    m_test = makeNewmarkGate(T(1e-3), T(1e-6), 100);
}

template<class T>
void gsTimeDriver<T>::setParameters(T alphaM, T alphaF, T beta, T gamma)
{
    GISMO_ENSURE(!_notFinite(alphaM) && !_notFinite(alphaF) && !_notFinite(beta) && !_notFinite(gamma),
                 "gsTimeDriver::setParameters: non-finite parameter");
    GISMO_ENSURE(alphaM < 1 && alphaF < 1,
                 "gsTimeDriver::setParameters: alphaM and alphaF must be below 1, got " << alphaM << ", " << alphaF);
    GISMO_ENSURE(beta > 0, "gsTimeDriver::setParameters: beta must be positive, got " << beta);
    m_am = alphaM;
    m_af = alphaF;
    m_be = beta;
    m_ga = gamma;
}

template<class T>
void gsTimeDriver<T>::setRhoInf(T rho)
{
    GISMO_ENSURE(rho >= 0 && rho <= 1, "gsTimeDriver::setRhoInf: rho must be in [0,1], got " << rho);
    const T am = (T(2)*rho-T(1))/(rho+T(1));
    const T af = rho/(rho+T(1));
    const T ga = T(0.5) + af - am;
    const T be = T(0.25)*(ga+T(0.5))*(ga+T(0.5));
    m_am = am;
    m_af = af;
    m_be = be;
    m_ga = ga;
}

template<class T>
void gsTimeDriver<T>::setTest(const typename gsConvergenceTest<T>::Ptr & t)
{
    GISMO_ENSURE(t, "gsTimeDriver::setTest: null convergence test");
    m_test = t;
    m_setup = false;
}

template<class T>
typename gsConvergenceTest<T>::Ptr
gsTimeDriver<T>::makeNewmarkGate(T tolF, T tolU, index_t maxIter)
{
    typedef typename gsConvergenceTest<T>::Ptr Ptr;
    GISMO_ENSURE(maxIter >= 0, "makeNewmarkGate: negative MaxIter " << maxIter);
    memory::shared_ptr< gsAllTest<T> > all(new gsAllTest<T>());
    all->add(Ptr(new gsMinIterTest<T>(1)))
        .add(Ptr(new gsGuardedRelResidualTest<T>(tolF)))
        .add(Ptr(new gsCurrentRelUpdateTest<T>(tolU)));
    memory::shared_ptr< gsAnyTest<T> > any(new gsAnyTest<T>());
    any->add(Ptr(all)).add(Ptr(new gsMaxIterTest<T>(maxIter)));
    return Ptr(any);
}

template<class T>
void gsTimeDriver<T>::setQuasi(bool quasi, index_t interval)
{
    m_quasi = quasi;
    m_quasiInterval = interval;
}

template<class T>
void gsTimeDriver<T>::addObserver(const Observer_t & f)
{
    GISMO_ENSURE(bool(f), "gsTimeDriver::addObserver: empty observer");
    m_observers.push_back(f);
}

template<class T>
void gsTimeDriver<T>::setVelocity(const gsVector<T> & V)
{
    GISMO_ENSURE(V.size() == m_S->tangentSize(), "gsTimeDriver::setVelocity: size " << V.size()
                 << " differs from the tangent size " << m_S->tangentSize());
    m_V = V;
}

template<class T>
void gsTimeDriver<T>::setAcceleration(const gsVector<T> & A)
{
    GISMO_ENSURE(A.size() == m_S->tangentSize(), "gsTimeDriver::setAcceleration: size " << A.size()
                 << " differs from the tangent size " << m_S->tangentSize());
    m_A = A;
    m_Abar = A;
}

template<class T>
void gsTimeDriver<T>::setAlgorithmicAcceleration(const gsVector<T> & Abar)
{
    GISMO_ENSURE(Abar.size() == m_S->tangentSize(), "gsTimeDriver::setAlgorithmicAcceleration: size "
                 << Abar.size() << " differs from the tangent size " << m_S->tangentSize());
    m_Abar = Abar;
}

template<class T>
bool gsTimeDriver<T>::setup()
{
    GISMO_ENSURE(bool(m_P->residual), "gsTimeDriver::setup: the problem has no residual");
    GISMO_ENSURE(bool(m_P->jacobian), "gsTimeDriver::setup: the problem has no jacobian");
    GISMO_ENSURE(bool(m_P->mass), "gsTimeDriver::setup: the problem has no mass");
    GISMO_ENSURE(m_test, "gsTimeDriver::setup: no convergence test set");
    GISMO_ENSURE(m_test->maxIterations() >= 0,
                 "gsTimeDriver::setup: the convergence test has no MaxIter guard");
    const index_t n = m_S->tangentSize();
    if (m_V.size() == 0)    m_V    = gsVector<T>::Zero(n);
    if (m_A.size() == 0)    m_A    = gsVector<T>::Zero(n);
    if (m_Abar.size() == 0) m_Abar = gsVector<T>::Zero(n);
    GISMO_ENSURE(m_V.size() == n && m_A.size() == n && m_Abar.size() == n,
                 "gsTimeDriver::setup: V, A and Abar must have the tangent size " << n);

    m_ctx.DeltaU = gsVector<T>::Zero(n);
    m_ctx.deltaU = gsVector<T>::Zero(n);
    m_setup = true;
    return true;
}

template<class T>
gsStatus gsTimeDriver<T>::_statusOf(gsDriverOp op)
{
    switch (op)
    {
    case gsDriverOp::Residual:
    case gsDriverOp::Jacobian:
    case gsDriverOp::LoadDirection:
    case gsDriverOp::Mass:
    case gsDriverOp::Damping:
        return gsStatus::AssemblyError;
    case gsDriverOp::Factorize:
    case gsDriverOp::Solve:
        return gsStatus::SolverError;
    default:
        return gsStatus::OtherError;
    }
}

template<class T>
void gsTimeDriver<T>::_emit(typename gsStepEvent<T>::Kind kind, const gsStepContext<T> & ctx) const
{
    for (size_t i = 0; i < m_observers.size(); ++i)
    {
        const gsStepEvent<T> ev(kind, ctx, *m_S);
        m_observers[i](ev);
    }
}

// The first failure of an attempt is the one reported: every failure returns
// at once, after the rollback.
template<class T>
gsStatus gsTimeDriver<T>::_fail(gsStepContext<T> & ctx, gsStatus st, gsDriverOp op,
                                const std::string & note) const
{
    ctx.report.status    = st;
    ctx.report.failedOp  = op;
    ctx.report.step      = ctx.step;
    ctx.report.iteration = ctx.iteration;
    ctx.report.note      = note;
    if (!m_S->rollback())
        ctx.report.note += note.empty() ? "rollback failed" : "; rollback failed";
    _emit(gsStepEvent<T>::StepRejected, ctx);
    return st;
}

// Re-applies the configuration from the committed state and writes the
// dynamic residual r = R - F_d - M A into ctx.R (A = ctx.DeltaU). Returns the
// failing operation, gsDriverOp::None on success.
template<class T>
gsDriverOp gsTimeDriver<T>::_evaluate(gsStepContext<T> & ctx, T t1, T h, const gsVector<T> & dq,
                                      const gsVector<T> & V1) const
{
    const index_t n = m_S->tangentSize();
    if (!m_S->rollback())
        return gsDriverOp::Rollback;
    if (!m_S->apply(dq, h))
        return gsDriverOp::Apply;
    if (!m_P->residual(t1, m_Rext, gsEvalMode::Accept) || m_Rext.size() != n)
        return gsDriverOp::Residual;
    if (!m_P->mass(t1, m_M))
        return gsDriverOp::Mass;

    ctx.R = m_Rext;
    if (m_P->dampingForce)
    {
        if (!m_P->dampingForce(t1, V1, m_Fd) || m_Fd.size() != n)
            return gsDriverOp::Damping;
        ctx.R -= m_Fd;
    }
    else if (m_P->damping)
    {
        if (!m_P->damping(t1, V1, m_C))
            return gsDriverOp::Damping;
        ctx.R.noalias() -= m_C * V1;
    }
    ctx.R.noalias() -= m_M * ctx.DeltaU;
    return gsDriverOp::None;
}

// Assembles K at the working state, forms S = bp M + gp C + K from the M and
// C of the latest evaluation and factorizes it: one factorize() per assembly,
// with a version drawn from the driver-wide counter.
template<class T>
gsDriverOp gsTimeDriver<T>::_tangent(gsStepContext<T> & ctx, T t1, const gsVector<T> & V1,
                                     T bp, T gp) const
{
    if (!m_P->jacobian(t1, ctx.K))
        return gsDriverOp::Jacobian;
    if (m_P->damping)
    {
        if (m_P->dampingForce && !m_P->damping(t1, V1, m_C))
            return gsDriverOp::Damping;
        m_Smat = bp*m_M + gp*m_C + ctx.K;
    }
    else
        m_Smat = bp*m_M + ctx.K;
    ctx.Kversion = ++m_Kstamp;
    if (!m_lin.factorize(m_Smat, ctx.Kversion))
        return gsDriverOp::Factorize;
    return gsDriverOp::None;
}

template<class T>
gsStatus gsTimeDriver<T>::_attempt(gsStepContext<T> & ctx, T t, T h, const gsVector<T> & V,
                                   const gsVector<T> & A, const gsVector<T> & Abar,
                                   gsVector<T> & V1, gsVector<T> & A1, gsVector<T> & Abar1) const
{
    const T am = m_am, af = m_af, be = m_be, ga = m_ga;
    const T bp = (T(1)-am)/(h*h*be*(T(1)-af));
    const T gp = ga/(h*be);
    const T c  = (T(1)-af)/(T(1)-am);
    const T t1 = t + h;

    ctx.resetStep();
    ctx.lambda   = t;
    ctx.DeltaL   = h;
    ctx.stepSize = h;
    if (!m_S->rollback())
    {
        ctx.report.status    = gsStatus::OtherError;
        ctx.report.failedOp  = gsDriverOp::Rollback;
        ctx.report.step      = ctx.step;
        ctx.report.iteration = ctx.iteration;
        ctx.report.note      = "rollback failed";
        _emit(gsStepEvent<T>::StepRejected, ctx);
        return gsStatus::OtherError;
    }
    _emit(gsStepEvent<T>::StepStarted, ctx);

    // Predictor: A1 = ctx.DeltaU = 0.
    Abar1 = (af*A - am*Abar)/(T(1)-am);
    V1 = V + h*(T(1)-ga)*Abar + h*ga*Abar1;
    gsVector<T> dq = V + h*(T(0.5)-be)*Abar + h*be*Abar1;
    gsVector<T> da;

    gsDriverOp op = _evaluate(ctx, t1, h, dq, V1);
    if (op != gsDriverOp::None)
        return _fail(ctx, _statusOf(op), op, "");

    m_test->initStep(ctx, *m_S);
    gsConvergenceStatus st = m_test->test(ctx, *m_S);

    // Update: S y = r, dA = bp y (r has the sign of the continuation residual).
    while (st == gsConvergenceStatus::Unconverged)
    {
        if (refactorizeBefore(ctx.iteration, m_quasi, m_quasiInterval))
        {
            op = _tangent(ctx, t1, V1, bp, gp);
            if (op != gsDriverOp::None)
                return _fail(ctx, _statusOf(op), op, "");
        }
        if (!m_lin.solve(ctx.R, m_y))
            return _fail(ctx, gsStatus::SolverError, gsDriverOp::Solve, "");

        ctx.deltaU = bp * m_y;
        ctx.DeltaU += ctx.deltaU;
        da = c * ctx.deltaU;
        Abar1 += da;
        V1    += (h*ga) * da;
        dq    += (h*be) * da;
        ++ctx.iteration;

        op = _evaluate(ctx, t1, h, dq, V1);
        if (op != gsDriverOp::None)
            return _fail(ctx, _statusOf(op), op, "");
        st = m_test->test(ctx, *m_S);
        _emit(gsStepEvent<T>::IterationDone, ctx);
    }

    if (st == gsConvergenceStatus::Exhausted)
        return _fail(ctx, gsStatus::NotConverged, gsDriverOp::None, "iteration limit");
    if (st == gsConvergenceStatus::Failed)
        return _fail(ctx, gsStatus::NotConverged, gsDriverOp::Test, m_test->name());

    // Converged: the last residual was evaluated in Accept mode at this point.
    if (!m_S->commit())
        return _fail(ctx, gsStatus::OtherError, gsDriverOp::Commit, "commit failed");
    A1 = ctx.DeltaU;
    ctx.report.status    = gsStatus::Success;
    ctx.report.failedOp  = gsDriverOp::None;
    ctx.report.step      = ctx.step;
    ctx.report.iteration = ctx.iteration;
    ctx.report.note.clear();
    _emit(gsStepEvent<T>::StepAccepted, ctx);
    ++ctx.step;
    return gsStatus::Success;
}

template<class T>
gsStatus gsTimeDriver<T>::step(T dt)
{
    m_ctx.report.reset();
    if (!m_setup)
    {
        m_ctx.report.status = gsStatus::OtherError;
        m_ctx.report.note   = "setup() not called";
        return gsStatus::OtherError;
    }
    if (_notFinite(dt) || !(dt > T(0)))
    {
        m_ctx.report.status = gsStatus::OtherError;
        m_ctx.report.note   = "time step must be positive and finite";
        return gsStatus::OtherError;
    }

    gsVector<T> V1, A1, Abar1;
    const gsStatus st = _attempt(m_ctx, m_t, dt, m_V, m_A, m_Abar, V1, A1, Abar1);
    if (st == gsStatus::Success)
    {
        m_t += dt;
        m_V.swap(V1);
        m_A.swap(A1);
        m_Abar.swap(Abar1);
    }
    return st;
}

template<class T>
gsStatus gsTimeDriver<T>::step(T t, T dt, gsVector<T> & U, gsVector<T> & V, gsVector<T> & A,
                               gsVector<T> & Abar, gsSolverReport * report) const
{
    gsSolverReport rep;
    gsStatus st;
    const index_t n = m_S->tangentSize();
    if (!m_setup)
    {
        rep.status = gsStatus::OtherError;
        rep.note   = "setup() not called";
        st = rep.status;
    }
    else if (_notFinite(dt) || !(dt > T(0)))
    {
        rep.status = gsStatus::OtherError;
        rep.note   = "time step must be positive and finite";
        st = rep.status;
    }
    else if (V.size() != n || A.size() != n || Abar.size() != n)
    {
        rep.status = gsStatus::OtherError;
        rep.note   = "V, A and Abar must have the tangent size";
        st = rep.status;
    }
    else if (!m_S->copyable())
    {
        rep.status   = gsStatus::OtherError;
        rep.failedOp = gsDriverOp::Import;
        rep.step     = 0;
        rep.note     = "pure step needs a copyable state space";
        st = rep.status;
    }
    else if (!m_S->importCommitted(U))
    {
        rep.status   = gsStatus::OtherError;
        rep.failedOp = gsDriverOp::Import;
        rep.step     = 0;
        rep.note     = "importCommitted failed";
        st = rep.status;
    }
    else
    {
        gsStepContext<T> ctx;
        ctx.DeltaU = gsVector<T>::Zero(n);
        ctx.deltaU = gsVector<T>::Zero(n);
        ctx.step   = 0;

        gsVector<T> V1, A1, Abar1;
        st = _attempt(ctx, t, dt, V, A, Abar, V1, A1, Abar1);
        rep = ctx.report;
        if (st == gsStatus::Success)
        {
            if (m_S->exportWorking(U))
            {
                V.swap(V1);
                A.swap(A1);
                Abar.swap(Abar1);
            }
            else
            {
                rep.status   = gsStatus::OtherError;
                rep.failedOp = gsDriverOp::Export;
                rep.note     = "exportWorking failed";
                st = rep.status;
            }
        }
    }
    if (report)
        *report = rep;
    return st;
}

} // namespace gismo
