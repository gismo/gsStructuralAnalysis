/** @file gsDynamicNewmark.hpp

    @brief Performs the arc length method to solve a nonlinear equation system.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)
*/

#pragma once

#include <gsStructuralAnalysis/src/gsSolverDriver/gsTimeDriver.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsContinuationProblem.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsStateSpace.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsConvergenceTest.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsSolverDriverTypes.h>

namespace gismo
{

template <class T, bool _NL>
void gsDynamicNewmark<T,_NL>::defaultOptions()
{
  Base::defaultOptions();
  m_options.addReal("alpha","Beta parameter for Newmark's method, such that 0 =< 2 beta =< 1",0.25);
  m_options.addReal("delta","Beta parameter for Newmark's method, such that 0 =< gamma =< 1",0.50);
}


template <class T, bool _NL>
template <bool _nonlinear>
typename std::enable_if<(_nonlinear==false), gsStatus>::type
gsDynamicNewmark<T,_NL>::_step_impl(const T t, const T dt, gsVector<T> & U, gsVector<T> & V, gsVector<T> & A) const
{
  gsVector<T> Uold = U;
  gsVector<T> Vold = V;
  gsVector<T> Aold = A;

  gsVector<T> F;
  gsSparseMatrix<T> M, C, K;

  T alpha = m_options.getReal("alpha");
  T delta = m_options.getReal("delta");

  // Computed at t=t0+dt
  this->_computeMass(t+dt,M);
  this->_computeForce(t+dt,F);

  gsSparseMatrix<T> lhs;
  gsMatrix<T> rhs;
  // predictors
  U = Uold + dt*Vold + Aold*(0.5 - alpha)*dt*dt;
  V = Vold + Aold*(1 - delta)*dt;

  this->_computeDamping(U,t+dt,C);
  this->_computeJacobian(U,t+dt,K);

  // lhs and rhs
  lhs = M + delta*dt*C + dt*dt*alpha*K;
  rhs = F - K*U - C * V;

  this->_initOutput();
  typename gsSparseSolver<T>::uPtr solver;
  solver = gsSparseSolver<T>::get( m_options.getString("Solver") ); 
  solver->compute(lhs);

  A = solver->solve(rhs);
  V += A*delta*dt;
  U += A*alpha*dt*dt;
  
  this->_stepOutput(0,(F - K*U - M * A - C * V).norm(),U.norm());
  if (math::isinf(U.norm()) || math::isnan(U.norm()))
    return gsStatus::NotConverged;
  else
    return gsStatus::Success;
}


template <class T, bool _NL>
template <bool _nonlinear>
typename std::enable_if<(_nonlinear==true), gsStatus>::type
gsDynamicNewmark<T,_NL>::_step_impl(const T t, const T dt, gsVector<T> & U, gsVector<T> & V, gsVector<T> & A) const
{
  // Newmark is generalized-alpha with alpha_m = alpha_f = 0, beta = "alpha", gamma = "delta".
  // Everything the step mutates is local to this call; U, V, A are written by the driver on success only.
  typedef typename gsConvergenceTest<T>::Ptr Ptr;

  const T alpha = m_options.getReal("alpha");
  const T delta = m_options.getReal("delta");
  const T tolF  = m_options.getReal("TolF");
  const T tolU  = m_options.getReal("TolU");
  const index_t maxIter = (std::max)(index_t(0), m_options.getInt("MaxIter"));
  const bool quasi = m_options.getSwitch("Quasi");
  const index_t quasiIterations = m_options.getInt("QuasiIterations");
  const std::string solverName = m_options.getString("Solver");

  const index_t n = U.size();
  if (V.size()!=n || A.size()!=n)
  {
    m_numIterations = 0;
    gsWarn<<"gsDynamicNewmark: U, V and A must have the same size\n";
    return gsStatus::OtherError;
  }
  if (!(alpha>0) || !(math::abs(alpha)<std::numeric_limits<T>::infinity()) ||
      !(math::abs(delta)<std::numeric_limits<T>::infinity()))
  {
    m_numIterations = 0;
    gsWarn<<"gsDynamicNewmark: option alpha must be positive and finite for the nonlinear Newmark method\n";
    return gsStatus::OtherError;
  }

  gsVectorStateSpace<T> S(U);
  gsDynamicProblem<T>   P;
  // Mass at t+dt, evaluated once per step
  gsSparseMatrix<T>     Mstep;
  bool                  MstepValid = false;
  P.residual = [this,&S](T t1, gsVector<T> & R, gsEvalMode)        { return this->m_Tresidual(S.working(), t1, R); };
  P.jacobian = [this,&S](T t1, gsSparseMatrix<T> & K)              { return this->m_Tjacobian(S.working(), t1, K); };
  P.mass     = [this,&Mstep,&MstepValid](T t1, gsSparseMatrix<T> & M)
               {
                 if (!MstepValid)
                 {
                   if (!this->m_Tmass(t1, Mstep)) return false;
                   MstepValid = true;
                 }
                 M = Mstep;
                 return true;
               };
  // dampingForce stays empty: F_d = C(U) V with C from the same evaluation
  P.damping  = [this,&S](T t1, const gsVector<T> &, gsSparseMatrix<T> & C) { return this->m_Tdamping(S.working(), t1, C); };

  gsTimeDriver<T> drv(P, S);
  drv.setParameters(T(0), T(0), alpha, delta);

  // Same tree as gsTimeDriver<T>::makeNewmarkGate; the leaf handles feed the Verbose output
  memory::shared_ptr< gsGuardedRelResidualTest<T> > resTest(new gsGuardedRelResidualTest<T>(tolF));
  memory::shared_ptr< gsCurrentRelUpdateTest<T> >   updTest(new gsCurrentRelUpdateTest<T>(tolU));
  memory::shared_ptr< gsAllTest<T> > all(new gsAllTest<T>());
  all->add(Ptr(new gsMinIterTest<T>(1))).add(Ptr(resTest)).add(Ptr(updTest));
  memory::shared_ptr< gsAnyTest<T> > any(new gsAnyTest<T>());
  any->add(Ptr(all)).add(Ptr(new gsMaxIterTest<T>(maxIter)));
  drv.setTest(Ptr(any));
  drv.setQuasi(quasi, quasiIterations);
  drv.linearSolver().setSolver(solverName, true);

  if (m_options.getSwitch("Verbose"))
  {
    this->_initOutput();
    drv.addObserver([this,&resTest,&updTest](const gsStepEvent<T> & e)
    {
      if (e.kind == gsStepEvent<T>::IterationDone)
        this->_stepOutput(e.ctx.iteration-1, resTest->value(), updTest->value());
    });
  }
  drv.setup();

  // Abar is a separate vector: the driver returns the algorithmic acceleration in it
  gsVector<T> Abar = A;
  gsSolverReport rep;
  const gsStatus st = drv.step(t, dt, U, V, A, Abar, &rep);
  m_numIterations = (std::max)(index_t(0), rep.iteration);

  if (st == gsStatus::NotConverged && rep.failedOp == gsDriverOp::None)
    gsInfo<<"maximum iterations reached. Solution did not converge\n";
  return st;
}

template <class T, bool _NL>
gsStatus gsDynamicNewmark<T,_NL>::_step(const T t, const T dt,
                                        gsVector<T> & U, gsVector<T> & V,
                                        gsVector<T> & A) const
{
    gsStatus status = gsStatus::NotStarted;
    status = _step_impl<_NL>(t,dt,U,V,A);
    return status;
}

    
template <class T, bool _NL>
void gsDynamicNewmark<T,_NL>::_initOutput() const
{
  if (m_options.getSwitch("Verbose"))
  {
    gsInfo<<"\t";
    gsInfo<<std::setw(4)<<std::left<<"It.";
    gsInfo<<std::setw(17)<<std::left<<"|R|/|R0|";
    gsInfo<<std::setw(17)<<std::left<<"|dU|/|U0|"<<"\n";
  }
}

template <class T, bool _NL>
void gsDynamicNewmark<T,_NL>::_stepOutput(const index_t it, const T resnorm, const T updatenorm) const
{
  if (m_options.getSwitch("Verbose"))
  {
    gsInfo<<"\t";
    gsInfo<<std::setw(4)<<std::left<<it;
    gsInfo<<std::setw(17)<<std::left<<resnorm;
    gsInfo<<std::setw(17)<<std::left<<updatenorm<<"\n";
  }
}

} // namespace gismo
