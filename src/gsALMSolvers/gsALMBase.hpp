/** @file gsALMBase.hpp

    @brief Performs the arc length method to solve a nonlinear equation system.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)
*/

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <typeinfo>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMHelper.h>

namespace gismo
{

template <class T>
void gsALMBase<T>::defaultOptions()
{
    m_options.addInt ("MaxIter","Maximum number of corrector iterations per step (a negative value counts as 0)",100);
    m_options.addReal("Tol","Tolerance",1e-6);
    m_options.addReal("TolF","Tolerance",1e-3);
    m_options.addReal("TolU","Tolerance",1e-6);
    m_options.addReal("ConstraintTol","Tolerance on the normalised path-constraint residual at acceptance (|g|/s^2; load control: |DL - DL_target|/|DL_target|)",1e-6);
    m_options.addReal("Perturbation","Legacy branch switch: the state is moved by |phi|/Perturbation along the eigenvector; used when the normal-form switch does not apply",1e3);
    m_options.addSwitch("BranchSwitchNormalForm","Switch branch with the normal-form predictor at a located simple branch point; false: always the legacy switch",true);
    m_options.addReal("BranchSwitchAmpFactor","Factor multiplying the amplitude of the normal-form predictor",1);
    m_options.addInt ("BranchSwitchDirection","Half of the new branch to follow: +1 or -1 (pitchfork: sign of the amplitude along the null vector; transcritical: sign of the load increment)",1);
    m_options.addReal("BranchSwitchFDStepRelative","Relative step r>0 of the central differences of the normal-form coefficients",std::pow(std::numeric_limits<real_t>::epsilon(),real_t(0.25)));
    m_options.addReal("BranchSwitchTol","Relative tolerance of the null-vector test of the normal-form switch",1e-6);
    m_options.addReal("BranchSwitchFoldTol","Fold test of the normal-form switch: the located point is a branch point if its offset |psi^T F|/|b11| along the null vector from a point with psi^T F = 0 is at most this fraction of the length of the last accepted increment before the point (of the state magnitude if there is none)",1e-1);
    m_options.addReal("BranchSwitchCheckRatio","Ratio theta of the post-switch check: the first step must have at least theta times the predicted component along the null vector",0.1);

    m_options.addReal("Length","Arclength",1e-2);

    m_options.addSwitch("AdaptiveLength","Adaptive length",false);
    m_options.addInt ("AdaptiveIterations","Desired iterations for adaptive length",10);

    m_options.addSwitch("Quasi","Use Quasi Newton method",false);
    m_options.addInt ("QuasiIterations","Number of iterations for quasi newton method",-1);

    m_options.addInt ("BifurcationMethod","Bifurcation Identification based on: -1: nothing, 0: Determinant;  1: Eigenvalue",bifmethod::Eigenvalue);

    m_options.addInt ("SingularPointFailure","What to do when the extended iterations of a singular point do not converge?: 0 = Keep the start point; 1 = Keep the last iterate (and switch branch if requested). A diverged iteration always keeps the start point if SingularPointDivergenceGuard is on",SPfail::With);
    m_options.addReal("SingularPointTestTol", "Detection tolerance for singular points. Product of the mode shape and the forcing should be below this tolerance", 1e-6);
    m_options.addInt ("SingularPointTestIt" , "Number of iterations of the power method for the singular point test",5);

    m_options.addReal("SingularPointComputeTolE", "Tolerance for the extended iterations to compute a bifurcation point", 1e-10);
    m_options.addReal("SingularPointComputeTolB", "Tolerance for the bisection iterations to compute a bifurcation point. If tol = 0, no bi-section method is used.", 0);
    m_options.addSwitch("SingularPointBordered", "Solve each extended Newton step as one sparse LU of the bordered (2n+1) system; false: block elimination with the tangent factorization", true);
    m_options.addReal("SingularPointFDStepRelative", "r > 0: finite-difference step eps = r*max(1,|xhat|)/|phi| with xhat the state-space magnitude of the evaluated point; 0: the absolute step SingularPointFDStep", std::sqrt(std::numeric_limits<real_t>::epsilon()));
    m_options.addReal("SingularPointFDStep", "Absolute finite-difference step, used when SingularPointFDStepRelative is 0", 1e-8);
    m_options.addSwitch("SingularPointDivergenceGuard", "Restore the start point and report failure when the extended iteration diverges (see computeSingularPoint)", true);

    m_options.addString("Solver","Sparse linear solver", "SimplicialLDLT");

    m_options.addSwitch ("Verbose","Verbose output",false);

    m_options.addReal("Relaxation","Set Relaxation factor alpha",1.0);

}

template <class T>
void gsALMBase<T>::getOptions()
{
    m_maxIterations       = (std::max)(index_t(0), m_options.getInt ("MaxIter"));
    m_tolerance           = m_options.getReal("Tol");
    m_toleranceF          = m_options.getReal("TolF");
    m_toleranceU          = m_options.getReal("TolU");
    m_toleranceC          = m_options.getReal("ConstraintTol");

    m_tau                 = m_options.getReal("Perturbation");

    m_adaptiveLength      = m_options.getSwitch("AdaptiveLength");
    m_desiredIterations   = m_options.getInt ("AdaptiveIterations");

    m_quasiNewton         = m_options.getSwitch("Quasi");
    m_quasiNewtonInterval = m_options.getInt ("QuasiIterations");

    m_bifurcationMethod   = m_options.getInt ("BifurcationMethod");
    if (m_bifurcationMethod!=bifmethod::Nothing && m_bifurcationMethod!=bifmethod::Determinant && m_bifurcationMethod!=bifmethod::Eigenvalue)
        GISMO_ERROR("Unknown BifurcationMethod "<<m_bifurcationMethod<<"; use -1 (nothing), 0 (determinant) or 1 (eigenvalue).");
    m_solver = gsSparseSolver<T>::get( m_options.getString("Solver") );
    if  (!dynamic_cast<typename gsSparseSolver<T>::SimplicialLDLT*>(m_solver.get()) && m_bifurcationMethod==bifmethod::Determinant)
    {
        gsWarn<<"Determinant method cannot be used with solvers other than LDLT. Bifurcation method will be set to 'Eigenvalue'.\n";
        m_bifurcationMethod = bifmethod::Eigenvalue;
    }

    m_verbose             = m_options.getSwitch ("Verbose");
    m_relax               = m_options.getReal("Relaxation");

    m_arcLength = m_arcLength_prev = m_arcLength_ori = m_options.getReal("Length");

    m_SPfail = m_options.getInt ("SingularPointFailure");
    m_SPTestTol = m_options.getReal("SingularPointTestTol");
    m_SPTestIt  = m_options.getInt ("SingularPointTestIt");

    m_SPCompTolE = m_options.getReal("SingularPointComputeTolE");
    m_SPCompTolB = m_options.getReal("SingularPointComputeTolB");

    m_SPBordered = m_options.getSwitch("SingularPointBordered");
    m_SPFDStepRel = m_options.getReal("SingularPointFDStepRelative");
    if (m_SPFDStepRel < 0)
        GISMO_ERROR("SingularPointFDStepRelative must be non-negative, got "<<m_SPFDStepRel<<".");
    m_SPFDStep = m_options.getReal("SingularPointFDStep");
    if (!(m_SPFDStep > 0))
        GISMO_ERROR("SingularPointFDStep must be positive, got "<<m_SPFDStep<<".");
    m_SPGuard = m_options.getSwitch("SingularPointDivergenceGuard");

    m_BSNormalForm = m_options.getSwitch("BranchSwitchNormalForm");
    m_BSAmpFactor  = m_options.getReal("BranchSwitchAmpFactor");
    m_BSDirection  = m_options.getInt ("BranchSwitchDirection");
    if (m_BSDirection != 1 && m_BSDirection != -1)
        GISMO_ERROR("BranchSwitchDirection must be +1 or -1, got "<<m_BSDirection<<".");
    m_BSFDStepRel  = m_options.getReal("BranchSwitchFDStepRelative");
    if (!(m_BSFDStepRel > 0))
        GISMO_ERROR("BranchSwitchFDStepRelative must be positive, got "<<m_BSFDStepRel<<".");
    m_BSTol        = m_options.getReal("BranchSwitchTol");
    m_BSFoldTol    = m_options.getReal("BranchSwitchFoldTol");
    m_BSCheckRatio = m_options.getReal("BranchSwitchCheckRatio");

    this->_configureDriver();
}

template <class T>
void gsALMBase<T>::init(bool stability)
{
  if (stability && !m_constraint)
  {
    gsWarn<<"gsALMBase::initialize: no path constraint is installed; the stability is not computed.\n";
    m_stability = m_stabilityPrev = 0;
  }
  else if (stability)
  {
    this->_computeStability(m_U);
    m_stability = this->stability(); // requires Jabobian!!
    m_stabilityPrev = m_stability;
  }
  else
    m_stability = m_stabilityPrev = 0;
}

template <class T>
void gsALMBase<T>::computeLength()
{
  // Adaptive arc length: dl_{n+1} = dl_n * clamp(N_desired / N_n, 1/2, 2), N_n the
  // corrector iterations of the last converged step. N_n == 0 (no step yet, e.g.
  // resetLength() on a fresh solver) carries no information: keep the length.
  T fac = (m_numIterations > 0)
        ? static_cast<T>(m_desiredIterations) / static_cast<T>(m_numIterations)
        : T(1);
  if (fac < 0.5)
    fac = 0.5;
  else if (fac > 2.0)
    fac = 2.0;

  m_arcLength_prev = m_arcLength;
  m_arcLength = m_arcLength*fac;
}

template <class T>
T gsALMBase<T>::reduceLength(T fac)
{
  m_arcLength *= fac;
  m_driver->controller().reduceLength(fac);
  if (m_constraint)
    m_arcLength = m_driver->controller().length();
  return m_arcLength;
}

template <class T>
T gsALMBase<T>::resetLength()
{
  m_arcLength = m_arcLength_prev = m_arcLength_ori;
  if (m_adaptiveLength)
    computeLength();
  m_driver->controller().resetLength(m_numIterations);
  if (m_constraint)
  {
    m_arcLength      = m_driver->controller().length();
    m_arcLength_prev = m_driver->controller().previousLength();
    this->_syncHistoryStep();
  }
  return m_arcLength;
}

template <class T>
T gsALMBase<T>::getLength()
{
  return m_constraint ? m_driver->controller().length() : m_arcLength;
}

template <class T>
void gsALMBase<T>::setLength(T length)
{
  m_options.setReal("Length",length);
  m_arcLength = m_arcLength_prev = m_arcLength_ori = m_options.getReal("Length");
  m_driver->controller().setLength(m_arcLength);
  this->_syncHistoryStep();
}

template <class T>
void gsALMBase<T>::setLength(T length, bool adaptive)
{
  this->setLength(length);
  m_adaptiveLength = adaptive;
  m_desiredIterations = 10; // number of desired iterations defaults to 10
  m_driver->controller().setAdaptive(m_adaptiveLength, m_desiredIterations);
}

template <class T>
void gsALMBase<T>::setLength(T length, bool adaptive, index_t iterations)
{
  this->setLength(length);
  m_adaptiveLength = adaptive;
  m_desiredIterations = iterations;
  m_driver->controller().setAdaptive(m_adaptiveLength, m_desiredIterations);
}

template <class T>
void gsALMBase<T>::setLength(T length, index_t iterations)
{
  this->setLength(length);
  m_adaptiveLength = true;
  m_desiredIterations = iterations;
  m_driver->controller().setAdaptive(m_adaptiveLength, m_desiredIterations);
}

template <class T>
gsVector<T> gsALMBase<T>::computeResidual(const gsVector<T> & U, const T & L)
{
  gsVector<T> resVec;
  if (m_residualFun)
  {
    if (!m_residualFun(U, L, resVec))
      throw 2;
  }
  else if (!this->_evaluateAt(U, L, &resVec, NULL))
    throw 2;
  return resVec;
}

template <class T>
void gsALMBase<T>::computeResidual()
{
  m_resVec = this->computeResidual(m_U + m_DeltaU, m_L + m_DeltaL);
}

template <class T>
void gsALMBase<T>::computeResidualNorms(bool first)
{
  if (first) // then define the residual
  {
    // m_basisResidualF = m_resVec.norm();
    m_basisResidualF = ((m_L+m_DeltaL) * m_forcing).norm();
    m_basisResidualU = m_DeltaU.norm();

    // m_residueF = m_resVec.norm() / (((m_L+m_DeltaL) * m_forcing).norm());
    m_residueF = m_resVec.norm() / (((m_L+m_DeltaL) * m_forcing).norm());
    m_residueU = m_deltaU.norm()/m_DeltaU.norm();
    // m_residueU = m_basisResidualU;
    m_residueL = m_DeltaL;
  }
  else
  {
    // m_residueF = m_resVec.norm() / (((m_L+m_DeltaL) * m_forcing).norm());
    m_residueF = m_resVec.norm() / m_basisResidualF;
    m_residueU = m_deltaU.norm() / m_basisResidualU;
    m_residueL = m_deltaL / m_DeltaL;
  }
  // gsInfo<<"m_DeltaU = "<<m_DeltaU.norm()
  //       <<"\t m_deltaU = "<<m_deltaU.norm()
  //       <<"\t m_deltaUbar = "<<m_deltaUbar.norm()
  //       <<"\t m_deltaUt = "<<m_deltaUt.norm()<<"\n";
  // gsInfo<<"m_resVec.norm() = "<<m_resVec.norm()
  //       <<"\t ((m_L+m_DeltaL) * m_forcing).norm() = "<<((m_L+m_DeltaL) * m_forcing).norm()
  //       <<"\t m_deltaU.norm() = "<<m_deltaUbar.norm()
  //       <<"\t m_basisResidualU = "<<m_basisResidualU
  //       <<"\t m_deltaL = "<<m_deltaL
  //       <<"\t m_DeltaL = "<<m_DeltaL<<"\n";

}

template <class T>
void gsALMBase<T>::factorizeMatrix(const gsSparseMatrix<T> & M)
{
  m_solver->compute(M);
  if (m_solver->info()!=gsEigen::ComputationInfo::Success)
  {
    gsInfo<<"Solver error with code "<<m_solver->info()<<". See Eigen documentation on ComputationInfo \n"
                                                                  <<gsEigen::ComputationInfo::Success<<": Success"<<"\n"
                                                                  <<gsEigen::ComputationInfo::NumericalIssue<<": NumericalIssue"<<"\n"
                                                                  <<gsEigen::ComputationInfo::NoConvergence<<": NoConvergence"<<"\n"
                                                                  <<gsEigen::ComputationInfo::InvalidInput<<": InvalidInput"<<"\n";
    throw 3;
  }
}

template <class T>
gsVector<T> gsALMBase<T>::solveSystem(const gsVector<T> & F)
{
  try
  {
    return m_solver->solve(F);
  }
  catch (...)
  {
    throw 3;
  }
}

template <class T>
gsSparseMatrix<T> gsALMBase<T>::_computeJacobian(const gsVector<T> & U, const gsVector<T> & deltaU)
{
  return this->_computeJacobianAt(U, deltaU, m_L + m_DeltaL);
}

template <class T>
gsSparseMatrix<T> gsALMBase<T>::_computeJacobianAt(const gsVector<T> & U, const gsVector<T> & deltaU, T L)
{
  // Compute Jacobian
  gsSparseMatrix<T> m;
  m_note += "J";
  const bool ok = m_djacobian ? m_djacobian(U,deltaU,m)
                              : this->_evaluateAt(U, L, NULL, &m);
  if (!ok)
    throw 2;
  this->factorizeMatrix(m);
  return m;
}

template <class T>
gsSparseMatrix<T> gsALMBase<T>::computeJacobian(const gsVector<T> & U, const gsVector<T> & deltaU)
{
  return this->_computeJacobian(U,deltaU);
}

template <class T>
gsSparseMatrix<T> gsALMBase<T>::computeJacobian(const gsVector<T> & U)
{
  gsVector<T> DeltaU(U.rows());
  DeltaU.setZero();
  return this->computeJacobian(U,DeltaU);
}

template <class T>
gsSparseMatrix<T> gsALMBase<T>::computeJacobian()
{
  // Compute Jacobian
  if (m_deltaU.rows() == 0)
    m_deltaU = gsVector<T>::Zero(m_DeltaU.rows());
  return this->computeJacobian(m_U + m_DeltaU, m_deltaU);
}

template <class T>
void gsALMBase<T>::computeUbar()
{
  m_deltaUbar = this->solveSystem(-m_resVec);
}

template <class T>
void gsALMBase<T>::computeUt()
{
  m_deltaUt = this->solveSystem(m_forcing);
}

template <class T>
gsStatus gsALMBase<T>::step()
{
  return this->_stepDriver();
}

// ------------------------------------------------------------------------------------------------------------
// ---------------------------------------Driver mode----------------------------------------------------------
// ------------------------------------------------------------------------------------------------------------

template <class T>
void gsALMBase<T>::_constructOwned(const gsVector<T> & Force)
{
  m_ownSpace.reset(new gsVectorStateSpace<T>(Force.size()));
  m_ownProblem.F = Force;

  // The legacy ALResidual_t is F_int - lambda*F; the driver needs
  // R = lambda*F - F_int = -ALResidual. The negation is exact.
  m_ownProblem.residual = [this](T l, gsVector<T> & R, gsEvalMode /*mode*/) -> bool
  {
    if (!m_residualFun(m_ownSpace->working(), l, R))
      return false;
    R = -R;
    return true;
  };

  // The tangent is passed through. The step dx handed to the legacy
  // dJacobian_t is the latest applied corrector update (zero right after the
  // predictor).
  m_ownProblem.jacobian = [this](T /*lambda*/, gsSparseMatrix<T> & K) -> bool
  {
    return m_djacobian(m_ownSpace->working(), m_driver->context().deltaU, K);
  };

  m_problem = &m_ownProblem;
  m_space   = m_ownSpace.get();
}

template <class T>
void gsALMBase<T>::_initMembers(bool readOptions)
{
  m_driver.reset(new gsContinuationDriver<T>(*m_problem, *m_space));
  m_driver->addObserver([this](const gsStepEvent<T> & ev) { this->_observe(ev); });

  m_constraint.reset();
  m_driverDirty = true;
  m_inBisection = false;
  m_chartIdentity = false;
  m_SPDiverged  = false;
  m_SPBordered  = true;
  m_SPFDStepRel = std::sqrt(std::numeric_limits<T>::epsilon());
  m_SPFDStep    = T(1e-8);
  m_SPGuard     = true;
  m_SPLocated   = false;
  m_BSPending   = false;
  m_BSSlot      = false;
  m_BSNormalForm = true;
  m_BSType      = 0;
  m_BSTypeNF    = 0;
  m_BSDirection = 1;
  m_BSSide      = 1;
  m_BSCheck     = 0;
  m_BSAmpFactor = T(1);
  m_BSFDStepRel = std::pow(std::numeric_limits<T>::epsilon(), T(0.25));
  m_BSTol       = T(1e-6);
  m_BSFoldTol   = T(1e-1);
  m_BSCheckRatio = T(0.1);
  m_BSa = m_BSb11 = m_BSb20 = m_BSb30 = m_BSa02 = m_BSc0 = T(0);
  m_BSb11u = m_BSStepLen = T(0);
  m_BSLstar = m_BSRatioPred = m_BSXhat = m_BSDeltaL = T(0);
  m_prevKnown   = false;
  m_numAccepted = 0;
  m_initialized = false;
  m_verbose     = false;
  m_numDof      = m_space->tangentSize();

  // initialize variables
  m_numIterations = 0;
  m_numExtendedIterations = 0;
  this->defaultOptions();
  if (readOptions)
    gsALMBase<T>::getOptions();
  this->setLength(1e-2);
  m_converged = false;
  m_indicator = 0;
  m_negatives = 0;
  m_stability = 0;
  m_stabilityPrev = 0;

  // initialize errors
  m_basisResidualF = 0.0;
  m_basisResidualU = 0.0;

  m_status = gsStatus::NotStarted;

  // zero state, so that every accessor is defined before initialize()
  this->_refreshMirror();
  m_L = m_Lprev = m_DeltaL = m_deltaL = 0;
  m_Uprev = m_U;
  m_DeltaU = m_deltaU = gsVector<T>::Zero(m_numDof);
  m_DeltaUold = gsVector<T>::Zero(m_numDof);
  m_DeltaLold = 0;
}

template <class T>
void gsALMBase<T>::_configureDriver()
{
  m_driver->setTest(gsConvergenceTest<T>::makeArcLengthGate(m_toleranceF, m_toleranceU, m_toleranceC, m_maxIterations));
  m_driver->controller().setLength(m_arcLength);
  m_driver->controller().setAdaptive(m_adaptiveLength, m_desiredIterations);
  m_driver->corrector().setQuasi(m_quasiNewton, m_quasiNewtonInterval);
  m_driver->corrector().setRelaxation(T(1));
  m_driver->linearSolver().setSolver(m_options.getString("Solver"));
  m_driverDirty = true;
  this->_syncHistoryStep();
}

template <class T>
void gsALMBase<T>::setConstraint(const typename gsPathConstraint<T>::Ptr & c)
{
  GISMO_ENSURE(c, "gsALMBase::setConstraint: null constraint");
  m_constraint = c;
  m_driver->setConstraint(c);
  m_driverDirty = true;
}

template <class T>
void gsALMBase<T>::initialize(bool stability)
{
  m_initialized = true;
  m_SPLocated = false;
  m_BSCheck = 0;
  m_BSType = 0;
  this->_dropBranchSeed();
  this->initMethods();
  m_numAccepted = 0;
  if (m_constraint)
    this->_initializeDriver();
  this->init(stability);
}

template <class T>
void gsALMBase<T>::_initializeDriver()
{
  m_numDof = m_space->tangentSize();
  if (m_ownSpace)
    m_ownSpace->importCommitted(gsVector<T>::Zero(m_numDof));
  m_driver->setLambda(T(0));
  m_driver->resetHistory();
  m_prevKnown = false;

  this->_refreshMirror();
  m_L     = 0;
  m_Uprev = m_U;
  m_Lprev = 0;
  m_DeltaU = gsVector<T>::Zero(m_numDof);
  m_deltaU = gsVector<T>::Zero(m_numDof);
  m_DeltaL = 0;
}

// Cost: one O(n) export per accepted step (a copy for a vector space).
template <class T>
void gsALMBase<T>::_refreshMirror()
{
  if (!(m_space->copyable() && m_space->exportWorking(m_U)))
    m_U.resize(0);
}

template <class T>
bool gsALMBase<T>::_vectorLike() const
{
  if (!m_space->copyable())
    return false;
  gsVector<T> u;
  return m_space->exportWorking(u) && u.size() == m_space->tangentSize();
}

template <class T>
bool gsALMBase<T>::_importMirror()
{
  if (!m_space->importCommitted(m_U))
    return false;
  m_driver->setLambda(m_L);
  this->_setHistoryFromMirror();
  return true;
}

template <class T>
void gsALMBase<T>::_setHistory(const gsVector<T> & DU, T DL)
{
  gsStepHistory<T> h;
  h.DeltaU     = DU;
  h.DeltaL     = DL;
  h.length     = m_driver->controller().previousLength();
  h.iterations = 0;
  h.valid      = true;
  m_driver->setHistory(h);
}

template <class T>
void gsALMBase<T>::_setHistoryFromMirror()
{
  if (m_BSPending)
  {
    this->_syncHistoryStep();
    return;
  }
  gsVector<T> DU;
  if (m_prevKnown && m_U.size() != 0 && this->solutionDifference(m_U, m_Uprev, DU))
    this->_setHistory(DU, m_L - m_Lprev);
  else
    m_driver->resetHistory();
}

// While the first step after a normal-form switch is pending the history is
// the seed of that switch at the present step length.
template <class T>
void gsALMBase<T>::_syncHistoryStep()
{
  if (m_BSPending)
  {
    if (!this->_seedBranchSwitch())
    {
      gsWarn<<"gsALMBase: the normal-form branch switch cannot be seeded at this step length; the step history is cleared.\n";
      m_BSPending = false;
      m_driver->resetHistory();
    }
    return;
  }
  if (m_driver->history().valid)
  {
    gsStepHistory<T> h = m_driver->history();
    h.length = m_driver->controller().previousLength();
    m_driver->setHistory(h);
  }
}

template <class T>
void gsALMBase<T>::setSolution(const gsVector<T> & U, const T & L)
{
  m_SPLocated = false;
  this->_dropBranchSeed();
  if (!m_constraint)
  {
    m_L = L; m_U = U;
    return;
  }

  GISMO_ENSURE(m_space->copyable(), "gsALMBase::setSolution needs a copyable state space.");
  const bool imported = m_space->importCommitted(U);
  GISMO_ENSURE(imported, "gsALMBase::setSolution: the state space rejected the solution.");
  m_driver->setLambda(L);
  m_U = U;
  m_L = L;
  this->_setHistoryFromMirror();

  if (m_initialized && !m_inBisection)
    this->_stabilityAtSolution();
}

/*
  One stability evaluation at the committed point (tangent at m_L), made when
  the solution is set from outside. The stored stability of a step is that of
  the point it starts from, so a bifurcation in the first step after the
  external set is detected. If the evaluation fails the stability is unknown (0).
  The tangent is the driver's, assembled and factorized once by
  _stabilityAtCommitted(); the predictor of the next step reuses it when its
  constraint needs the load tangent. Cost: that of _stabilityAtCommitted().
*/
template <class T>
void gsALMBase<T>::_stabilityAtSolution()
{
  const gsStatus status = m_status;
  bool ok = true;
  try
  {
    if (m_driverDirty)
    {
      m_driver->setup();
      m_driverDirty = false;
    }
  }
  catch (...)
  {
    ok = false;
  }
  if (ok)
    ok = this->_stabilityAtCommitted();

  if (ok)
    m_stabilityPrev = m_stability;
  else
    m_stability = m_stabilityPrev = 0;
  m_status = status;
}

template <class T>
void gsALMBase<T>::setPrevious(const gsVector<T> & Uprev, const T & Lprev)
{
  m_SPLocated = false;
  this->_dropBranchSeed();
  m_Uprev = Uprev;
  m_Lprev = Lprev;
  if (!m_constraint)
  {
    m_DeltaUold = m_U - m_Uprev;
    m_DeltaLold = m_L - m_Lprev;
  }
  else
  {
    gsVector<T> DU;
    if (this->solutionDifference(m_U, m_Uprev, DU))
    {
      m_DeltaUold = DU;
      m_DeltaLold = m_L - m_Lprev;
    }
  }
  if (m_constraint)
  {
    m_prevKnown = true;
    this->_setHistoryFromMirror();
  }
}

template <class T>
void gsALMBase<T>::setSolutionStep(const gsVector<T> & DU, const T & DL)
{
  m_SPLocated = false;
  this->_dropBranchSeed();
  m_DeltaUold = DU;
  m_DeltaLold = DL;
  if (m_constraint)
    this->_setHistory(DU, DL);
}

template <class T>
void gsALMBase<T>::resetStep()
{
  m_SPLocated = false;
  this->_dropBranchSeed();
  m_DeltaUold.setZero();
  m_DeltaLold = 0;
  if (m_constraint)
    m_driver->resetHistory();
}

template <class T>
void gsALMBase<T>::applyInitialGuess(const gsVector<T> & Uguess, T Lguess)
{
  gsVector<T> DU;
  if (!m_space->difference(Uguess, m_U, DU))
    return;
  this->_setHistory(DU, Lguess - m_L);
}

template <class T>
T gsALMBase<T>::distance(const gsVector<T> & DeltaU, const T DeltaL) const
{
  if (m_constraint)
    return m_constraint->distance(DeltaU, DeltaL);
  GISMO_NO_IMPLEMENTATION;
}

template <class T>
bool gsALMBase<T>::solutionDifference(const gsVector<T> & Ua, const gsVector<T> & Ub, gsVector<T> & d) const
{
  // The manifold difference of a state with itself is round-off, not zero, for
  // general rotations (e.g. log(q conj(q)) of a rod), so identical vectors are
  // detected by an exact coefficient comparison before the difference is taken.
  // Non-finite vectors are never treated as identical (Inf == Inf holds).
  const bool identical = Ua.size() == Ub.size() && Ua == Ub && Ua.allFinite();
  if (!m_space->difference(Ua, Ub, d))
    return false;
  if (identical)
    d.setZero();
  return true;
}

/*
  Evaluates the residual (with the sign of the legacy ALResidual_t, i.e. the
  negative of the driver residual) or the tangent at the state U through the
  state space: the working state is saved, replaced by U, restored afterwards.
  Cost: three O(n) vector copies plus the evaluation. Used off the step path
  only (stability, singular points) and only if the solver was built on a
  caller's problem; the legacy operators are evaluated directly otherwise.
  A state space that is not copyable cannot be set to U: the tangent is then
  evaluated at the committed state and the residual is unavailable.
*/
template <class T>
bool gsALMBase<T>::_evaluateAt(const gsVector<T> & U, T L, gsVector<T> * R, gsSparseMatrix<T> * K)
{
  if (!m_space->rollback())
    return false;
  const bool copyable = m_space->copyable();
  if (R && !copyable)
    return false;

  gsVector<T> saved;
  bool ok = true;
  if (copyable)
    ok = m_space->exportWorking(saved) && m_space->importCommitted(U);

  if (ok)
  {
    if (R)
    {
      ok = m_problem->residual(L, *R, gsEvalMode::Probe) && R->size() == m_space->tangentSize();
      if (ok)
        *R = -*R;
    }
    else
      ok = m_problem->jacobian(L, *K);
  }

  if (copyable && saved.size() != 0)
    m_space->importCommitted(saved);
  m_driver->invalidateCommittedTangent();
  return ok;
}

// The retraction is formed on the state space, so that P is a valid exported
// point for every state space; the working state is left at the new point.
template <class T>
void gsALMBase<T>::_chartPoint(const gsVector<T> & c, gsVector<T> & P, const gsVector<T> * w, T s)
{
  bool ok = m_space->importCommitted(m_U) && m_space->apply(c, T(1));
  if (ok && w)
    ok = m_space->apply(*w, s);
  ok = ok && m_space->exportWorking(P);
  if (!ok)
    throw 2;
}

// chartJacobian expects the working state to be the base point of the chart.
template <class T>
void gsALMBase<T>::_chartPullBack(const gsVector<T> & d, gsSparseMatrix<T> & K)
{
  if (m_chartIdentity)
    return;
  if (!(m_space->importCommitted(m_U) && m_space->chartJacobian(d, K)))
    throw 2;
}

// tangentMap expects the working state to be the base point of the chart.
template <class T>
void gsALMBase<T>::_chartPushForward(const gsVector<T> & d, const gsVector<T> & v, gsVector<T> & w)
{
  if (m_chartIdentity)
  {
    if (&w != &v)
      w = v;
    return;
  }
  if (!(m_space->importCommitted(m_U) && m_space->tangentMap(d, v, w)))
    throw 2;
}

template <class T>
gsStatus gsALMBase<T>::_stepDriver()
{
  if (!m_initialized)
  {
    m_note = "Arc-Length Method is not initialized! Call initialize()";
    m_status = gsStatus::OtherError;
    return m_status;
  }

  m_stabilityPrev = m_stability;
  if (!m_constraint)
  {
    m_note = "No path constraint is installed";
    m_status = gsStatus::OtherError;
    return m_status;
  }
  m_note.clear();

  gsStatus st = gsStatus::OtherError;
  bool failedByException = false;
  gsStepHistory<T> historyBeforeGuess;
  bool guessApplied = false;
  try
  {
    if (m_driverDirty)
    {
      m_driver->setup();
      m_driverDirty = false;
    }

    // The guess is applied only if it differs from the current point in L or
    // (measured in the state space) in U; a guess the state space cannot compare
    // with the current point is not applied.
    gsVector<T> dU;
    if (m_Uguess.rows()!=0 && m_Uguess.cols()!=0 && m_Uguess.size()==m_U.size()
        && this->solutionDifference(m_Uguess, m_U, dU)
        && ((m_Lguess-m_L)!=0 || dU.norm()!=0))
    {
      historyBeforeGuess = m_driver->history();
      guessApplied = true;
      this->applyInitialGuess(m_Uguess, m_Lguess);
    }

    st = m_driver->step();
  }
  catch (...)
  {
    st = gsStatus::OtherError;
    failedByException = true;
    m_note = "exception in the problem operators or in the driver setup";
  }

  // A failed step does not write the step history, except if an observer
  // throws on StepAccepted, i.e. after the commit, which is outside the
  // observer contract (an observer cannot fail a step). A history made from
  // the guess would be replayed by every later step, so the one from before the
  // guess is put back, also after an exception. It is put back only if it
  // changed, because setHistory() also re-arms the load secant predictor,
  // which a failed step disarms.
  // Exact comparison of the five members of gsStepHistory; the size of DeltaU
  // is compared before its coefficients. O(n), failed guided steps only.
  if (guessApplied && st != gsStatus::Success)
  {
    const gsStepHistory<T> & cur = m_driver->history();
    const bool unchanged = cur.valid == historyBeforeGuess.valid
        && cur.iterations == historyBeforeGuess.iterations
        && cur.length == historyBeforeGuess.length
        && cur.DeltaL == historyBeforeGuess.DeltaL
        && cur.DeltaU.size() == historyBeforeGuess.DeltaU.size()
        && cur.DeltaU == historyBeforeGuess.DeltaU;
    if (!unchanged)
      m_driver->setHistory(historyBeforeGuess);
  }

  const gsStepContext<T> & ctx = m_driver->context();
  m_numIterations = m_driver->numIterations();
  m_DeltaU = ctx.DeltaU;
  m_DeltaL = ctx.DeltaL;
  m_deltaU = ctx.deltaU;
  m_converged = (st == gsStatus::Success);
  // The tangent of the last attempt, which is the failed-step tangent when the
  // step failed; after an accepted step the stability evaluation replaces it by
  // the tangent at the committed point (with the method Nothing it stays the
  // last assembled tangent). Cost: one O(nnz) copy per step.
  if (ctx.K.rows() == m_numDof)
    m_jacMat = ctx.K;
  if (!failedByException && st != gsStatus::Success)
    m_note = m_driver->report().note;

  if (st == gsStatus::Success)
  {
    m_Uprev = m_U;
    m_Lprev = m_L;
    this->_refreshMirror();
    m_L = m_driver->lambda();

    m_arcLength      = m_driver->controller().length();
    m_arcLength_prev = m_driver->controller().previousLength();
    m_prevKnown = true;

    // The stability is evaluated once per accepted step, on the tangent at the
    // committed point; the cost is one Jacobian assembly and factorization plus
    // one stability analysis (O(n^3) for a dense eigenvalue solve).
    this->_stabilityAfterStep();

    m_SPLocated = false;
    if (m_BSPending)
      this->_checkBranchSwitch();

    if (!m_inBisection)
    {
      if (m_onAccepted)
        m_onAccepted(m_numAccepted, m_L);
      ++m_numAccepted;
    }
  }

  m_status = st;
  return m_status;
}

/*
  The stability of an accepted point is that of the tangent there, as in
  pde2path (cont.m:77) and BifurcationKit: the driver assembles and factorizes K
  at the committed point (gsContinuationDriver::assembleCommittedTangent), the
  tangent is copied to m_jacMat for the singular-point tests, and the Determinant
  method classifies the LDL^T pivots of that very factorization, so it needs no
  second one. The Eigenvalue method (and a Determinant method without pivots)
  classifies m_jacMat through computeStability(false). Cost: one Jacobian
  assembly, one factorization, plus the analysis; the next predictor reuses the
  factorization when its constraint needs the load tangent.
*/
template <class T>
bool gsALMBase<T>::_stabilityAtCommitted()
{
  bool ok;
  try
  {
    ok = m_driver->assembleCommittedTangent();
  }
  catch (...)
  {
    ok = false;
  }
  if (!ok)
    return false;

  m_jacMat = m_driver->context().K;

  if (m_bifurcationMethod == bifmethod::Determinant && m_driver->hasCommittedTangent()
      && m_driver->linearSolver().pivots(m_stabilityVec))
  {
    m_stabilityAnalysis.setMethod(m_bifurcationMethod);
    if (m_stabilityAnalysis.classify(m_stabilityVec))
    {
      m_negatives = m_stabilityAnalysis.negatives();
      m_indicator = m_stabilityAnalysis.indicator();
      m_stability = m_stabilityAnalysis.stability();
      return true;
    }
  }

  return this->computeStability(false) == gsStatus::Success;
}

template <class T>
void gsALMBase<T>::_stabilityAfterStep()
{
  const bool ok = (m_bifurcationMethod == bifmethod::Nothing)
                ? this->computeStability(false) == gsStatus::Success
                : this->_stabilityAtCommitted();
  if (!ok)
    m_note = "stability evaluation failed; stability() keeps its previous value";
}

template <class T>
void gsALMBase<T>::_observe(const gsStepEvent<T> & ev) const
{
  if (!m_verbose)
    return;

  const gsStepContext<T> & c = ev.ctx;
  switch (ev.kind)
  {
    case gsStepEvent<T>::StepStarted:
      gsInfo<<"\t";
      gsInfo<<std::setw(4)<<std::left<<"It.";
      gsInfo<<std::setw(17)<<std::left<<"|R|";
      gsInfo<<std::setw(17)<<std::left<<"|dU|";
      gsInfo<<std::setw(17)<<std::left<<"|DU|";
      gsInfo<<std::setw(17)<<std::left<<"dL";
      gsInfo<<std::setw(17)<<std::left<<"DL";
      gsInfo<<std::setw(17)<<std::left<<"L+DL";
      gsInfo<<std::setw(17)<<std::left<<"g/s^2";
      gsInfo<<"\n";
      break;
    case gsStepEvent<T>::IterationDone:
      gsInfo<<"\t";
      gsInfo<<std::setw(4)<<std::left<<c.iteration;
      gsInfo<<std::setw(17)<<std::left<<c.R.norm();
      gsInfo<<std::setw(17)<<std::left<<c.deltaU.norm();
      gsInfo<<std::setw(17)<<std::left<<c.DeltaU.norm();
      gsInfo<<std::setw(17)<<std::left<<c.deltaL;
      gsInfo<<std::setw(17)<<std::left<<c.DeltaL;
      gsInfo<<std::setw(17)<<std::left<<(c.lambda + c.DeltaL);
      gsInfo<<std::setw(17)<<std::left<<(c.constraintResidual / (c.stepSize*c.stepSize));
      gsInfo<<"\n";
      break;
    case gsStepEvent<T>::StepAccepted:
      gsInfo<<"\t step accepted after "<<c.iteration<<" iterations; lambda = "<<c.lambda<<"\n";
      break;
    case gsStepEvent<T>::StepRejected:
      gsInfo<<"\t step rejected after "<<c.iteration<<" iterations\n";
      break;
  }
}

// ------------------------------------------------------------------------------------------------------------
// ---------------------------------------Singular point methods-----------------------------------------------
// ------------------------------------------------------------------------------------------------------------
template <class T>
void gsALMBase<T>::_computeSingularPoint(const gsVector<T> & U, const T & L, bool switchBranch, bool jacobian, bool testPoint)
{
  // Determines if the point is a bifurcation point. If not, it assumes it is
  bool test = (testPoint) ? this->_testSingularPoint(jacobian) : true;

  m_U = U;
  m_L = L;
  if (test)
  {
    bool converged = false;
    // First stage: bisection method
    if (m_SPCompTolB != 0)
      this->_bisectionSolve(m_U,m_L,m_SPCompTolB);

    converged = this->_extendedSystemSolve(m_U, m_L, m_SPCompTolE);
    m_SPLocated = converged && !m_SPDiverged;
    if (m_SPGuard)
      m_status = converged ? gsStatus::Success : gsStatus::NotConverged;

    if (switchBranch && !m_SPDiverged && (converged || m_SPfail==1))
    {
      this->switchBranch(); // leaves the stability unknown
      return;
    }

    // The stability of the singular point is taken equal to the one of the
    // previous point, so that the singular point is not detected again.
    m_stability = m_stabilityPrev;
  }
}

// tolB and switchBranch will be defaulted
template <class T>
gsStatus gsALMBase<T>::computeSingularPoint(const gsVector<T> & U, const T & L, bool switchBranch, bool jacobian, bool testPoint)
{
  m_SPLocated = false;
  this->_dropBranchSeed();

  // The length of the last accepted increment is the resolution of the path at the
  // point; the fold test of switchBranch measures the located point against it. It
  // is read here, before the bisection of the singular-point computation steps on.
  m_BSStepLen = 0;
  if (m_constraint)
  {
    const gsStepHistory<T> & hist = m_driver->history();
    gsVector<T> D;
    if (hist.valid && hist.DeltaU.size() == m_numDof && hist.DeltaU.allFinite())
      m_BSStepLen = hist.DeltaU.norm();
    else if (m_prevKnown && m_U.size() != 0 && m_space->copyable() && m_space->difference(m_U, m_Uprev, D) && D.allFinite())
      m_BSStepLen = D.norm();
  }

  if (m_constraint && !m_space->copyable())
  {
    gsWarn<<"computeSingularPoint needs a copyable state space.\n";
    m_status = gsStatus::OtherError;
    return m_status;
  }

  // The chart-coordinate formulation needs chartJacobian and tangentMap; a
  // space without them is taken as additive if it exports vectors of the tangent size.
  const index_t nTan = m_space->tangentSize();
  const gsVector<T> zeroChart = gsVector<T>::Zero(nTan);
  gsSparseMatrix<T> probeK(nTan,nTan);
  probeK.setIdentity();
  gsVector<T> probeW;
  const bool chartOps = m_space->chartJacobian(zeroChart, probeK) && m_space->tangentMap(zeroChart, zeroChart, probeW);
  if (chartOps)
    m_chartIdentity = false;
  else if (this->_vectorLike())
    m_chartIdentity = true;
  else
  {
    gsWarn<<"computeSingularPoint needs a state space that provides chartJacobian and tangentMap, or exports a vector of the tangent size.\n";
    m_status = gsStatus::OtherError;
    return m_status;
  }

  if (!this->_vectorLike() && dynamic_cast<typename gsSparseSolver<T>::SimplicialLDLT*>(m_solver.get()))
    gsWarn<<"computeSingularPoint: the pulled-back Jacobian of this state space is unsymmetric; use an unsymmetric Solver (e.g. \"LU\").\n";

  try
  {
    this->_computeSingularPoint(U,L,switchBranch,jacobian, testPoint);
  }
  catch (int errorCode)
  {
    if      (errorCode==1)
      m_status = gsStatus::NotConverged;
    else if (errorCode==2)
      m_status = gsStatus::AssemblyError;
    else if (errorCode==3)
      m_status = gsStatus::SolverError;
    else
      m_status = gsStatus::OtherError;
  }
  catch (...)
  {
    m_status = gsStatus::OtherError;
  }

  if (m_constraint && !this->_importMirror())
    m_status = gsStatus::OtherError;
  return m_status;
}

template <class T>
bool gsALMBase<T>::_testSingularPoint(bool jacobian)
{
  // First, approximate the eigenvector of the Jacobian by a few arc length iterations
  // Initiate m_V and m_DeltaVDET

  if (jacobian)
  {
    m_jacMat = this->_computeJacobianAt(m_U, m_deltaU, m_L);
    this->factorizeMatrix(m_jacMat);
  }

  m_V = gsVector<T>::Ones(m_numDof);
  m_V.normalize();
  factorizeMatrix(m_jacMat);

  for (index_t k = 0; k<m_SPTestIt; k++)
  {
    m_V = this->solveSystem(m_V);
    m_V.normalize();
  }

  T dot = (abs(m_V.dot(m_forcing)));
  if ( (abs(dot) / m_SPTestTol > 1e-1) && (abs(dot) / m_SPTestTol < 10) )
  {
    gsInfo<<"Warning: the singular point test is close to its tolerance. dot/tol = "<<abs(dot)/m_SPTestTol<<" dot = "<<dot<<"\t tolerance = "<<m_SPTestTol<<"\n";
  }
  if (dot < m_SPTestTol)    // Bifurcation point
  {
    if (m_verbose) {gsInfo<<"\t Bifurcation point\n";}
    return true;
  }
  else        // Limit point
  {
    if (m_verbose) {gsInfo<<"\t Limit point\n";}
    return false;
  }
}

template <class T>
bool gsALMBase<T>::isBifurcation(bool jacobian)
{
  if (m_constraint && !m_space->copyable())
  {
    gsWarn<<"isBifurcation needs a copyable state space.\n";
    return false;
  }
  // Controls the singular point test with the first two arguments
  return this->_testSingularPoint(jacobian);
}

template <class T>
gsStatus gsALMBase<T>::computeStability(bool jacobian, T shift)
{
  try
  {
    _computeStability(m_U,jacobian,shift);
    m_status = gsStatus::Success;
  }
  catch (int errorCode)
  {
    if      (errorCode==1)
      m_status = gsStatus::NotConverged;
    else if (errorCode==2)
      m_status = gsStatus::AssemblyError;
    else if (errorCode==3)
      m_status = gsStatus::SolverError;
    else
      m_status = gsStatus::OtherError;
  }
  catch (...)
  {
    m_status = gsStatus::OtherError;
  }
  return m_status;
}

template <class T>
void gsALMBase<T>::_computeStability(const gsVector<T> & x, bool jacobian, T shift)
{
  if (jacobian)
  {
    gsVector<T> dx = gsVector<T>::Zero(x.size());
    m_jacMat = this->_computeJacobianAt(x, dx, m_L);
    this->factorizeMatrix(m_jacMat);
  } // otherwise m_jacMat holds the stored tangent (see step())

  m_stabilityAnalysis.setMethod(m_bifurcationMethod);

  bool ok = false;
  if (m_bifurcationMethod == bifmethod::Determinant)
  {
    if ( auto * s = dynamic_cast<typename gsSparseSolver<T>::SimplicialLDLT*>(m_solver.get()) )
    {
      factorizeMatrix(m_jacMat);
      m_stabilityVec = s->vectorD();
      ok = m_stabilityAnalysis.classify(m_stabilityVec);
    }
    else
    {
      gsWarn<<"Determinant stability method only works with SimplicialLDLT solver, current solver is "<<m_options.getString("Solver")<<"\n";
      throw 3;
    }
  }
  else if (m_bifurcationMethod == bifmethod::Eigenvalue)
    ok = m_stabilityAnalysis.compute(m_jacMat, shift, m_stabilityVec);
  else if (m_bifurcationMethod == bifmethod::Nothing)
  {
    m_stabilityVec.setZero(m_numDof);
    ok = m_stabilityAnalysis.classify(m_stabilityVec);
  }

  if (!ok)
    throw 3;

  m_negatives = m_stabilityAnalysis.negatives();
  m_indicator = m_stabilityAnalysis.indicator();
  m_stability = m_stabilityAnalysis.stability();
}

template <class T>
index_t gsALMBase<T>::stability() const
{
  return gsStabilityAnalysis<T>::sign(m_indicator);
}

template <class T>
bool gsALMBase<T>::stabilityChange() const
{
  return (m_stability*m_stabilityPrev < 0) ? true : false;
}


/*
  Extended system of a singular point, solved in chart coordinates. With
  U0 = m_U fixed at entry, the unknowns are c = m_DeltaU (tangent size), the
  load factor and the eigenvector phi = m_V + m_DeltaV in the chart at U0; the
  point is W = U0 (+) c. On the chart, R~(c) = R(U0 (+) c) is a function on
  R^n with Jacobian K~(c) = chartJacobian(c, K(U0 (+) c)), and the iteration
  is Newton's method for G(c,phi,lambda) = [R~; K~ phi; |phi|-1]. The finite
  difference of K~ along phi, which replaces the second derivative, relies on
  (dK~/dc . dc) phi = (dK~/dc . phi) dc and so holds only in a fixed chart.
  Its point is U0 (+) (c + eps phi) = (U0 (+) c) (+) eps T(c) phi + O(eps^2),
  with T(c) = tangentMap(c, .); it is formed in that order, which for a vector
  space is the arithmetic (U0 + c) + eps phi. c accumulates additively: no
  transport and no logarithm. At exit phi is pushed forward to the point.

  Newton step. With B = (dK~/dc . phi) ~ (K~(c + eps phi) - K~(c))/eps, the
  step (dc, dphi, dlambda) solves the bordered system

      [ K~   0          -F ] [dc    ]   [ -R~         ]
      [ B    K~          0 ] [dphi  ] = [ -K~ phi     ]
      [ 0    phi^T/|phi| 0 ] [dlambda]  [ -(|phi|-1)  ]

  with F the forcing (dK~/dlambda is neglected). It is solved by one sparse LU
  of the (2n+1) matrix, which is non-singular at a simple limit point (it is
  singular at a simple bifurcation point, where F lies in the range of K~).
  The block elimination dc = dlambda K~^-1 F - K~^-1 R~
  instead needs K~^-1 F, whose norm grows without bound as K~ approaches
  singularity at a limit point, so that dc is a difference of two huge vectors and the step
  loses its accuracy (bordered and deflated extended systems are standard for
  this reason, see the literature on continuation of singular points). The
  elimination is available as an option.

  Finite-difference step. The point (U0 (+) c) (+) eps T(c) phi is formed in
  absolute coordinates, where its rounding error is of the order ulp(|x|) per
  entry; the difference quotient divides that error by eps. A fixed absolute
  eps is thus in the round-off regime when the coordinates are large, and the
  optimum of a forward difference is eps ~ sqrt(eps_mach) times the scale of
  the coordinates. The scale is that of the evaluated state W, the
  magnitude() of the state space, not that of the chart vector c: a problem
  written in chart coordinates only exposes c to the iteration, whereas the
  assembler rounds in the coordinates of W. Hence eps = r max(1,|xhat|)/|phi|
  with r = sqrt(eps_mach); a state space that gives no magnitude has xhat = 0.

  Divergence guard. G0 = |[R~(0); K~(0) phi0; |phi0|-1]| at the start and
  G_k at iterate k are the Euclidean norms of the extended residual. The
  iteration is stopped as diverged when a quantity becomes non-finite, or when
  it ends without convergence and G_k > G0: the start point is then restored.

  Cost per iteration: three Jacobian assemblies (two at the point, one at the
  finite-difference point), each with its n x n factorization, one further
  n x n factorization at the updated point, and the retractions and
  push-forwards, O(export size) each. The bordered solve adds one sparse LU of
  the (2n+1) matrix (about three times the nonzeros of K~ plus 2n); the
  elimination adds two n x n factorizations and four back-solves.
*/
template <class T>
bool gsALMBase<T>::_extendedSystemSolve(const gsVector<T> & U, const T L, const T tol)
{
  m_numExtendedIterations = 0;
  m_U = U;
  m_L = L;
  m_SPDiverged = false;
  gsInfo<<"Extended iterations --- Starting with U.norm = "<<m_U.norm()<<" and L = "<<m_L<<"\n";

  m_jacMat = this->_computeJacobianAt(m_U, m_deltaU, m_L); // Jacobian evaluated on (m_U, m_L)
  this->factorizeMatrix(m_jacMat);
  m_basisResidualKTPhi = (m_jacMat*m_V).norm();

  m_DeltaV = gsVector<T>::Zero(m_numDof);
  m_DeltaU.setZero();
  m_DeltaL = 0.0;

  m_deltaV = gsVector<T>::Zero(m_numDof);
  m_deltaU.setZero();
  m_deltaL = 0.0;
  if (m_verbose)
      _initOutputExtended();
  gsVector<T> W;

  // Norm of the extended residual [R~; K~ phi; |phi|-1] of the divergence guard
  auto extendedResidual = [this](const T residueKTPhi, const gsVector<T> & phi) -> T
  {
    const T dn = phi.norm() - 1;
    return std::sqrt(m_resVec.squaredNorm() + residueKTPhi*residueKTPhi + dn*dn);
  };
  // Restores the start point: the point, the load and the eigenvector are only
  // overwritten on exit, so that only the increments are cleared
  auto restoreStart = [this]()
  {
    m_DeltaV = gsVector<T>::Zero(m_numDof);
    m_DeltaU.setZero();
    m_DeltaL = 0.0;

    m_deltaV = gsVector<T>::Zero(m_numDof);
    m_deltaU.setZero();
    m_deltaL = 0.0;
  };
  // Stops a diverged iteration at the start point
  auto stopDiverged = [this, &restoreStart]() -> bool
  {
    m_SPDiverged = true;
    restoreStart();
    gsInfo<<"Warning: Extended iterations diverged; continuing with original solution U.norm() = "<<m_U.norm()<<"\t L = "<<m_L<<"\n";
    return false;
  };
  T guardStart = 0;
  T guardLast  = 0;
  for (index_t k = 0; k < m_maxIterations; ++k)
  {
    m_numExtendedIterations = k + 1;
    _extendedSystemIteration();
    if (m_SPGuard)
    {
      // m_resVec is still the residual at the start point in the first iteration
      if (k == 0)
        guardStart = extendedResidual(m_basisResidualKTPhi, m_V);
      if (!std::isfinite(m_deltaL) || !std::isfinite(m_deltaU.norm()) || !std::isfinite(m_deltaV.norm()))
        return stopDiverged();
    }
    m_DeltaU += m_deltaU;
    m_DeltaL += m_deltaL;
    m_DeltaV += m_deltaV;
    // m_V.normalize();

    // m_resVec = m_residualFun(m_U, m_L, m_forcing);
    // m_residue = m_resVec.norm() / ( m_L * m_forcing.norm() );
    // m_residue = (m_jacobian(m_U).toDense()*m_V).norm() / refError;
    this->_chartPoint(m_DeltaU, W);
    m_jacMat = this->computeJacobian(W,m_deltaU);
    this->_chartPullBack(m_DeltaU, m_jacMat);
    this->factorizeMatrix(m_jacMat);
    m_residueKTPhi = (m_jacMat*(m_V+m_DeltaV)).norm(); // /m_basisResidualKTPhi;
    m_resVec = this->computeResidual(W,m_L+m_DeltaL);
    computeResidualNorms(k == 0);
    if (m_verbose)
      _stepOutputExtended();

    if (m_SPGuard)
    {
      guardLast = extendedResidual(m_residueKTPhi, m_V + m_DeltaV);
      if (!std::isfinite(guardLast) || !std::isfinite(m_DeltaL))
        return stopDiverged();
    }

    // termination criteria
    // if ( m_residueF < m_toleranceF && m_residueU < m_toleranceU &&  m_residueKTPhi< tol )
    if ( m_residueKTPhi< tol )
    {
      this->_chartPushForward(m_DeltaU, m_V, m_V);
      this->_chartPoint(m_DeltaU, m_U);
      m_L += m_DeltaL;
      gsInfo<<"Iterations finished. U.norm() = "<<m_U.norm()<<"\t L = "<<m_L<<"\n";
      break;
    }
    if (k == m_maxIterations-1)
    {
      gsInfo<<"Warning: Extended iterations did not converge! \n";
      if (m_SPGuard && guardLast > guardStart)
        return stopDiverged();
      if (m_SPfail==1)
      {
        this->_chartPushForward(m_DeltaU, m_V, m_V);
        this->_chartPoint(m_DeltaU, m_U);
        m_L += m_DeltaL;
        gsInfo<<"Iterations finished; continuing with last solution U.norm() = "<<m_U.norm()<<"\t L = "<<m_L<<"\n";
      }
      else
      {
        restoreStart();
        gsInfo<<"Iterations finished. continuing with original solution U.norm() = "<<m_U.norm()<<"\t L = "<<m_L<<"\n";
      }
      return false;
    }
  }
  return true;
}

// Bordered system of the extended Newton step, see the comment above _extendedSystemSolve.
// Complexity: one sparse LU of a (2n+1)-sized matrix with about 3 nnz(K) + 2n entries.
template <class T>
void gsALMBase<T>::_borderedStep(const gsSparseMatrix<T> & K, const gsSparseMatrix<T> & B, const gsVector<T> & phi)
{
  const index_t n = K.rows();
  const T pn = phi.norm();

  gsSparseEntries<T> ent;
  ent.reserve(2*K.nonZeros() + B.nonZeros() + 2*n);
  for (index_t k = 0; k < K.outerSize(); ++k)
    for (typename gsSparseMatrix<T>::InnerIterator it(K, k); it; ++it)
    {
      ent.add(it.row(), it.col(), it.value());
      ent.add(n + it.row(), n + it.col(), it.value());
    }
  for (index_t k = 0; k < B.outerSize(); ++k)
    for (typename gsSparseMatrix<T>::InnerIterator it(B, k); it; ++it)
      ent.add(n + it.row(), it.col(), it.value());
  for (index_t i = 0; i < n; ++i)
  {
    ent.add(i, 2*n, -m_forcing(i));
    ent.add(2*n, n + i, phi(i)/pn);
  }
  gsSparseMatrix<T> A(2*n + 1, 2*n + 1);
  A.setFrom(ent);

  gsVector<T> rhs(2*n + 1);
  rhs.head(n) = -m_resVec;
  rhs.segment(n, n) = -(K*phi);
  rhs(2*n) = -(pn - 1);

  // The bordered matrix is unsymmetric: m_solver, possibly a symmetric factorization, is not used
  typename gsSparseSolver<T>::LU lu;
  lu.compute(A);
  if (lu.info() != gsEigen::ComputationInfo::Success)
  {
    gsInfo<<"Solver error of the bordered extended system with code "<<lu.info()<<". See Eigen documentation on ComputationInfo \n";
    throw 3;
  }
  const gsVector<T> x = lu.solve(rhs);
  m_deltaU = x.head(n);
  m_deltaV = x.segment(n, n);
  m_deltaL = x(2*n);
}

// TODO: Optimize memory
template <class T>
void gsALMBase<T>::_extendedSystemIteration()
{
  gsVector<T> W;
  this->_chartPoint(m_DeltaU, W);

  // The working state of the state space is the evaluated point W here; the
  // scale of the finite-difference step is the 2-norm of its magnitude (0 if
  // the state space gives none).
  T xhatNorm = 0;
  if (m_SPFDStepRel > 0)
  {
    gsVector<T> xhat;
    if (m_space->magnitude(xhat) && xhat.size() > 0)
      xhatNorm = xhat.norm();
  }

  m_resVec = this->computeResidual(W, m_L+m_DeltaL);
  m_jacMat = this->computeJacobian(W,m_deltaU);
  this->_chartPullBack(m_DeltaU, m_jacMat);
  if (!m_SPBordered)
  {
    this->factorizeMatrix(m_jacMat);
    m_deltaUt = this->solveSystem(m_forcing); // DeltaV1
    m_deltaUbar = this->solveSystem(-m_resVec); // DeltaV2
  }

  const gsVector<T> phi = m_V + m_DeltaV;
  T eps;
  if (m_SPFDStepRel > 0)
    eps = m_SPFDStepRel * (std::max)(T(1), xhatNorm) / phi.norm();
  else
    eps = m_SPFDStep;
  gsVector<T> tphi, Weps;
  this->_chartPushForward(m_DeltaU, phi, tphi);
  this->_chartPoint(m_DeltaU, Weps, &tphi, eps);
  gsSparseMatrix<T> jacMatEps = this->computeJacobian(Weps);
  this->_chartPullBack(m_DeltaU + eps*phi, jacMatEps);
  m_note += "J"; // mark jacobian computation

  if (m_SPBordered)
  {
    // B = (dK~/dc . phi), a forward difference of the pulled-back Jacobians
    const gsSparseMatrix<T> B = (jacMatEps - m_jacMat) / eps;
    this->_borderedStep(m_jacMat, B, phi);
    return;
  }

  gsVector<T> h1 = 1/eps * ( jacMatEps * m_deltaUt ) - 1/eps * m_forcing;
  gsVector<T> h2 = m_jacMat * (m_V+m_DeltaV) + 1/eps * ( jacMatEps * m_deltaUbar + m_resVec );

  this->factorizeMatrix(m_jacMat);

  m_deltaVt = this->solveSystem(-h1); // DeltaV1
  m_deltaVbar = this->solveSystem(-h2); // DeltaV2

  m_deltaL = -( ( (m_V+m_DeltaV)/(m_V+m_DeltaV).norm() ).dot(m_deltaVbar)  + (m_V+m_DeltaV).norm() - 1) / ( (m_V+m_DeltaV)/(m_V+m_DeltaV).norm() ).dot( m_deltaVt );

  m_deltaU = m_deltaL * m_deltaUt + m_deltaUbar;
  // gsInfo<<"m_DeltaU = \n"<<m_DeltaU<<"\n";

  m_deltaV = m_deltaL * m_deltaVt + m_deltaVbar;
  // gsInfo<<"m_DeltaV = \n"<<m_DeltaV<<"\n";
}

template <class T>
index_t gsALMBase<T>::_bisectionObjectiveFunction(const gsVector<T> & x, bool jacobian)
{
  this->_computeStability(x,jacobian);
  m_note += "(" + std::to_string(m_negatives) + ")";
  return m_negatives;
}

template <class T>
T gsALMBase<T>::_bisectionTerminationFunction(const gsVector<T> & x, bool jacobian)
{
  this->_computeStability(x,jacobian);
  // return m_stabilityVec.colwise().minCoeff()[0]; // This is required since D does not necessarily have one column.
  return m_indicator;
}

template <class T>
bool gsALMBase<T>::_bisectionSolve(const gsVector<T> & U, const T L, const T tol)
{
  m_U = U;
  m_L = L;

  gsVector<T> U_old  = m_U;
  T L_old = L;

  // Stores the arc length and the controller; the trial steps neither adapt the
  // length nor call the accepted-step callback. The state is restored on every
  // exit, also when a helper throws (computeSingularPoint catches it).
  struct Restore
  {
    gsALMBase<T> &            s;
    const T                   arcLength;
    const bool                adaptive;
    const gsStepController<T> controller;
    bool                      done;

    explicit Restore(gsALMBase<T> & a)
    : s(a), arcLength(a.m_arcLength), adaptive(a.m_adaptiveLength),
      controller(a.m_driver->controller()), done(false)
    {
      s.m_inBisection = true;
      s.m_adaptiveLength = false;
      if (s.m_constraint)
        s.m_driver->controller().setAdaptive(false, s.m_desiredIterations);
    }

    void release()
    {
      if (done)
        return;
      done = true;
      s.m_inBisection = false;
      s.m_arcLength = arcLength;
      s.m_adaptiveLength = adaptive;
      if (s.m_constraint)
      {
        s.m_driver->controller() = controller;
        s.m_arcLength_prev = s.m_driver->controller().previousLength();
      }
    }

    ~Restore() { release(); }
  } restore(*this);
  bool converged = false;

  T referenceError = _bisectionTerminationFunction(m_U, true);

  gsInfo<<"Bisection iterations --- Starting with U.norm = "<<m_U.norm()<<" and L = "<<m_L<<"; Reference error = "<<referenceError<<"\n";

  index_t fa, fb;
  fa = _bisectionObjectiveFunction(m_U, false); // jacobian is already computed in the termination function

  // m_arcLength = m_arcLength/2.0;

  // Store termination function value of initial solution U
  // T termU =  _bisectionTerminationFunction(m_U);
  for (index_t k = 1; k < m_maxIterations; ++k)
  {
    if (m_verbose) gsInfo<<"\t bisection iteration "<<k<<"\t arc length = "<<m_arcLength<<"; ";

    // Reset start point
    this->setSolution(U_old, L_old);

    gsInfo<<"From U.norm = "<<m_U.norm()<<" and L = "<<m_L<<"\n";

    // Make an arc length step; m_U and U_old and m_L and L_old are different
    gsStatus status = step();

    // Objective function on new point
    fb = _bisectionObjectiveFunction(m_U, true); // m_u is the new solution

    if (fa==fb && status==gsStatus::Success)
    {
      U_old = m_U;
      L_old = m_L;
      // Objective function on previous point
      fa = fb;
    }
    else
      this->reduceLength(0.5); // ONLY IF fa==fb??

    // termination criteria
    // relative error
    T term = _bisectionTerminationFunction(m_U, false); // jacobian on the new point already computed

    if (m_verbose) gsInfo<<"\t Finished. Relative error = "<< abs(term/referenceError)<<"\t"<<" obj.value = "<<term<<"\n";

    // if (  m_arcLength < tol && abs(term) < tol )
    if (  abs(term/referenceError) < tol )
    {
        converged = true;
        break;
    }

  }
  restore.release();

  // Compute eigenvector
  m_V = gsVector<T>::Ones(m_numDof);
  m_V.normalize();
  gsVector<T> Vold = gsVector<T>::Zero(m_numDof);
  for (index_t k = 0; k<5; k++)
  {
    this->factorizeMatrix(m_jacMat);

    m_V = this->solveSystem(m_V);
    m_V.normalize();
    if (  (m_V-Vold).norm() < m_tolerance )
    {
        converged = true;
        break;
    }
    Vold = m_V;
  }
  return converged;
}

template <class T>
void gsALMBase<T>::switchBranch()
{
  bool done = false;
  if (m_BSNormalForm && m_SPLocated)
  {
    std::string why = "an exception was thrown";
    try
    {
      done = this->_switchBranchNormalForm(why);
    }
    catch (...)
    {
      done = false;
    }
    if (!done)
      gsWarn<<"gsALMBase::switchBranch: the normal-form switch does not apply ("<<why<<"); the legacy switch is used.\n";
  }
  m_SPLocated = false;
  if (!done)
    this->_switchBranchLegacy();
}

template <class T>
bool gsALMBase<T>::switchBranchSide(index_t side)
{
  if (!m_constraint || m_BSType == 0 || m_BSUstar.size() == 0 || (side != 1 && side != -1))
    return false;
  m_SPLocated = false;
  this->_dropBranchSeed();

  bool ok = false;
  try
  {
    if (m_space->importCommitted(m_BSUstar))
    {
      m_driver->setLambda(m_BSLstar);
      m_U = m_BSUstar;
      m_L = m_BSLstar;
      m_BSSide = side;
      ok = this->_seedBranchSwitch();
    }
    else
      return false;
  }
  catch (...)
  {
    ok = false;
  }
  if (!ok)
  {
    m_BSPending = false;
    m_driver->resetHistory();
    return false;
  }

  m_DeltaU    = m_BSDeltaU;
  m_prevKnown = false;
  m_BSPending = true;
  m_BSCheck   = 0;
  m_stability = m_stabilityPrev = 0;
  m_space->importCommitted(m_U);
  m_driver->setLambda(m_L);
  return true;
}

// K at the exported point P and the load L, not factorized; false if the evaluation fails
template <class T>
bool gsALMBase<T>::_jacobianAt(const gsVector<T> & P, T L, gsSparseMatrix<T> & K)
{
  return m_djacobian ? m_djacobian(P, gsVector<T>::Zero(m_numDof), K)
                     : this->_evaluateAt(P, L, NULL, &K);
}

/*
  Normal-form switch at the simple branch point (U*, lambda*) just located by
  computeSingularPoint, in the chart at U* (the residual is G = F_int - lambda F,
  K = dF_int/dU, dG/dlambda = -F). With the right and left null vectors zeta,
  psi of K0 = K(U*, lambda*), psi^T zeta = 1, the fundamental tangent
  Psi01 = K0^+ F (its zeta component fixed by the incoming branch), the
  reduced equation on the kernel is, with U = U* + delta Psi01 + x zeta + ...,
  lambda = lambda* + delta,

      a delta + b11 x delta + b20 x^2/2 + a02 delta^2/2 + b30 x^3/6 = 0,

  a = -psi^T F (zero at a branch point), and, as in BifurcationKit
  (NormalForms.jl, get_normal_form1d):
      b11 = psi^T (dK/dlambda zeta + K'(zeta) Psi01)
      b20 = psi^T K'(zeta) zeta
      Psi20 = -K0^+ E(K'(zeta) zeta),  E(v) = v - (psi^T v) zeta
      b30 = psi^T (K''(zeta,zeta) zeta + 3 K'(zeta) Psi20).
  K'(zeta)v is the central difference (K(U* + eps zeta) - K(U* - eps zeta)) v/(2 eps)
  of the Jacobians pulled back to the chart at U* (symmetric in a fixed chart
  only), K''(zeta,zeta)zeta the second difference
  (K(+) - 2 K0 + K(-)) zeta/eps^2. The step is eps = r max(1,|xhat|), r the
  fourth root of the machine epsilon: it balances the truncation error O(eps^2)
  and the round-off error O(eps_mach/eps^2) of the second difference; the first
  differences then have truncation O(eps_mach^{1/2}) and round-off
  O(eps_mach^{3/4}). The load difference and
  the displacement difference along Psi01 use steps scaled by their own
  variable: a combined step would move the displacement by a fraction of the
  round-off floor of the Jacobian differences.
  The null vectors and the tangent are bordered solves with [K0 phi0; phi0^T 0]
  and its transpose, phi0 the located eigenvector direction.
  Branch: pitchfork iff 100|b20/2| < |b30/6|: delta = sigma t, sigma =
  -sign(b11 b30), x = +-sqrt(6 t |b11/b30|); otherwise transcritical with the
  root rho of b20 rho^2/2 + b11 rho + a02/2 = 0 of larger modulus (the other one
  is the incoming branch), x = rho delta. d^2G/dlambda^2 is neglected in a02
  (exact for dead loads).
  Cost: see the doxygen of switchBranch.
*/
template <class T>
bool gsALMBase<T>::_switchBranchNormalForm(std::string & why)
{
  const index_t n = m_numDof;
  if (!m_constraint || !m_space->copyable() || m_U.size() == 0 || m_V.size() != n || m_forcing.size() != n)
  {
    why = "no path constraint, a non-copyable state space or no eigenvector";
    return false;
  }
  const T nV = m_V.norm();
  const T Fn = m_forcing.norm();
  if (!(nV > 0) || !std::isfinite(nV) || !m_V.allFinite() || !(Fn > 0))
  {
    why = "the eigenvector or the forcing is zero or not finite";
    return false;
  }
  const gsVector<T> phi0 = m_V / nV;
  const gsVector<T> & F = m_forcing;

  // Tangent at U*
  gsSparseMatrix<T> K0;
  if (!this->_jacobianAt(m_U, m_L, K0))
  {
    why = "the tangent could not be assembled at the point";
    return false;
  }
  this->_chartPullBack(gsVector<T>::Zero(n), K0);

  // [K phi0; phi0^T 0] and its transpose
  auto bordered = [n, &phi0](const gsSparseMatrix<T> & K, bool transpose, gsSparseMatrix<T> & B)
  {
    gsSparseEntries<T> ent;
    ent.reserve(K.nonZeros() + 2*n);
    for (index_t k = 0; k < K.outerSize(); ++k)
      for (typename gsSparseMatrix<T>::InnerIterator it(K, k); it; ++it)
      {
        if (transpose)
          ent.add(it.col(), it.row(), it.value());
        else
          ent.add(it.row(), it.col(), it.value());
      }
    for (index_t i = 0; i < n; ++i)
    {
      ent.add(i, n, phi0(i));
      ent.add(n, i, phi0(i));
    }
    B.resize(n + 1, n + 1);
    B.setFrom(ent);
  };
  gsSparseMatrix<T> A, AT;
  bordered(K0, false, A);
  bordered(K0, true, AT);
  typename gsSparseSolver<T>::LU luA, luAT;
  luA.compute(A);
  luAT.compute(AT);
  if (luA.info() != gsEigen::ComputationInfo::Success || luAT.info() != gsEigen::ComputationInfo::Success)
  {
    why = "the bordered tangent is singular, the point is not a simple singular point";
    return false;
  }

  gsVector<T> rhs = gsVector<T>::Zero(n + 1);
  rhs(n) = 1;
  gsVector<T> zeta = gsVector<T>(luA.solve(rhs)).head(n);
  const T zn = zeta.norm();
  const gsVector<T> w = gsVector<T>(luAT.solve(rhs)).head(n);
  if (!(zn > 0) || !zeta.allFinite() || !w.allFinite())
  {
    why = "the null vectors are not finite";
    return false;
  }
  zeta /= zn;
  const T wz = w.dot(zeta);
  if (!(std::abs(wz) > 1e-10 * w.norm()))
  {
    why = "the singular point is not simple (psi^T zeta = 0)";
    return false;
  }
  const gsVector<T> psi = w / wz;
  rhs.head(n) = F;
  rhs(n) = 0;
  const gsVector<T> ut = gsVector<T>(luA.solve(rhs)).head(n);
  if (!ut.allFinite())
  {
    why = "the fundamental tangent is not finite";
    return false;
  }

  // Null-vector test: a regular point is left to the legacy switch
  const T psiN = psi.norm();
  if (!((K0*zeta).norm() <= m_BSTol * K0.norm()))
  {
    why = "the tangent is not singular at the point (null-vector test, BranchSwitchTol)";
    return false;
  }

  // The zeta component of the tangent of the incoming branch is free: align it
  // with the chord of the incoming branch when it is known
  T c0 = 0;
  bool incomingKnown = false;
  if (m_prevKnown && m_Uprev.size() != 0 && m_L != m_Lprev)
  {
    gsVector<T> D;
    if (m_space->difference(m_U, m_Uprev, D) && D.size() == n && D.allFinite())
    {
      c0 = zeta.dot(D / (m_L - m_Lprev) - ut);
      incomingKnown = true;
    }
  }
  const gsVector<T> Psi01 = ut + c0*zeta;

  // Central differences in the fixed chart at U*
  T xhat = 0;
  if (m_space->importCommitted(m_U))
  {
    gsVector<T> xh;
    if (m_space->magnitude(xh) && xh.size() > 0)
      xhat = xh.norm();
  }
  const T r   = m_BSFDStepRel;
  const T eps = r * (std::max)(T(1), xhat);
  gsSparseMatrix<T> Kp, Km;
  gsVector<T> P;
  gsVector<T> c = eps*zeta;
  this->_chartPoint(c, P);
  if (!this->_jacobianAt(P, m_L, Kp))
  {
    why = "the tangent could not be assembled at the finite-difference points";
    return false;
  }
  this->_chartPullBack(c, Kp);
  c = -eps*zeta;
  this->_chartPoint(c, P);
  if (!this->_jacobianAt(P, m_L, Km))
  {
    why = "the tangent could not be assembled at the finite-difference points";
    return false;
  }
  this->_chartPullBack(c, Km);

  // dK/dlambda: zero for the legacy operators, which ignore the load
  gsSparseMatrix<T> dLK;
  const bool loadDependent = !m_djacobian;
  if (loadDependent)
  {
    const T epsL = r * (std::max)(T(1), std::abs(m_L));
    gsSparseMatrix<T> Mp, Mm;
    if (!this->_jacobianAt(m_U, m_L + epsL, Mp) || !this->_jacobianAt(m_U, m_L - epsL, Mm))
    {
      why = "the tangent could not be assembled at the finite-difference loads";
      return false;
    }
    this->_chartPullBack(gsVector<T>::Zero(n), Mp);
    this->_chartPullBack(gsVector<T>::Zero(n), Mm);
    dLK = (Mp - Mm) / (2*epsL);
  }

  const gsVector<T> Kpz = Kp*zeta;
  const gsVector<T> Kmz = Km*zeta;
  const gsVector<T> K0z = K0*zeta;
  const gsVector<T> b2v = (Kpz - Kmz) / (2*eps);
  const gsVector<T> R3  = (Kpz - 2*K0z + Kmz) / (eps*eps);
  const gsVector<T> dLz = loadDependent ? gsVector<T>(dLK*zeta) : gsVector<T>(gsVector<T>::Zero(n));

  const T b11 = psi.dot(dLz + (Kp*Psi01 - Km*Psi01) / (2*eps));
  const T b11u = psi.dot(dLz + (Kp*ut - Km*ut) / (2*eps));
  const T b20 = psi.dot(b2v);
  rhs.head(n) = -(b2v - b20*zeta);
  rhs(n) = 0;
  const gsVector<T> Psi20 = gsVector<T>(luA.solve(rhs)).head(n);
  const T b30 = psi.dot(R3 + 3*((Kp*Psi20 - Km*Psi20) / (2*eps)));

  const bool pitchfork = 100*std::abs(b20/2) < std::abs(b30/6);
  T a02 = 0;
  const T psi01N = Psi01.norm();
  if (!pitchfork && psi01N > 0)
  {
    const T epsU = r * (std::max)(T(1), xhat) / psi01N;
    gsSparseMatrix<T> Np, Nm;
    c = epsU*Psi01;
    this->_chartPoint(c, P);
    if (!this->_jacobianAt(P, m_L, Np))
    {
      why = "the tangent could not be assembled at the finite-difference points";
      return false;
    }
    this->_chartPullBack(c, Np);
    c = -epsU*Psi01;
    this->_chartPoint(c, P);
    if (!this->_jacobianAt(P, m_L, Nm))
    {
      why = "the tangent could not be assembled at the finite-difference points";
      return false;
    }
    this->_chartPullBack(c, Nm);
    gsVector<T> d2 = (Np*Psi01 - Nm*Psi01) / (2*epsU);
    if (loadDependent)
      d2 += 2*gsVector<T>(dLK*Psi01);
    a02 = psi.dot(d2);
  }

  /*
    Fold test. The reduced equation is a delta + b11 x delta + ... = 0, so a
    point whose offset along zeta from a point with psi^T F = 0 is x_off has
    a = psi^T(-F) = b11 x_off to first order, and x_off = |psi^T F|/|b11| is in
    units of the state (zeta is a unit vector of the tangent space). The tangent
    of the fundamental branch enters b11 through its bordered solution ut: the
    zeta component of Psi01 taken from the incoming chord is unbounded at a fold,
    where the chord is parallel to zeta and its load increment vanishes
    (c0 ~ 1/(lambda - lambda_prev)), and would turn b11 into b11u + c0 b20 and
    hide the fold. At a fold x_off is the length over which the tangent changes
    by its own size, not a solve error: decoupled fold ut = 0, b11u = 0 and
    x_off is infinite; coupled fold (F_int = (u - u^3/3, v - u^2/2, w - S))
    x_off = 0.95, independent of S (measured; the zeta component of ut is set
    by the bordering vector, the located eigenvector, and enters through b20).
    The point is a branch point if x_off is at most BranchSwitchFoldTol times the
    length of the last accepted increment, the resolution of the path at the
    point (a located point is only as exact as the extended solve, which is ill
    conditioned at a singular point: it is not tied to its tolerance, toy
    pitchfork with tolerance 1e-10 located at an offset of 6.4e-5). With no
    accepted increment before the point the state magnitude (1 if the space gives
    none) is the scale. A zero or non-finite b11u leaves the decision to the
    cosine between psi and F (and to the singular-normal-form seed).
  */
  const T aAbs   = std::abs(psi.dot(F));
  const T aRel   = aAbs / (psiN * Fn);
  const bool stepKnown = m_BSStepLen > 0;
  const T xscale = stepKnown ? m_BSStepLen : ((xhat > 0) ? xhat : T(1));
  const bool branchPoint = !std::isfinite(b11u) || aRel <= m_BSTol
                           || aAbs <= m_BSFoldTol * xscale * std::abs(b11u);
  m_BSb11u = b11u;
  if (!branchPoint)
  {
    std::ostringstream os;
    os<<"the point is a limit point (fold test, BranchSwitchFoldTol): offset |psi^T F|/|b11| = "<<aAbs/std::abs(b11u)
      <<" exceeds "<<m_BSFoldTol<<" times "<<xscale<<(stepKnown ? ", the last accepted increment" : ", the state magnitude (no previous step)")
      <<"; b11 (tangent not aligned) = "<<b11u<<", b11 (aligned, c0 = "<<c0<<") = "<<b11<<", cosine(psi,F) = "<<aRel;
    why = os.str();
    return false;
  }

  // A path constraint that needs the tangent of the committed point (singular
  // here) gets the direction of the seed from the driver instead
  if (m_driverDirty)
  {
    m_driver->setup();
    m_driverDirty = false;
  }
  gsStepHistory<T> h;
  h.DeltaU     = phi0;
  h.DeltaL     = 0;
  h.length     = 1;
  h.iterations = 0;
  h.valid      = true;
  m_driver->setHistory(h);
  const bool slot = m_constraint->predictorNeedsTangent(m_driver->context());

  m_BSType     = pitchfork ? 1 : 2;
  m_BSTypeNF   = m_BSType;
  m_BSb11      = b11;
  m_BSb20      = b20;
  m_BSb30      = b30;
  m_BSa02      = a02;
  m_BSc0       = c0;
  m_BSa        = aRel;
  m_BSLstar    = m_L;
  m_BSXhat     = xhat;
  m_BSSlot     = slot;
  m_BSzeta     = zeta;
  m_BSpsi      = psi;
  m_BSpsi01    = Psi01;
  m_BSUstar    = m_U;
  if (!incomingKnown && !pitchfork)
    gsWarn<<"gsALMBase::switchBranch: the incoming branch is unknown; the transcritical predictor may follow it.\n";

  m_BSSide = m_BSDirection;
  if (!this->_seedBranchSwitch())
  {
    why = "the predicted point of the new branch cannot be formed for the path constraint";
    return false;
  }

  m_DeltaU    = m_BSDeltaU;
  m_prevKnown = false;
  m_BSPending = true;
  m_BSCheck   = 0;
  m_stability = m_stabilityPrev = 0;
  m_space->importCommitted(m_U);
  m_driver->setLambda(m_L);
  if (m_verbose)
  {
    const T x = m_BSzeta.dot(m_BSDeltaU - m_BSDeltaL*m_BSpsi01);
    gsInfo<<"Branch switch (normal form): type "<<m_BSType<<" (1 pitchfork, 2 transcritical, 3 null vector)";
    if (m_BSType == 1)
      gsInfo<<(m_BSb11*m_BSb30 < 0 ? ", supercritical" : ", subcritical");
    gsInfo<<", a = "<<m_BSa<<", b11 = "<<m_BSb11<<", b20 = "<<m_BSb20<<", b30 = "<<m_BSb30<<", a02 = "<<m_BSa02
          <<", c0 = "<<m_BSc0<<", x = "<<x<<", delta = "<<m_BSDeltaL<<"\n";
  }
  return true;
}

/*
  The predicted point (DU, DL) of the new branch for the present step length
  s, sized such that the distance of the constraint is s. It is written to the
  step history (secant predictors) and, when the constraint needs the tangent
  of the committed point (m_BSSlot), to the first-step predictor of the driver.
  Returns false if the seed cannot be formed for the constraint. Cost: O(n)
  per evaluation of the distance, at most about 400 of them.
*/
template <class T>
bool gsALMBase<T>::_seedBranchSwitch()
{
  const T s = m_driver->controller().length();
  if (!m_constraint || !(s > 0) || !std::isfinite(s) || m_BSzeta.size() != m_numDof || m_BSpsi01.size() != m_numDof)
    return false;
  const T dir = T(m_BSSide);
  const T af  = m_BSAmpFactor;
  const T b11 = m_BSb11, b20 = m_BSb20, b30 = m_BSb30, a02 = m_BSa02;

  index_t type = m_BSTypeNF;
  T sigma = 0, rho = 0;
  if (type == 1)
  {
    const T pr = b11*b30;
    if (pr != 0 && std::isfinite(pr))
      sigma = (pr > 0) ? T(-1) : T(1);
    else
      type = 3;
  }
  else if (type == 2)
  {
    const T disc = b11*b11 - a02*b20;
    if (b20 != 0 && disc >= 0 && std::isfinite(disc) && std::isfinite(b20))
    {
      const T q  = std::sqrt(disc);
      const T r1 = (-b11 + q) / b20;
      const T r2 = (-b11 - q) / b20;
      rho = (std::abs(r1) >= std::abs(r2)) ? r1 : r2;
      if (!std::isfinite(rho))
        type = 3;
    }
    else
      type = 3;
  }
  else
    type = 3;

  // The point of the branch at the parameter t > 0: DU = delta Psi01 + x zeta
  gsVector<T> DU;
  T DL = 0;
  auto branch = [&](T t)
  {
    if (type == 1)
    {
      DL = sigma*t;
      DU = DL*m_BSpsi01 + (dir*af*std::sqrt(6*t*std::abs(b11/b30)))*m_BSzeta;
    }
    else if (type == 2)
    {
      DL = dir*t;
      DU = DL*m_BSpsi01 + (af*rho*DL)*m_BSzeta;
    }
    else
    {
      DL = 0;
      DU = (dir*t)*m_BSzeta;
    }
  };
  auto dist = [&](T t) -> T
  {
    branch(t);
    return m_constraint->distance(DU, DL);
  };

  T t = 0;
  bool ok = false;
  if (type == 1)
  {
    T tl = s, th = s;
    bool bracketed = false;
    if (dist(s) < s)
    {
      for (index_t k = 0; k < 200 && !bracketed; ++k)
      {
        tl = th;
        th *= 2;
        bracketed = (dist(th) >= s);
      }
    }
    else
    {
      for (index_t k = 0; k < 200 && !bracketed; ++k)
      {
        th = tl;
        tl *= T(0.5);
        bracketed = (dist(tl) < s);
      }
    }
    if (bracketed)
    {
      for (index_t k = 0; k < 200 && !ok; ++k)
      {
        t = T(0.5)*(tl + th);
        const T d = dist(t);
        if (std::abs(d - s) <= T(1e-12)*s)
          ok = true;
        else if (d < s)
          tl = t;
        else
          th = t;
      }
    }
    if (!ok)
      type = 3;
  }
  if (type != 1)
  {
    const T d1 = dist(1);
    ok = d1 > 0 && std::isfinite(d1);
    t = ok ? s / d1 : T(0);
  }
  if (!ok)
    return false;
  branch(t);
  if (type == 3 && m_BSType != 3)
    gsWarn<<"gsALMBase::switchBranch: singular normal form; seeding along the null vector.\n";
  m_BSType = type;

  if (!DU.allFinite() || !std::isfinite(DL))
    return false;
  if (m_BSSlot)
  {
    // The predictor takes the secant DU/DL of the seed in place of K^{-1}F
    if (!(DL != 0))
    {
      gsWarn<<"gsALMBase::switchBranch: the path constraint needs the tangent of the singular point and the seed has no load increment; the legacy switch is used.\n";
      return false;
    }
    if (m_constraint->stepIsLoadIncrement() && !(DL > 0))
    {
      gsWarn<<"gsALMBase::switchBranch: load control cannot follow a branch of decreasing load; the legacy switch is used.\n";
      return false;
    }
  }

  const T xamp = std::abs(m_BSzeta.dot(DU - DL*m_BSpsi01));
  if (xamp > T(0.1) * (std::max)(T(1), m_BSXhat))
    gsWarn<<"gsALMBase::switchBranch: large normal-form amplitude "<<xamp<<"; reduce the arc length.\n";

  gsStepHistory<T> h;
  h.DeltaU     = DU;
  h.DeltaL     = DL;
  h.length     = s;
  h.iterations = 0;
  h.valid      = true;
  m_driver->setHistory(h);
  if (m_BSSlot)
    m_driver->setFirstStepPredictor(DU, DL);
  else
    m_driver->clearFirstStepPredictor();

  const T dn = DU.norm();
  m_BSDeltaU    = DU;
  m_BSDeltaL    = DL;
  m_BSRatioPred = (dn > 0) ? std::abs(m_BSzeta.dot(DU)) / dn : T(0);
  m_DeltaUold   = DU;
  m_DeltaLold   = DL;
  return true;
}

// The first step after the normal-form switch must have left the fundamental
// branch: its component along the null vector is compared with the seed's.
template <class T>
void gsALMBase<T>::_checkBranchSwitch()
{
  m_BSPending = false;
  gsVector<T> D;
  if (m_BSUstar.size() == 0 || m_BSzeta.size() != m_numDof || !m_space->difference(m_U, m_BSUstar, D) || !(D.norm() > 0))
  {
    m_BSCheck = 0;
    return;
  }
  const T rObs = std::abs(m_BSzeta.dot(D)) / D.norm();
  m_BSCheck = (rObs >= m_BSCheckRatio * m_BSRatioPred) ? 1 : -1;
  if (m_BSCheck < 0)
  {
    gsWarn<<"gsALMBase::switchBranch: the first step after the branch switch returned to the fundamental branch (|zeta^T DU|/|DU| = "<<rObs<<", predicted "<<m_BSRatioPred<<").\n";
    m_note += (m_note.empty() ? "" : "; ") + std::string("branch switch: the first step returned to the fundamental branch");
  }
}

template <class T>
void gsALMBase<T>::_switchBranchLegacy()
{
  if (m_constraint && !m_space->copyable())
  {
    gsWarn<<"switchBranch needs a copyable state space.\n";
    return;
  }

  m_V.normalize();
  real_t lenPhi = m_V.norm();
  real_t xi = lenPhi/m_tau;
  // gsInfo<<xi<<"\n";
  m_DeltaU = xi*m_V;

  if (m_constraint)
  {
    // the increment is a tangent vector at the present point: move the state through the space
    const bool ok = m_space->importCommitted(m_U) && m_space->apply(m_DeltaU, T(1)) && m_space->commit();
    if (ok)
      this->_refreshMirror();
    else
    {
      m_space->rollback();
      gsWarn<<"switchBranch: the state space refused the branch-switch increment.\n";
    }
    m_driver->setLambda(m_L);
    m_prevKnown = false;
    m_driver->resetHistory();
  }
  else
    m_U = m_U + m_DeltaU;

  m_DeltaLold = 0.0;
  m_DeltaUold.setZero();
  m_stability = m_stabilityPrev = 0;
  m_BSPending = false;
  m_BSCheck = 0;
  m_BSType = 0;
}

// ------------------------------------------------------------------------------------------------------------
// ---------------------------------------Output functions-----------------------------------------------------
// ------------------------------------------------------------------------------------------------------------

template <class T>
void gsALMBase<T>::_initOutputExtended()
{
  gsInfo<<"\t";
  gsInfo<<std::setw(4)<<std::left<<"It.";
  gsInfo<<std::setw(17)<<std::left<<"Res. F";
  gsInfo<<std::setw(17)<<std::left<<"|dU|/|Du|";
  gsInfo<<std::setw(17)<<std::left<<"dL/DL";
  gsInfo<<std::setw(17)<<std::left<<"K_T * φ";
  gsInfo<<std::setw(17)<<std::left<<"|U|";
  gsInfo<<std::setw(17)<<std::left<<"|φ|";
  gsInfo<<std::setw(17)<<std::left<<"L";
  gsInfo<<std::setw(17)<<std::left<<"|DU|";
  gsInfo<<std::setw(17)<<std::left<<"|Dφ|";
  gsInfo<<std::setw(17)<<std::left<<"DL";
  gsInfo<<std::setw(17)<<std::left<<"|dU|";
  gsInfo<<std::setw(17)<<std::left<<"|dφ|";
  gsInfo<<std::setw(17)<<std::left<<"dL";
  gsInfo<<std::setw(17)<<std::left<<"Dmin";
  gsInfo<<std::setw(17)<<std::left<<"note";
  gsInfo<<"\n";

  m_note = "";
}

template <class T>
void gsALMBase<T>::_stepOutputExtended()
{
  gsInfo<<"\t";
  gsInfo<<std::setw(4)<<std::left<<m_numExtendedIterations - 1;
  gsInfo<<std::setw(17)<<std::left<<m_residueF;
  gsInfo<<std::setw(17)<<std::left<<m_residueU;
  gsInfo<<std::setw(17)<<std::left<<m_residueL;
  gsInfo<<std::setw(17)<<std::left<<m_residueKTPhi;
  gsInfo<<std::setw(17)<<std::left<<(m_U).norm();
  gsInfo<<std::setw(17)<<std::left<<(m_V).norm();
  gsInfo<<std::setw(17)<<std::left<<(m_L);
  gsInfo<<std::setw(17)<<std::left<<m_DeltaU.norm();
  gsInfo<<std::setw(17)<<std::left<<m_DeltaV.norm();
  gsInfo<<std::setw(17)<<std::left<<m_DeltaL;
  gsInfo<<std::setw(17)<<std::left<<m_deltaU.norm();
  gsInfo<<std::setw(17)<<std::left<<m_deltaV.norm();
  gsInfo<<std::setw(17)<<std::left<<m_deltaL;
  gsInfo<<std::setw(17)<<std::left<<_bisectionTerminationFunction(m_U,false);
  gsInfo<<std::setw(17)<<std::left<<m_note;
  gsInfo<<"\n";

  m_note = "";
}

} // namespace gismo
