 /** @file gsALMExplorationAdapter.h

    @brief Puts a gsALMBase arc-length solver behind the gsALMExplorationSolver interface.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)
*/

#pragma once

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMBase.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMExplorationSolver.h>

namespace gismo
{

/**
    @brief A gsALMBase solver behind gsALMExplorationSolver. Non-owning.

    Every member forwards to the gsALMBase member(s) named in its comment, so the explorer drives
    the solver through its public virtuals and a subclass that overrides them is honoured. Where
    gsALMBase has arguments the interface does not, the adapter fixes them:
    computeStability(true), isBifurcation(true) and computeSingularPoint(U, L, false, false, false)
    (no branch switch and no re-classification of the point; with testPoint false the
    jacobian flag is inert).
    The three option reads (iteration budget, composite singular-point test, perturbation) go to
    the options of the wrapped solver, which stay the caller's to set.
    gsALMBase itself runs on copies of these three options, which only applyOptions() or
    setOptions() refresh, so apply the options to the solver before handing the adapter to the
    explorer; otherwise the values read here can differ from the ones the solver uses.

    The adapter does not own the solver, which must outlive it.

    @tparam T coefficient type

    @ingroup gsALMSolvers
*/
template <class T>
class gsALMExplorationAdapter : public gsALMExplorationSolver<T>
{
    typedef gsALMExplorationSolver<T> Base;

public:
    /// Wraps \a solver (non-owning, must not be null).
    explicit gsALMExplorationAdapter(gsALMBase<T> * solver)
    : m_solver(solver)
    {
        GISMO_ENSURE(m_solver != nullptr, "gsALMExplorationAdapter: solver pointer is null.");
    }

    void setSolution(const gsVector<T> & U, const T & L) override
    { m_solver->setSolution(U, L); }                          ///< gsALMBase::setSolution

    void setPrevious(const gsVector<T> & U, const T & L) override
    { m_solver->setPrevious(U, L); }                          ///< gsALMBase::setPrevious

    void setLength(T length) override
    { m_solver->setLength(length); }                          ///< gsALMBase::setLength(T)

    void setIndicator(T indicator) override
    { m_solver->setIndicator(indicator); }                    ///< gsALMBase::setIndicator

    const gsVector<T> & solutionU() const override
    { return m_solver->solutionU(); }                         ///< gsALMBase::solutionU

    T solutionL() const override
    { return m_solver->solutionL(); }                         ///< gsALMBase::solutionL

    gsStatus step() override
    { return m_solver->step(); }                              ///< gsALMBase::step

    index_t numIterations() const override
    { return m_solver->numIterations(); }                     ///< gsALMBase::numIterations

    index_t maxIterations() const override
    { return m_solver->options().getInt("MaxIter"); }         ///< option "MaxIter" of gsALMBase::options

    gsStatus computeStability() override
    { return m_solver->computeStability(true); }              ///< gsALMBase::computeStability(true)

    T indicator() const override
    { return m_solver->indicator(); }                         ///< gsALMBase::indicator

    index_t negatives() const override
    { return m_solver->negatives(); }                         ///< gsALMBase::negatives

    bool isBifurcation() override
    { return m_solver->isBifurcation(true); }                 ///< gsALMBase::isBifurcation(true)

    /// gsALMBase::singularPointVerdict, mapped enumerator by enumerator.
    typename Base::singularPoint::type singularPointVerdict() const override
    {
        const index_t v = m_solver->singularPointVerdict();
        switch (v)
        {
        case gsALMBase<T>::SPverdict::NotTested:  return Base::singularPoint::NotTested;
        case gsALMBase<T>::SPverdict::Unresolved: return Base::singularPoint::Unresolved;
        case gsALMBase<T>::SPverdict::Limit:      return Base::singularPoint::Limit;
        case gsALMBase<T>::SPverdict::Branch:     return Base::singularPoint::Branch;
        default:
            GISMO_ERROR("gsALMExplorationAdapter: unknown singular-point verdict " << v);
        }
    }

    gsStatus computeSingularPoint(const gsVector<T> & U, const T & L) override
    { return m_solver->computeSingularPoint(U, L, false, false, false); }
    ///< gsALMBase::computeSingularPoint(U, L, switchBranch=false, jacobian=false, testPoint=false)

    const gsVector<T> & criticalMode() const override
    { return m_solver->solutionV(); }                         ///< gsALMBase::solutionV

    bool compositeSingularPoint() const override
    { return m_solver->options().getSwitch("SingularPointComposite"); }
    ///< option "SingularPointComposite" of gsALMBase::options

    T perturbation() const override
    { return m_solver->options().getReal("Perturbation"); }   ///< option "Perturbation" of gsALMBase::options

    /// gsALMBase::computeBranchTangent, outcome mapped enumerator by enumerator.
    typename Base::branchTangent::type
    computeBranchTangent(const gsVector<T> & Ustar, const T & Lstar, const gsVector<T> & phi1,
                         const gsVector<T> & tangentU0, const T & tangentL0,
                         gsVector<T> & tau1U, T & tau1L) override
    {
        const typename gsALMBase<T>::branchTangent::type bt =
            m_solver->computeBranchTangent(Ustar, Lstar, phi1, tangentU0, tangentL0, tau1U, tau1L);
        switch (bt)
        {
        case gsALMBase<T>::branchTangent::Success:        return Base::branchTangent::Success;
        case gsALMBase<T>::branchTangent::TrivialBranch:  return Base::branchTangent::TrivialBranch;
        case gsALMBase<T>::branchTangent::ModeUnresolved: return Base::branchTangent::ModeUnresolved;
        case gsALMBase<T>::branchTangent::Degenerate:     return Base::branchTangent::Degenerate;
        case gsALMBase<T>::branchTangent::AssemblyFailed: return Base::branchTangent::AssemblyFailed;
        default:
            GISMO_ERROR("gsALMExplorationAdapter: unknown branch-tangent outcome " << static_cast<int>(bt));
        }
    }

    /// Previous point, previous arc length, step flag, indicator, inertia and previous stability of
    /// the wrapped solver (gsALMBase::solutionUPrev, solutionLPrev, getLengthPrev, stepTaken,
    /// indicator, negatives, stabilityPrev).
    void printHistory(std::ostream & os) const override
    {
        os << "|Uprev|=" << m_solver->solutionUPrev().norm()
           << ", Lprev=" << m_solver->solutionLPrev()
           << ", lengthPrev=" << m_solver->getLengthPrev()
           << ", stepTaken=" << m_solver->stepTaken()
           << ", indicator=" << m_solver->indicator()
           << ", negatives=" << m_solver->negatives()
           << ", stabilityPrev=" << m_solver->stabilityPrev();
    }

    T foldTestFunction() const override
    { return m_solver->foldTestFunction(); }                  ///< gsALMBase::foldTestFunction

protected:
    gsALMBase<T> * m_solver;
};

} // namespace gismo
