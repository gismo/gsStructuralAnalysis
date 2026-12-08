 /** @file gsALMExplorationSolver.h

    @brief Interface of what the landscape explorer gsALMExploration asks of a continuation solver.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)
*/

#pragma once

#include <limits>
#include <ostream>

#include <gsCore/gsLinearAlgebra.h>
#include <gsStructuralAnalysis/src/gsStructuralAnalysisTools/gsStructuralAnalysisTypes.h>

namespace gismo
{

/**
    @brief What gsALMExploration asks of a continuation solver.

    The interface is complete: the explorer holds nothing else of its solver. Each member is one
    request of the explorer; the order in which the explorer issues the state setters
    (setSolution, setPrevious, setLength, setIndicator) is part of the contract and is documented
    in gsALMExploration. gsALMExplorationAdapter puts a gsALMBase solver behind this interface.

    The two diagnostic members, printHistory() and foldTestFunction(), are optional: they feed
    verbose output only, and a solver that cannot serve them keeps the defaults.

    @tparam T coefficient type

    @ingroup gsALMSolvers
*/
template <class T>
class gsALMExplorationSolver
{
public:
    /// Outcome of the limit-versus-branch classification of a located singular point.
    struct singularPoint { enum type { NotTested = -2, Unresolved = -1, Limit = 0, Branch = 1 }; };
    /// Outcome of the branch-tangent computation at a simple branch point.
    struct branchTangent { enum type { Success, TrivialBranch, ModeUnresolved, Degenerate, AssemblyFailed }; };

    /// Destructor.
    virtual ~gsALMExplorationSolver() { }

    /// @name State. The order of these four calls is part of the contract, see gsALMExploration.
    ///@{
    /// Installs the current point \a U, \a L.
    virtual void setSolution (const gsVector<T> & U, const T & L) = 0;
    /// Installs the previous point \a U, \a L.
    virtual void setPrevious (const gsVector<T> & U, const T & L) = 0;
    /// Sets the arc length of the next step.
    virtual void setLength   (T length) = 0;
    /// Sets the stability memory (sign of the indicator at the previous point).
    virtual void setIndicator(T indicator) = 0;
    /// Displacement part of the current point.
    virtual const gsVector<T> & solutionU() const = 0;
    /// Load-parameter part of the current point.
    virtual T                   solutionL() const = 0;
    ///@}

    /// @name Stepping
    ///@{
    /// Takes one predictor-corrector step from the installed state.
    virtual gsStatus step() = 0;
    virtual index_t  numIterations() const = 0;   ///< corrector iterations of the last step
    virtual index_t  maxIterations() const = 0;   ///< iteration budget of a step
    ///@}

    /// @name Stability
    ///@{
    virtual gsStatus computeStability() = 0;      ///< assemble and factorize at the current point
    virtual T        indicator() const = 0;       ///< sign gives stability
    virtual index_t  negatives() const = 0;       ///< inertia: number of negative pivots or eigenvalues
    ///@}

    /// @name Singular points
    ///@{
    virtual bool     isBifurcation() = 0;                                 ///< true for a branch point
    virtual typename singularPoint::type singularPointVerdict() const = 0;///< of the last isBifurcation()
    /// Refines the singular point near \a U, \a L. gsALMExploration calls it only right after
    /// isBifurcation() classified that same point, so an implementation may start from the
    /// critical mode that classification computed.
    virtual gsStatus computeSingularPoint(const gsVector<T> & U, const T & L) = 0;
    virtual const gsVector<T> & criticalMode() const = 0;                 ///< after computeSingularPoint
    virtual bool     compositeSingularPoint() const = 0;                  ///< residual tolerances also tested
    virtual T        perturbation() const = 0;                            ///< scale of the default branch escape
    /// Computes the emanating tangent \a tau1U, \a tau1L at the branch point \a Ustar, \a Lstar with
    /// critical mode \a phi1 and incoming secant \a tangentU0, \a tangentL0.
    virtual typename branchTangent::type
    computeBranchTangent(const gsVector<T> & Ustar, const T & Lstar, const gsVector<T> & phi1,
                         const gsVector<T> & tangentU0, const T & tangentL0,
                         gsVector<T> & tau1U, T & tau1L) = 0;
    ///@}

    /// @name Diagnostics. Optional: a solver that cannot serve them keeps the defaults.
    ///@{
    virtual void printHistory(std::ostream & os) const { }   ///< previous point, length, indicator, inertia
    virtual T    foldTestFunction() const { return std::numeric_limits<T>::quiet_NaN(); }  ///< NaN: unavailable
    ///@}
};

} // namespace gismo
