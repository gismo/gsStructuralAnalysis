 /** @file gsContinuationProblem.h

    @brief The problem definition of the solver driver: residual, tangent
    stiffness and optional load direction as closures.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst (2019-..., TU Delft)
*/

#pragma once
#include <functional>

#include <gsCore/gsLinearAlgebra.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsSolverDriverTypes.h>

namespace gismo
{

/**
   @brief Closures that define a nonlinear problem
   \f$R(U,\lambda) = \lambda F_{ext} - F_{int}(U) = 0\f$ for the solver driver.

   Every op is evaluated at the client's current working state, which is
   reached only through the gsStateSpace; no \f$U\f$ argument exists. Every op
   returns false on failure instead of throwing; the driver maps a false to a
   gsSolverReport with status AssemblyError and failedOp Residual, Jacobian or
   LoadDirection.

   Sign convention: the residual is \f$R = \lambda F - F_{int}\f$ and the
   Jacobian is the tangent stiffness \f$K = \partial F_{int}/\partial U =
   -\partial R/\partial U\f$, so a Newton correction solves
   \f$K\,\delta U = R\f$. This is the sign of the Jacobian_t of the gsALM* and
   gsStaticNewton classes. The gsALMBase facade negates the user's
   ALResidual_t (\f$F_{int} - \lambda F_{ext}\f$); gsStaticNewton and
   dynamic-relaxation facades pass theirs (\f$\lambda F_{ext} - F_{int}\f$)
   through unchanged.

   @tparam T coefficient type

   \ingroup gsStructuralAnalysis
*/
template<class T>
struct gsContinuationProblem
{
    /// Writes \f$R = \lambda F_{ext} - F_{int}(\text{working})\f$ of tangent
    /// size into @a R. Applies the Dirichlet ramp for @a lambda itself (there
    /// is no setLoadFactor). @a mode is passed explicitly by the driver
    /// (std::function cannot carry a default argument); with
    /// gsEvalMode::Probe the op must not record state for a later commit.
    typedef std::function<bool(T lambda, gsVector<T>& R, gsEvalMode mode)> Residual_t;

    /// Writes the tangent stiffness \f$K = \partial F_{int}/\partial U =
    /// -\partial R/\partial U\f$, n x n, linearised consistently with
    /// gsStateSpace::apply, so that a Newton correction solves
    /// \f$K\,\delta = R\f$.
    typedef std::function<bool(T lambda, gsSparseMatrix<T>& K)> Jacobian_t;

    /// Writes \f$\partial R/\partial\lambda\f$ of tangent size into @a dRdl.
    typedef std::function<bool(T lambda, gsVector<T>& dRdl)> LoadDirection_t;

    Residual_t      residual;       ///< Required
    Jacobian_t      jacobian;       ///< Required
    LoadDirection_t loadDirection;  ///< Optional, for follower loads or lambda-dependent Dirichlet data; empty means \f$\partial R/\partial\lambda = F\f$
    gsVector<T>     F;              ///< Reference external force, tangent size
};

/**
   @brief Closures that define a second-order problem
   \f$M\ddot U + F_d(U,\dot U) + F_{int}(U) = F_{ext}(t)\f$ for gsTimeDriver.

   The residual, jacobian and the closures below are evaluated at the
   client's working state, reached only through the gsStateSpace; the
   velocity enters the damping closures as an argument because it is not part
   of the state space.

   - <tt>residual(t, R, mode)</tt> writes \f$R = F_{ext}(t) - F_{int}(\text{working})\f$ and
     <tt>jacobian(t, K)</tt> writes \f$K = \partial F_{int}/\partial U\f$ at
     the working state. These are the inherited ops of gsContinuationProblem,
     with the lambda argument read as the time \f$t\f$. External forcing
     \f$F_{ext}(t)\f$ enters only through <tt>residual</tt>.
   - The inherited members F and loadDirection are not used by gsTimeDriver.
   - Signs: M, C and K are positive (semi)definite; the driver solves
     \f$(M + h\gamma c\,C + h^2\beta c\,K)\,\delta A = r\f$ with
     \f$r = R - F_d - M A\f$.
   - A velocity-dependent force, such as the gyroscopic force \f$g(q,v)\f$ of
     a rod with its tangent \f$C_g = \partial g/\partial v\f$, is given
     through <tt>dampingForce</tt> and <tt>damping</tt>.

   @tparam T coefficient type

   \ingroup gsStructuralAnalysis
*/
template<class T>
struct gsDynamicProblem : public gsContinuationProblem<T>
{
    /// Writes the mass matrix at the working state and time @a t, n x n,
    /// symmetric positive (semi)definite
    typedef std::function<bool(T t, gsSparseMatrix<T>& M)> Mass_t;
    /// Writes the damping tangent \f$C = \partial F_d/\partial V\f$ at the
    /// working state, time @a t and velocity @a V, n x n
    typedef std::function<bool(T t, const gsVector<T>& V, gsSparseMatrix<T>& C)> Damping_t;
    /// Writes the damping force \f$F_d(\text{working}, V)\f$ at time @a t, tangent size
    typedef std::function<bool(T t, const gsVector<T>& V, gsVector<T>& Fd)> DampingForce_t;

    gsDynamicProblem() {}
    /// Takes residual and jacobian of @a P; their lambda argument is read as the time t
    explicit gsDynamicProblem(const gsContinuationProblem<T>& P) : gsContinuationProblem<T>(P) {}

    Mass_t         mass;          ///< Required
    /// Optional damping tangent \f$C = \partial F_d/\partial V\f$. If empty,
    /// C is left out of the iteration matrix and \f$F_d\f$ comes from
    /// <tt>dampingForce</tt>; with both empty, \f$C = 0\f$ and \f$F_d = 0\f$.
    /// With <tt>dampingForce</tt> set and <tt>damping</tt> empty, the residual
    /// is unchanged, so a converged step is the same point, but when \f$F_d\f$
    /// depends on V the iteration matrix misses \f$\partial F_d/\partial V\f$
    /// and Newton converges more slowly (no longer quadratically).
    Damping_t      damping;
    DampingForce_t dampingForce;  ///< Optional; empty means \f$F_d = C V\f$ (C from <tt>damping</tt> at the same evaluation)
};

} // namespace gismo
