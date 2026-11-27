![GitHub commits since latest release](https://img.shields.io/github/commits-since/gismo/gsStructuralAnalysis/latest?color=008A00)
![GitHub commit activity](https://img.shields.io/github/commit-activity/m/gismo/gsStructuralAnalysis?color=008A00)


# gsStructuralAnalysis

Module for structural analysis with solids ([`gsElasticity`](https://github.com/gismo/gsElasticity/)) or Kirchhoff-Love shells ([`gsKLShell`](https://github.com/gismo/gsKLShell/src/)).

|CMake flags|```-DGISMO_OPTIONAL="<other submodules>;gsStructuralAnalysis;gsSpectra"```|
|--:|---|
|License|![GitHub License](https://img.shields.io/github/license/gismo/gismo?color=008A00)|
|DOI|[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.15167527.svg)](https://doi.org/10.5281/zenodo.15167527)|
|OS support|Linux, Windows, macOS|
|Build status| [![ci](https://github.com/gismo/gsStructuralAnalysis/actions/workflows/ci.yml/badge.svg)](https://github.com/gismo/gsStructuralAnalysis/actions/workflows/ci.yml) |
|Developers/maintainers| [![Static Badge](https://img.shields.io/badge/@hverhelst-008A00)](https://github.com/hverhelst) [![Static Badge](https://img.shields.io/badge/@Crazy--Rich--Meghan-008A00)](https://github.com/Crazy-Rich-Meghan)|

#### Dependencies
`gsSpectra` via `-cmake . -DGISMO_OPTIONAL="<other submodules>;gsSpectra"`. The use of `gsSpectra` is not required, but strongly adviced. 

#### Installation
```
cd path/to/build/dir
cmake . -DGISMO_OPTIONAL="<other submodules>;gsStructuralAnalysis;gsSpectra"
make
```

***

#### Use of the `gsStructuralAnalysis` module
The `gsStructuralAnalysis` module provides the following analysis tools:
* `gsStaticNewton`, `gsStaticDR`&nbsp;&nbsp;Nonlinear static analysis (`src/gsStaticSolvers/`): Newton iterations, and dynamic relaxation. They require a (nonlinear) stiffness matrix and a right-hand side (residual for nonlinear).
* `gsModalSolver`&nbsp;&nbsp;Solves the vibration problem to find eigenfrequencies and mode shapes given linear mass and stiffness matrices.
* `gsBucklingSolver`&nbsp;&nbsp;Solves the buckling eigenvalue problem given a solution **u** from a linear analysis, the linear stiffness matrix and the jacobian given **u**.
* `gsALMBase` and its derived classes (`gsALMLoadControl`, `gsALMRiks`, `gsALMCrisfield`, `gsALMConsistentCrisfield`)&nbsp;&nbsp;Used for nonlinear buckling analysis (i.e. *post buckling analysis*). They include arc-length schemes, extended arc-length methods and branch-switching methods.
* `gsAPALM`&nbsp;&nbsp;Parallel implementation of the arc-length method.
* `gsDynamicNewmark` and the other solvers in `src/gsDynamicSolvers/`&nbsp;&nbsp;Solve the (nonlinear) second-order structural dynamics problem. Generalized-alpha is available through `gsTimeDriver`.

All the tools in the `gsStructuralAnalysis` module take structural mass matrices, (linear/nonlinear) stiffness matrices and forcing vectors/jacobians. The nonlinear modules typically work with jacobians and residuals of the following form (example using `gsThinShellAssembler`):
* Jacobian with solution **u**; K(**u**):
```cpp
gsStructuralAnalysisOps<real_t>::Jacobian_t Jacobian = [&assembler,&mp_def](gsVector<real_t> const &x, gsSparseMatrix<real_t> & m)
{
    ThinShellAssemblerStatus status;
    assembler->constructSolution(x,mp_def);
    status = assembler->assembleMatrix(mp_def);
    m = assembler->matrix();
    return status == ThinShellAssemblerStatus::Success;
};
```
* Residual with solution **u**; R(**u**) = **F**ext - **F**int(**u**):
```cpp
gsStructuralAnalysisOps<real_t>::Residual_t Residual = [&assembler,&mp_def](gsVector<real_t> const &x, gsVector<real_t> & result)
{
    ThinShellAssemblerStatus status;
    assembler->constructSolution(x,mp_def);
    status = assembler->assembleVector(mp_def);
    result = assembler->rhs();
    return status == ThinShellAssemblerStatus::Success;
};
```
* Arc-length method residual with solution **u**, load factor lambda and linear forcing vector **F**; R(**u**,lambda,**F**) = **F**int(**u**) - lambda **F** (the sign of the `gsALM*` classes, see [Residual sign conventions](#residual-sign-conventions)):
```cpp
gsStructuralAnalysisOps<real_t>::ALResidual_t ALResidual = [&assembler,&mp_def,&force](gsVector<real_t> const &x, real_t lambda, gsVector<real_t> & result)
{
    assembler->constructSolution(x,mp_def);
    ThinShellAssemblerStatus status = assembler->assembleVector(mp_def);
    gsVector<real_t> Fint = -(assembler->rhs() - force);
    result = Fint - lambda * force;
    return status == ThinShellAssemblerStatus::Success;
};
```

Where the `std::function` types are the ones accepted by the gsStructuralAnalysis module. See the `struct` `gsStructuralAnalysisOps` in the file `gsStructuralAnalysisTools/gsStructuralAnalysisTypes.h`.

***

#### Architecture of the nonlinear solvers
All nonlinear solvers of the module run on two drivers in `src/gsSolverDriver/`. A driver reaches the solution state only through a state-space interface (`gsStateSpace`), so the same solvers work for additive vector states and for manifold states such as the positions and rotations of a rod. The drivers raise no exception of their own during a step: every operation returns a `gsStatus` and fills a `gsSolverReport` (status, failed operation, step, iteration, note). Their own exceptions (`GISMO_ENSURE`) occur only in the setters and in `setup()`, and for `gsTimeDriver` also in its constructor and in `makeNewmarkGate()`; an exception thrown by a problem closure propagates.

##### `gsContinuationDriver<T>`
Advances the solution of R(U, lambda) = lambda F - Fint(U) = 0 along a path, one constrained predictor-corrector step at a time. It is composed of
* a path constraint (`gsPathConstraint`): `gsFixedConstraint`, `gsLoadConstraint`, `gsDisplacementConstraint`, `gsRiksConstraint`, `gsCrisfieldConstraint`, `gsConsistentCrisfieldConstraint`;
* a convergence-test tree (`gsConvergenceTest`): leaves `gsRelResidualTest`, `gsAbsResidualTest`, `gsRelUpdateTest`, `gsGuardedRelResidualTest`, `gsCurrentRelUpdateTest`, `gsPathConstraintTest`, `gsMinIterTest`, `gsMaxIterTest`, `gsDivergedTest`, `gsRoundoffFloorTest`, combined with `gsAllTest` and `gsAnyTest`. The tree must contain a `gsMaxIterTest`, which guarantees termination;
* a step controller (`gsStepController`), a Newton corrector (`gsNewtonCorrector`: refactorization schedule and relaxation) and a tangent solver (`gsTangentSolver`) that factorizes once per assembled Jacobian.

The driver is configured through typed setters, not through an option list: `setConstraint`, `setTest`, `controller()`, `corrector()`, `linearSolver()`, `setSecantPredictor`, `addObserver`, `setPreStep`, `setPostIteration`, `setFirstStepPredictor`. Then `setup()`, and `step()` for one step with retries or `solve(lambdaEnd)` to step until the load factor reaches `lambdaEnd` (load-increment constraints only). A pure `step(from, hist, ds, to, histOut)` overload leaves the driver's own state untouched (copyable state spaces only). `lambda()`, `history()` and `report()` read the result, and `assembleCommittedTangent()` assembles and factorizes the tangent at the committed point, for stability tests.

The problem is a set of closures (`gsContinuationProblem<T>`): `residual(lambda, R, gsEvalMode)`, `jacobian(lambda, K)`, an optional `loadDirection(lambda, dRdlambda)` and the load vector `F`. `gsEvalMode::Probe` marks an evaluation whose side effects (history variables) must not be kept; `gsEvalMode::Accept` one that may be committed.

##### `gsTimeDriver<T>`
Generalized-alpha time integration (Arnold and Bruls, *Multibody Syst. Dyn.*, 2007) of M A + Fd(U,V) + Fint(U) = Fext(t) over a `gsDynamicProblem<T>`. The problem adds `mass(t, M)`, a `damping(t, V, C)` matrix and/or a `dampingForce(t, V, Fd)` to a `gsContinuationProblem` (a `gsDynamicProblem` can be built from one).
* `setParameters(alphaM, alphaF, beta, gamma)` or `setRhoInf(rho)` (Chung-Hulbert family with spectral radius `rho` at infinite frequency, 0 <= rho <= 1). The defaults are (0, 0, 1/4, 1/2), i.e. trapezoidal Newmark, with the test `makeNewmarkGate(1e-3, 1e-6, 100)` and quasi-Newton off (`setQuasi`).
* `setTime`, `setVelocity`, `setAcceleration` set the initial data, `setup()` checks the configuration, `step(dt)` advances one time step and `time()`, `velocity()`, `acceleration()` read the result. A pure `step(t, dt, U, V, A, Abar, report)` is available for copyable state spaces.
* A failed step is rolled back: the time, velocity and accelerations stay unchanged. The configuration is re-applied from the committed state at every Newton evaluation.

##### State spaces (`gsStateSpace<T>`)
The state keeps a *committed* and a *working* copy. The drivers only see increments in the *tangent space* (of size `tangentSize()`, the number of unknowns of the residual), never the state itself. Every step begins with `rollback()`; `apply(dU, s)` updates the working copy, `commit()` makes it the committed one.

| member | role |
|---|---|
| `tangentSize()`, `apply(dU, s)`, `commit()`, `rollback()` | required |
| `copyable()`, `exportWorking(U)`, `importCommitted(U)` | optional: read and write the state in exported coordinates (the export size may exceed `tangentSize()` on a manifold) |
| `magnitude(xhat)` | optional: size of the state for round-off estimates |
| `inverseApplyExact()` | optional: `apply(-d, s)` after `apply(d, s)` restores the state exactly |
| `chartJacobian(d, K)` | optional: pulls a Jacobian assembled at the perturbed state back to the chart of the unperturbed one (finite differences on a manifold) |
| `difference(Ua, Ub, d)` | optional: tangent-size `d` with `Ub (+) d = Ua` for two exported states; the default is `Ua - Ub` |
| `tangentMap(d, v, w)` | optional: push-forward of a chart vector, matching `chartJacobian`; the default is the identity |

`gsVectorStateSpace<T>` is the additive, copyable space R^n. `gsStateSpace<T>::fromOps(n, apply, commit, rollback, exportWorking, importCommitted, magnitude, inverseApplyExact, chartJacobian, difference, tangentMap)` builds a `gsFunctionalStateSpace<T>` from lambdas; optional operations left empty take conservative defaults: not copyable, no magnitude, no exact inverse, no chart pullback, the additive difference and the identity tangent map.

*Copyable* spaces (both `exportWorking` and `importCommitted` given) are required by `solutionU()`, `setSolution`, `setPrevious`, `isBifurcation`, `switchBranch`, the pure steps and `gsAPALM`. `computeSingularPoint` on a non-vector space also needs `chartJacobian` and `tangentMap`. The in-tree manifold example is `gsCosseratRodStateSpace` (`optional/gsCosseratRod/src/gsCosseratRodStateSpace.h`).

***

#### Presets
| class | runs on | constraint / scheme | file |
|---|---|---|---|
| `gsALMLoadControl` | `gsContinuationDriver` | `gsLoadConstraint` | `src/gsALMSolvers/gsALMLoadControl.hpp` |
| `gsALMRiks` | `gsContinuationDriver` | `gsRiksConstraint` | `src/gsALMSolvers/gsALMRiks.hpp` |
| `gsALMCrisfield` | `gsContinuationDriver` | `gsCrisfieldConstraint` | `src/gsALMSolvers/gsALMCrisfield.hpp` |
| `gsALMConsistentCrisfield` | `gsContinuationDriver` | `gsConsistentCrisfieldConstraint` | `src/gsALMSolvers/gsALMConsistentCrisfield.hpp` |
| `gsStaticNewton` | `gsContinuationDriver` | `gsFixedConstraint` at lambda = load | `src/gsStaticSolvers/gsStaticNewton.hpp` |
| `gsControlDisplacement` | `gsContinuationDriver` (constructor from a problem and a state space), or a static solver | `gsLoadConstraint` ramping the Dirichlet data | `src/gsStaticSolvers/gsControlDisplacement.h` |
| `gsStaticDR` | its own dynamic-relaxation loop (**not** on the driver) | | `src/gsStaticSolvers/gsStaticDR.h` |
| `gsDynamicNewmark<T,true>` | a `gsTimeDriver` built per call, with alphaM = alphaF = 0, beta = option `alpha`, gamma = option `delta` | Newmark | `src/gsDynamicSolvers/gsDynamicNewmark.h` |
| generalized-alpha | `gsTimeDriver` directly (`setRhoInf`); there is no facade class | generalized-alpha | `src/gsSolverDriver/gsTimeDriver.h` |
| `gsAPALM` | wraps a `gsALMBase<T>*` | parallel (or serial) arc-length | `src/gsALMSolvers/gsAPALM.h` |

The ALM classes have the legacy constructors `(Jacobian, ALResidual, F)` (and variants with a `dJacobian`), and constructors from `(gsContinuationProblem<T>&, gsStateSpace<T>&)`. The latter are non-owning, and the problem must already be in driver sign (R = lambda F - Fint, nothing negated). Among the presets, the ALM classes (`gsALMBase`) and `gsControlDisplacement` have a `(problem, stateSpace)` constructor, and only the ALM classes have `onStepAccepted(std::function<void(index_t,T)>)`; `gsStaticNewton`, `gsStaticDR` and the dynamic solvers have neither. Further ALM members: `solutionDifference`, `driver()`, `stateSpace()`, `setConstraint`.

Singular points and branch switching (`gsALMBase`):
* `computeStability(bool jacobian=true, T shift=-1e2)` and `stabilityChange()` detect a change of stability, `isBifurcation(bool)` classifies the point;
* `computeSingularPoint(const gsVector<T>& U, const T& L, bool switchBranch=false, bool jacobian=false, bool testPoint=true)` locates a singular point with an extended system;
* `switchBranch()` switches with the normal-form predictor at a located simple branch point and with the legacy perturbation along the eigenvector otherwise; `branchSwitchCheck()` and `branchSwitchPending()` query the state of a normal-form switch, `switchBranchSide(index_t)` selects the half of the new branch.

`gsAPALMData::addStartPoint(time, solution, previous, priority)` (`src/gsALMSolvers/gsAPALMData.h`) seeds the start points of a `gsAPALM` run.

***

#### Options
The drivers have no option list; the facades have the following ones (`gsOptionList`, names are case-sensitive).

##### `gsALMBase` (all ALM classes)
| option | default | meaning |
|---|---|---|
| `MaxIter` | 100 | maximum number of corrector iterations per step |
| `Tol` | 1e-6 | tolerance |
| `TolF` | 1e-3 | tolerance (residual) |
| `TolU` | 1e-6 | tolerance (update) |
| `ConstraintTol` | 1e-6 | tolerance on the normalised path-constraint residual at acceptance |
| `Perturbation` | 1e3 | legacy branch switch: the state is moved by \|phi\|/`Perturbation` along the eigenvector |
| `BranchSwitchNormalForm` | true | normal-form branch switch at a located simple branch point; false: always the legacy switch |
| `BranchSwitchAmpFactor` | 1 | factor on the amplitude of the normal-form predictor |
| `BranchSwitchDirection` | 1 | half of the new branch to follow, +1 or -1 |
| `BranchSwitchFDStepRelative` | machine epsilon^(1/4) | relative step of the central differences of the normal-form coefficients |
| `BranchSwitchTol` | 1e-6 | relative tolerance of the null-vector test of the normal-form switch |
| `BranchSwitchFoldTol` | 0.1 | fold test of the normal-form switch, relative to the last accepted increment |
| `BranchSwitchCheckRatio` | 0.1 | the first step after the switch must have at least this fraction of the predicted component along the null vector |
| `Length` | 1e-2 | arc length |
| `AdaptiveLength` | false | adaptive arc length |
| `AdaptiveIterations` | 10 | desired iterations for the adaptive length |
| `Quasi` | false | quasi-Newton iterations |
| `QuasiIterations` | -1 | number of quasi-Newton iterations |
| `BifurcationMethod` | 1 (Eigenvalue) | -1: no stability test, 0: determinant, 1: eigenvalue |
| `SingularPointFailure` | 1 | if the extended iteration of a singular point does not converge: 0 keeps the start point, 1 keeps the last iterate (and switches branch if requested). A diverged iteration keeps the start point if `SingularPointDivergenceGuard` is on |
| `SingularPointTestTol` | 1e-6 | detection tolerance of singular points |
| `SingularPointTestIt` | 5 | power iterations of the singular point test |
| `SingularPointComputeTolE` | 1e-10 | tolerance of the extended iterations |
| `SingularPointComputeTolB` | 0 | tolerance of the bisection iterations; 0: no bisection |
| `SingularPointBordered` | true | solve each extended Newton step as one sparse LU of the bordered (2n+1) system; false: block elimination with the tangent factorization |
| `SingularPointFDStepRelative` | sqrt(machine epsilon) | relative finite-difference step; 0: the absolute step `SingularPointFDStep` |
| `SingularPointFDStep` | 1e-8 | absolute finite-difference step |
| `SingularPointDivergenceGuard` | true | restore the start point and report failure when the extended iteration diverges |
| `Solver` | "SimplicialLDLT" | sparse linear solver |
| `Verbose` | false | verbose output |
| `Relaxation` | 1.0 | relaxation factor of the Newton update |

`gsALMCrisfield` adds `Scaling` (-1: automatic) and `AngleMethod` (0: previous step, 1: previous iteration; default 0). `gsALMConsistentCrisfield` adds `Scaling` (-1) only.

##### `gsAPALM`
| option | default | meaning |
|---|---|---|
| `MaxIt` | 1000 | maximum number of steps |
| `Verbose` | false | verbosity |
| `SubIntervals` | 2 | number of subintervals |
| `SingularPoint` | false | enable singular point detection |
| `BranchLengthMultiplier` | 1 | multiplier of the length of branches after a bifurcation |
| `BifLengthMultiplier` | 0.1 | multiplier of the length of the first interval after a bifurcation |
| `FollowAllBranches` | true | follow every half of the new branch; false: only the half selected by `BranchSwitchDirection` of the ALM |

##### `gsStaticNewton`, `gsStaticDR`
| option | default | meaning |
|---|---|---|
| `tol` | 1e-6 | relative tolerance |
| `tolF` | -1 | residual tolerance; -1: use `tol` |
| `tolU` | -1 | solution-step tolerance; -1: use `tol` |
| `maxIt` | 25 | maximum number of iterations |
| `verbose` | 0 | verbosity |
| `BifurcationMethod` | 1 (Eigenvalue) | 0: determinant, 1: eigenvalue |
| `Solver` | "CGDiagonal" (`gsStaticNewton`), "SimplicialLDLT" (`gsStaticDR`) | sparse linear solver |
| `Relaxation` | 1 | relaxation of the Newton update (`gsStaticNewton`) |
| `damping` | 1.0 | damping factor (`gsStaticDR`) |
| `alpha` | 2.0 | mass coefficient (`gsStaticDR`) |
| `tolE` | 1e-6 | kinetic energy tolerance (`gsStaticDR`) |
| `ResetIt` | -1 | reset rate of the velocities if the damping is zero (`gsStaticDR`) |

##### `gsDynamicNewmark` and the other `gsDynamicBase` solvers
| option | default | meaning |
|---|---|---|
| `MaxIter` | 100 | maximum number of iterations |
| `TolF` | 1e-3 | relative residual tolerance |
| `TolU` | 1e-6 | relative update tolerance |
| `DT` | 1e-2 | time step |
| `Quasi` | false | quasi-Newton iterations |
| `QuasiIterations` | 1 | refresh interval of the quasi-Newton iterations |
| `Solver` | "SimplicialLDLT" | sparse linear solver |
| `Verbose` | false | verbose output |
| `alpha` | 0.25 | Newmark parameter beta (`gsDynamicNewmark`) |
| `delta` | 0.50 | Newmark parameter gamma (`gsDynamicNewmark`) |

***

#### Residual sign conventions
| consumer | user residual | driver sees | linear solve |
|---|---|---|---|
| `gsALM*` (`ALResidual_t`, legacy constructors) | Fint - lambda Fext | R = -ALResidual = lambda F - Fint | K dU = R, K = dFint/dU |
| `gsStaticNewton` (`Residual_t` / `ALResidual_t`) | Fext - Fint, or lambda Fext - Fint | unchanged | K dU = R |
| `gsStaticDR` | Fext - Fint | its own loop | |
| `gsContinuationProblem::residual` | lambda F - Fint | as is | K dU = R |
| `gsDynamicProblem::residual`, `TResidual_t` | Fext(t) - Fint | as is | (M + h gamma c C + h^2 beta c K) dA = r |

In other words, the legacy ALM is equivalent to solving K dU = -R with its own residual Fint - lambda Fext. The constructors of the ALM classes from a `gsContinuationProblem` take the driver sign (nothing negated). The typedefs are documented in `src/gsStructuralAnalysisTools/gsStructuralAnalysisTypes.h`.

***

#### Three tiers of use
**Tier 0, jacobian and residual lambdas.** The classical interface. The same kind of lambdas is taken by the constructors of `gsStaticNewton` (linear stiffness matrix, force, Jacobian and residual; see its section below) and `gsDynamicNewmark` (mass, damping, Jacobian and residual), each with its own call sequence. The ALM call sequence is:
```cpp
gsALMCrisfield<real_t> alm(Jacobian, ALResidual, F);
alm.options().setReal("Length", dL);
alm.applyOptions();
alm.initialize();
alm.step();
```
followed, for stability analysis, by `computeStability`, `computeSingularPoint(U, L, ...)` and `switchBranch()` as in the post-buckling example below.

**Tier 1, a manifold state through lambdas.** The state space is built from closures and the problem is given in driver sign:
```cpp
auto S = gsStateSpace<real_t>::fromOps(n, apply, commit, rollback, exportWorking, importCommitted);

gsContinuationProblem<real_t> P;
P.residual = [&](real_t l, gsVector<real_t>& R, gsEvalMode) { /* R = l F - Fint */ return true; };
P.jacobian = [&](real_t l, gsSparseMatrix<real_t>& K)       { /* K = dFint/dU  */ return true; };
P.F = F;

gsALMLoadControl<real_t> lc(P, S);
lc.onStepAccepted([&](index_t k, real_t l) { /* store or output */ });
lc.initialize();
for (index_t k = 0; k < steps; ++k)
    lc.step();
```
There is no `solve(lambda)` on the ALM classes. `solve(lambdaEnd)` is a member of `gsContinuationDriver`, so a snippet that wants it builds the driver directly:
```cpp
gsContinuationDriver<real_t> D(P, S);
D.setConstraint(memory::make_shared(new gsLoadConstraint<real_t>()));
D.setTest(test);                   // a test tree that contains a gsMaxIterTest
D.controller().setLength(dl);
D.setup();
D.solve(1.0);
```
A worked example, with the test tree `gsAnyTest` of a `gsRoundoffFloorTest`, a residual test and a `gsMaxIterTest` and `linearSolver().setSolver("LU", false)`, is `gsCosseratRodStaticSolver` in `optional/gsCosseratRod/src/gsCosseratRodStaticSolver.h`.

**Tier 2, a state-space class.** Derive from `gsStateSpace<T>` and override `tangentSize`, `apply`, `commit` and `rollback`, plus the optional operations as needed: `copyable`/`exportWorking`/`importCommitted` for `gsAPALM` and branch switching, `chartJacobian` and `tangentMap` for singular points on a manifold. `gsCosseratRodStateSpace` is the worked example.

**Dynamics.** Generalized-alpha is used through `gsTimeDriver`; there is no generalized-alpha facade class and no option for the spectral radius:
```cpp
gsDynamicProblem<real_t> DP(P);
DP.mass    = /* mass(t, M) */;
DP.damping = /* damping(t, V, C) */;
gsTimeDriver<real_t> td(DP, S);
td.setRhoInf(0.9);
td.setup();
while (td.time() < T)
    if (td.step(dt) != gsStatus::Success) break;
```
`gsCosseratRodDynamicSolver` (`optional/gsCosseratRod/src/gsCosseratRodDynamicSolver.h`) follows this pattern.

***

#### Linear and nonlinear static analysis with gsStaticNewton
To use the `gsStaticNewton` class for a structural assembler (`gsElasticityAssembler` or `gsThinShellAssembler`), one simply performs the steps below.
##### Initialization of linear solver
```cpp
gsSparseMatrix<T>   matrix = any_assembler.function_for_StiffnessMatrix();
gsVector<T>         vector = any_assembler.function_for_rhs();
gsStaticNewton<T>   staticSolver(matrix,vector);
```
##### Initialization of nonlinear solver
```cpp
gsSparseMatrix<T>   matrix = any_assembler.function_for_StiffnessMatrix();
gsVector<T>         vector = any_assembler.function_for_rhs();
typename gsStructuralAnalysisOps<T>::Jacobian_t Jacobian = { your_jacobian };
typename gsStructuralAnalysisOps<T>::Residual_t Residual = { your_residual };
gsStaticNewton<T>   staticSolver(matrix,vector,Jacobian,Residual); // Jacobian_t and Residual_t: gsStructuralAnalysisOps (gsStructuralAnalysisTypes.h)
```
##### General use
```cpp
// get options
gsOptionList solverOptions = staticSolver.options();
// change some options
solverOptions.setInt("verbose",1);
solverOptions.setInt("maxIt",10);
solverOptions.setReal("tol",1e-6);
// set options
staticSolver.setOptions(solverOptions);

gsStatus status = staticSolver.solveNonlinear();
gsVector<T> solVector = staticSolver.solution();
```

#### Linear buckling analysis with gsBucklingSolver
To use the `gsBucklingSolver` class for a structural assembler (`gsElasticityAssembler` or `gsThinShellAssembler`), one simply performs the following steps:
```cpp
typename gsStructuralAnalysisOps<T>::Jacobian_t Jacobian = { your_jacobian };
gsBucklingSolver<T> buckling(K_L,rhs,Jacobian);

// computation using Eigen
buckling.compute();
// computation using gsSpectra for 10 buckling modes using a shift
buckling.options().setReal("shift",shift);
buckling.computeSparse(10);
// get results
gsMatrix<T> values = buckling.values();
gsMatrix<T> vectors = buckling.vectors();
```

#### Post-Buckling analysis using arc-length methods
The implementation includes the *Riks Method*, the *(Consistent) Crisfield Method* and a simple *Load Control Method*.

To use the `gsALMBase` class (here the derived `gsALMCrisfield`) for a structural assembler (`gsElasticityAssembler` or `gsThinShellAssembler`), one simply performs the following steps:
```cpp
gsVector<T>         force = any_assembler.function_for_rhs(); // this is the force of the linear system
typename gsStructuralAnalysisOps<T>::Jacobian_t   Jacobian   = { your_jacobian };
typename gsStructuralAnalysisOps<T>::ALResidual_t ALResidual = { your_arclength_residual }; // Fint - lambda*force
gsALMCrisfield<T> arcLength(Jacobian, ALResidual, force);

// example for setting options
arcLength.options().setInt("BifurcationMethod",1); // -1: none, 0: determinant, 1: eigenvalue
arcLength.options().setReal("Length",dL);          // arc length

arcLength.applyOptions();
arcLength.initialize();

gsVector<T> Uold = arcLength.solutionU();
T           Lold = arcLength.solutionL();
for (index_t k=0; k<step; k++)
{
  gsInfo<<"Load step "<< k<<"\n";
  arcLength.step();
  arcLength.computeStability(quasiNewton);
  if (arcLength.stabilityChange())
  {
    gsInfo<<"Bifurcation spotted!"<<"\n";
    arcLength.computeSingularPoint(Uold,Lold,false);
    arcLength.switchBranch();
  }

  Uold = arcLength.solutionU();
  Lold = arcLength.solutionL();
}
```
(`Uold`, `Lold` are the last point before the stability change, the start point of the extended iteration.) A complete example is `examples/gsThinShell_ArcLength.cpp`.

#### Linear vibration analysis with gsModalSolver
To use the `gsModalSolver` class for a structural assembler (`gsElasticityAssembler` or `gsThinShellAssembler`), one simply performs the following steps:
```cpp
gsSparseMatrix<T>   stif = any_assembler.function_for_StiffnessMatrix();
gsSparseMatrix<T>   mass = any_assembler.function_for_MassMatrix();
gsModalSolver<T> modal(stif,mass);

// computation using Eigen
modal.compute();
// computation using gsSpectra for 10 modes
modal.computeSparse(10);
// get results
gsMatrix<T> values = modal.values();
gsMatrix<T> vectors = modal.vectors();
```

***

#### Known limitations
* The extended system for a bifurcation point is singular at a simple bifurcation (the load vector lies in the range of the extended tangent). The location of a bifurcation point is therefore not a well-posed problem; a regular formulation (for example with a left-eigenvector condition) is not implemented.
* The converged eigenvector update of the extended iteration is not folded into the stored null vector: `switchBranch` and `solutionV()` use the null vector of the start point, not the converged one.
* With `Verbose` output, the extended-row output recomputes the stability and overwrites the stability members of the solver.
* A NaN `SingularPointFDStepRelative` passes the sign check, and the finite-difference step divides by the norm of the null vector without a guard.
* The Lee-frame benchmark at shift 1e4 fails to march; the absolute `TolF` may be at fault (position round-off).
* `gsAPALMData::appendData` queues a level-1 correction job even at `MaxLevel` = 0.
* The first predictor of a new APALM branch is built from a secant whose step size is the previous length, not the chord; with `BifLengthMultiplier` 0.1 it is about ten times its target length.
* `gsAPALM` never continues the fundamental branch past a bifurcation point; `FollowAllBranches` concerns only the halves of the new branch.
* The initiation loop of `gsAPALM` halves the load step without a lower limit, so load control hangs at a fold of a new branch.
* The Crisfield and consistent Crisfield classes fail on a toy bifurcation problem inside `gsAPALM`, also with `BranchSwitchNormalForm` off.
* If the seed for the selected side of a new branch cannot be formed in `switchBranch`, the opposite side is not tried and the legacy switch is used instead; the warning of `switchBranchSide` names the legacy switch although the side is only dropped.
* The fold test of the normal-form switch (`BranchSwitchFoldTol` times the norm of the last accepted increment) is very tight for axially loaded members before buckling: a located point further off the branch than that scale falls back to the legacy switch, which does not buckle. Symmetric problems locate far below it.
* Evaluation of the rod problems with the ALM is not deterministic with more than one OpenMP thread: the extended iteration of a Lee frame varies from run to run at the same thread count.
* `onStepAccepted` exists only on the ALM classes (`gsALMBase`). The `(problem, stateSpace)` constructor exists only on the ALM classes and `gsControlDisplacement`, and `gsStaticDR` keeps its own loop instead of running on the driver.
