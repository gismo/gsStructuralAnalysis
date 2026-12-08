/** @file gsALMExploration_test.cpp

    @brief Unit tests for gsALMExploration on a closed-form 2-DOF pitchfork.

    A pure-algebra toy problem (no shell / KLShell / HDF5) with an analytic
    supercritical pitchfork is used to exercise the landscape explorer:
    Jacobian consistency of the fixture, singular-point detection and branch
    switching, bifurcated-branch coordinates and stability signs, landscape
    connectivity / dedup, and the CSV writer.

    == The toy model (fully closed-form) ==
    This is "Fixture P" of gsALMTestProblems.h (shared with gsALMSolvers_test):
    Potential  Pi(u,lambda) = 1/2 u1^2 + 1/2 u2^2 - 1/2 u1 u2^2 + 1/4 u2^4 - lambda u1.
    Residual   R = grad_u Pi = F_int(u) - lambda*Force, with constant Force = (1,0)^T:
        R1 = u1 - 0.5*u2^2 - lambda
        R2 = u2 - u1*u2 + u2^3
    Symmetric tangent K = dR/du:
        K = [ 1      -u2              ]
            [ -u2    1 - u1 + 3*u2^2  ]
    Closed-form landscape:
      * Primary (fundamental) branch: u2=0, u1=lambda, K=diag(1,1-lambda):
        stable for lambda<1, unstable for lambda>1.
      * Pitchfork at lambda*=1, u*=(1,0); critical mode V ~ (0,1)^T
        (V.Force = 0  => BRANCH point).
      * Bifurcated branch (supercritical, lambda>1):
        u1 = 2*lambda-1, u2 = +/- sqrt(2(lambda-1)), STABLE (det K = 2(lambda-1)>0).

    The fold model used by the Riks tests below is "Fixture F" of the same header.

    Author(s): H.M. Verhelst
 **/

#include "gismo_unittest.h"

#include <fstream>
#include <cstdio> // std::remove
#include <algorithm> // std::count
#include <set>
#include <sstream>
#include <stdexcept>
#include <string> // std::to_string
#include <utility> // std::pair
#include <vector>

#include <gsStructuralAnalysis/src/gsStructuralAnalysisTools/gsStructuralAnalysisTypes.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMExploration.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMLandscape.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMLoadControl.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMRiks.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMExplorationAdapter.h>

#include "gsALMTestProblems.h"

#ifdef gsHDF5_ENABLED
#include <gsHDF5/gsHDF5.h>
#endif

SUITE(gsALMExploration_test)   // suite name == file basename
{

using namespace gsALMTest;

// ---------------------------------------------------------------------------
// Toy-problem operators: fixture P of gsALMTestProblems.h with scale s = 1.
// ---------------------------------------------------------------------------

// Residual R(u,lambda) as a plain vector (used by the FD consistency test).
gsVector<real_t> toyResidual(const gsVector<real_t> & u, real_t lambda)
{
    return pitchforkResidual(u,lambda);
}

// Symmetric tangent K = dR/du.
gsMatrix<real_t> toyTangent(const gsVector<real_t> & u)
{
    return pitchforkTangent(u);
}

// Runs the explorer on the toy problem from the rest state (U0=0, L0=0) and
// returns the assembled landscape BY VALUE (the landscape stores only value
// types here -- no deformed geometry -- so a copy is safe and outlives the
// solver). tau is the branch-switch perturbation scale (nudge ~ 1/tau).
gsALMLandscape<real_t> runToyExploration(real_t tau, index_t maxCurves,
                                         index_t branchPoints, real_t length,
                                         bool verbose,
                                         const std::string & outputPrefix = "")
{
    // The operators and Force must be non-const lvalues: gsALMLoadControl's ctor
    // takes them by non-const reference. AlmProblem holds exactly those three.
    AlmProblem prob = pitchforkProblem();

    gsALMLoadControl<real_t> solver(prob.Jacobian, prob.ALResidual, prob.Force);
    solver.options().setString("Solver","SimplicialLDLT");
    solver.options().setInt   ("BifurcationMethod",0);   // 0: determinant
    solver.options().setReal  ("Length",length);
    solver.options().setReal  ("Perturbation",tau);
    solver.options().setReal  ("SingularPointComputeTolE",1e-8);
    solver.options().setReal  ("SingularPointComputeTolB",1e-6); // bisection ON
    solver.options().setReal  ("SingularPointTestTol",1e-6);
    solver.options().setReal  ("Tol",1e-10);
    solver.options().setInt   ("MaxIter",50);
    solver.options().setSwitch("Verbose",false);
    solver.applyOptions();
    solver.initialize();

    gsALMExplorationAdapter<real_t> access(&solver);
    gsALMExploration<real_t> expl(&access);
    expl.options().setInt   ("MaxCurves",maxCurves);
    expl.options().setInt   ("MaxPointsPerCurve",40);
    expl.options().setReal  ("Length",length);
    expl.options().setReal  ("SwitchLength",length);
    expl.options().setInt   ("BranchPoints",branchPoints);
    expl.options().setReal  ("DedupTol",1e-4);
    expl.options().setInt   ("StartSteps",3);
    expl.options().setSwitch("Verbose",verbose);
    if (!outputPrefix.empty())
        expl.options().setString("OutputPrefix",outputPrefix);

    gsVector<real_t> U0 = gsVector<real_t>::Zero(2);
    expl.solve(U0, 0.0);

    return expl.landscape();
}

// Same exploration as runToyExploration, but with the CHILD arc length
// (SwitchLength) set independently of the parent one (Length). The C_start
// retrace test is evaluated on child sweeps only, and its threshold is scaled by
// sqrt(StartSteps*SwitchLength/Length) -- so a run in which the two differ is the
// only way to see that scaling at all.
gsALMLandscape<real_t> runToyExplorationSwitchLength(real_t tau, index_t maxCurves,
                                                     index_t branchPoints, real_t length,
                                                     real_t switchLength, bool verbose)
{
    AlmProblem prob = pitchforkProblem();

    gsALMLoadControl<real_t> solver(prob.Jacobian, prob.ALResidual, prob.Force);
    solver.options().setString("Solver","SimplicialLDLT");
    solver.options().setInt   ("BifurcationMethod",0);   // 0: determinant
    solver.options().setReal  ("Length",length);
    solver.options().setReal  ("Perturbation",tau);
    solver.options().setReal  ("SingularPointComputeTolE",1e-8);
    solver.options().setReal  ("SingularPointComputeTolB",1e-6); // bisection ON
    solver.options().setReal  ("SingularPointTestTol",1e-6);
    solver.options().setReal  ("Tol",1e-10);
    solver.options().setInt   ("MaxIter",50);
    solver.options().setSwitch("Verbose",false);
    solver.applyOptions();
    solver.initialize();

    gsALMExplorationAdapter<real_t> access(&solver);
    gsALMExploration<real_t> expl(&access);
    expl.options().setInt   ("MaxCurves",maxCurves);
    expl.options().setInt   ("MaxPointsPerCurve",40);
    expl.options().setReal  ("Length",length);
    expl.options().setReal  ("SwitchLength",switchLength);
    expl.options().setInt   ("BranchPoints",branchPoints);
    expl.options().setReal  ("DedupTol",1e-4);
    expl.options().setInt   ("StartSteps",3);
    expl.options().setSwitch("Verbose",verbose);

    gsVector<real_t> U0 = gsVector<real_t>::Zero(2);
    expl.solve(U0, 0.0);

    return expl.landscape();
}

// Pretty-prints a landscape summary to gsInfo.
void dumpLandscape(const gsALMLandscape<real_t> & ls)
{
    gsInfo << "  landscape: nCurves=" << ls.nCurves()
           << ", nPoints=" << ls.nPoints() << "\n";
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & cv = ls.curve(c);
        gsInfo << "  curve " << c << " (parent=" << cv.parentCurve
               << ", parentPt=" << cv.parentPointIdx
               << ", nPts=" << cv.points.size() << "):\n";
        for (size_t p = 0; p != cv.points.size(); ++p)
        {
            const gsALMLandscape<real_t>::Point & pt = cv.points[p];
            gsInfo << "      p" << p
                   << "  L=" << pt.L
                   << "  u1=" << pt.U[0]
                   << "  u2=" << pt.U[1]
                   << "  stab=" << pt.stability
                   << (pt.isBifurcation ? "  <BIF>" : "") << "\n";
        }
    }
}

// ---------------------------------------------------------------------------
// Fixture self-check -- central-FD of K against R.
// ---------------------------------------------------------------------------
TEST(toy_jacobian_consistency)
{
    const real_t h = 1e-6;
    // A few generic states (and the load values do not affect K).
    std::vector<gsVector<real_t> > states;
    { gsVector<real_t> u(2); u << 0.3, 0.2;  states.push_back(u); }
    { gsVector<real_t> u(2); u << 1.0, 0.0;  states.push_back(u); }
    { gsVector<real_t> u(2); u << 1.1, 0.316; states.push_back(u); }
    { gsVector<real_t> u(2); u << -0.4, 0.5; states.push_back(u); }

    const real_t lambda = 0.7;
    for (size_t s = 0; s != states.size(); ++s)
    {
        const gsVector<real_t> & u = states[s];
        const gsMatrix<real_t> K = toyTangent(u);
        gsMatrix<real_t> Kfd(2,2);
        for (index_t j = 0; j != 2; ++j)
        {
            gsVector<real_t> up = u, um = u;
            up[j] += h; um[j] -= h;
            const gsVector<real_t> Rp = toyResidual(up, lambda);
            const gsVector<real_t> Rm = toyResidual(um, lambda);
            Kfd.col(j) = (Rp - Rm) / (2.0*h);
        }
        // gsMatrix has no operator[]; compare the column-major storage directly.
        CHECK_ARRAY_CLOSE(K.data(), Kfd.data(), 4, 1e-6);
    }
}

// ---------------------------------------------------------------------------
// Pitchfork detection and branch switch.
// ---------------------------------------------------------------------------
TEST(pitchfork_detection_and_switch)
{
    const gsALMLandscape<real_t> ls =
        runToyExploration(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                          /*length*/0.05, /*verbose*/true);
    dumpLandscape(ls);

    // The landscape must have at least the primary curve plus one child.
    CHECK(ls.nCurves() >= 2);

    // The primary curve (curve 0) carries at least one bifurcation-marked point.
    const std::vector<index_t> bifs = ls.bifurcationIndices(0);
    CHECK(bifs.size() >= 1);

    // At least one child curve exists whose parent is the primary curve (edge 0).
    const std::vector<std::pair<index_t,index_t> > edges = ls.connectivity();
    bool haveChildOfPrimary = false;
    for (size_t e = 0; e != edges.size(); ++e)
        if (edges[e].second == 0)
            haveChildOfPrimary = true;
    CHECK(haveChildOfPrimary);

    // The bifurcation point coincides with the analytic singular point (L*=1,
    // u*=(1,0)). (Extended solve converged to the analytic singular point.)
    if (bifs.size() >= 1)
    {
        const gsALMLandscape<real_t>::Point & bp = ls.curve(0).points[bifs.front()];
        CHECK_CLOSE(1.0, bp.L,    1e-3);
        CHECK_CLOSE(1.0, bp.U[0], 1e-3);
        CHECK_CLOSE(0.0, bp.U[1], 1e-6);
    }
}

// ---------------------------------------------------------------------------
// Bifurcated-branch coordinates and stability signs.
// ---------------------------------------------------------------------------
TEST(branch_coordinates_and_stability)
{
    const gsALMLandscape<real_t> ls =
        runToyExploration(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                          /*length*/0.05, /*verbose*/false);

    // Locate a child (bifurcated) curve: parentCurve == 0.
    index_t child = -1;
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
        if (ls.curve(c).parentCurve == 0) { child = c; break; }
    CHECK(child != -1);

    if (child != -1)
    {
        const gsALMLandscape<real_t>::Curve & cv = ls.curve(child);
        index_t checked = 0;
        for (size_t p = 0; p != cv.points.size(); ++p)
        {
            const gsALMLandscape<real_t>::Point & pt = cv.points[p];
            if (pt.L > 1.01)
            {
                // Exact equilibria of the bifurcated branch (corrector Tol=1e-10).
                CHECK_CLOSE(2.0*pt.L - 1.0,   pt.U[0],           1e-6);
                CHECK_CLOSE(2.0*(pt.L - 1.0), pt.U[1]*pt.U[1],   1e-6);
                CHECK_EQUAL(+1, pt.stability);      // det K = 2(L-1) > 0 => stable
                ++checked;
            }
        }
        CHECK(checked >= 1);
    }

    // Primary-curve points past the fork are unstable (flat branch, K=diag(1,1-L)).
    const gsALMLandscape<real_t>::Curve & primary = ls.curve(0);
    index_t checkedPrimary = 0;
    for (size_t p = 0; p != primary.points.size(); ++p)
    {
        const gsALMLandscape<real_t>::Point & pt = primary.points[p];
        if (pt.L > 1.01)
        {
            CHECK_EQUAL(-1, pt.stability);
            ++checkedPrimary;
        }
    }
    CHECK(checkedPrimary >= 1);
}

// ---------------------------------------------------------------------------
// Symmetric branches (+/- mode) and MaxCurves respected, and -- a DISTINCT concern --
// the SCALE-AWARENESS of the C_start retrace test on a fine child grid.
// ---------------------------------------------------------------------------
TEST(symmetric_branches_or_dedup)
{
    const index_t maxCurves = 4;
    const gsALMLandscape<real_t> ls =
        runToyExploration(/*tau*/10, maxCurves, /*branchPoints*/2,
                          /*length*/0.05, /*verbose*/false);

    // MaxCurves must be respected.
    CHECK(static_cast<index_t>(ls.nCurves()) <= maxCurves);

    // Collect the sign of u2 on each child curve (first point past the fork).
    bool havePos = false, haveNeg = false;
    index_t nChildren = 0;
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & cv = ls.curve(c);
        if (cv.parentCurve != 0)
            continue;
        ++nChildren;
        // Use a point clearly on the branch (L>1.01) to read the u2 sign.
        for (size_t p = 0; p != cv.points.size(); ++p)
        {
            const gsALMLandscape<real_t>::Point & pt = cv.points[p];
            if (pt.L > 1.01)
            {
                if (pt.U[1] > 0) havePos = true;
                if (pt.U[1] < 0) haveNeg = true;
                break;
            }
        }
    }

    // With BranchPoints=2 the +/- mode jobs are distinct (they differ in sign),
    // so the C_start dedup must NOT remove one: exactly two children, one with
    // u2>0 and one with u2<0.
    CHECK_EQUAL(2, nChildren);
    CHECK(havePos);
    CHECK(haveNeg);

    // --- The same fork on a 50x FINER child grid: the retrace test must be the
    // --- SAME criterion there (gsALMExploration<T>::retraceThreshold).
    //
    // The C_start
    // predicate (gsALMExploration.hpp) is evaluated at EVERY
    // accepted step from StartSteps onward and fires on either (clause A)
    // stepsTaken == StartSteps below threshold, unconditionally, or (clause B)
    // RetraceHits (default 2) CONSECUTIVE below-threshold evaluations later in
    // the sweep. The calibration argument below needs
    // only clause A's FIRST evaluation, at stepsTaken == StartSteps == 3
    // (see its "minimality property"): by then the
    // emanating branch has left the primary branch by only
    //     |u2| = sqrt(2*(lambda-1)) = sqrt(2*StartSteps*SwitchLength)
    // (the closed form at the top of this file), i.e. 7.75e-2 at
    // SwitchLength = 1e-3 -- BELOW the raw RetraceTol default of 8e-2. A
    // threshold that does not scale with the arc length the sweep has travelled
    // therefore rewinds the GENUINE branch sweep and the child curve vanishes
    // altogether; the scaled threshold, 8e-2*sqrt(3*1e-3/0.05) = 1.96e-2, keeps
    // it while still catching the fall-back sweep. This is the closed-form
    // 2-DOF analogue of the modified-Bratu regression that scaling exists for
    // (there: a genuine locus deleted at SwitchLength <= Length/40).
    // Clause B (evaluated at steps 4, 5, ... of this fine-grid sweep) is exercised
    // directly by the exploration_c_start_dedup_* tests below; the assertions here
    // (CHECK_EQUAL(2, nFineChildren) + both signs) hold under the default predicate.
    const gsALMLandscape<real_t> lsFine =
        runToyExplorationSwitchLength(/*tau*/10, maxCurves, /*branchPoints*/2,
                                      /*length*/0.05, /*switchLength*/1e-3,
                                      /*verbose*/false);

    bool haveFinePos = false, haveFineNeg = false;
    index_t nFineChildren = 0;
    for (index_t c = 0; c != static_cast<index_t>(lsFine.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & cv = lsFine.curve(c);
        if (cv.parentCurve != 0)
            continue;
        ++nFineChildren;
        // Signed extreme of u2 over the whole child curve: the fine child grid
        // reaches lambda = 1 + 40*1e-3, where |u2| = sqrt(0.08) = 0.283, so a
        // surviving genuine sweep is unmistakable and a sweep that fell back
        // onto the primary branch (u2 == 0 identically) cannot fake it.
        real_t u2max = 0.0, u2min = 0.0;
        for (size_t p = 0; p != cv.points.size(); ++p)
        {
            u2max = math::max(u2max, cv.points[p].U[1]);
            u2min = math::min(u2min, cv.points[p].U[1]);
        }
        if (u2max >  0.1) haveFinePos = true;
        if (u2min < -0.1) haveFineNeg = true;
    }

    CHECK_EQUAL(2, nFineChildren);
    CHECK(haveFinePos);
    CHECK(haveFineNeg);
}

// ---------------------------------------------------------------------------
// CSV writer round-trip smoke test.
// ---------------------------------------------------------------------------
TEST(csv_roundtrip_smoke)
{
    const gsALMLandscape<real_t> ls =
        runToyExploration(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                          /*length*/0.05, /*verbose*/false);

    const std::string fname = "gsALMExploration_test_landscape.csv";
    ls.writeCsv(fname);

    std::ifstream file(fname.c_str());
    CHECK(file.is_open());

    std::string header;
    std::getline(file, header);
    // The "equilibrium" column carries the provenance flag of gsALMLandscape's
    // Point: 0 for a stored point that did not satisfy the residual test used to
    // accept it. The "negatives" column (right after "stability") is the
    // tangent inertia count; -1 means not recorded. The trailing "unresolved"
    // column is 1 only for a point flagged as a singular point that no
    // singular-point solve could resolve.
    CHECK_EQUAL("curve,point,L,normU,stability,negatives,isBifurcation,parentCurve,parentPointIdx,equilibrium,unresolved",
                header);

    // The number of data rows must equal the total number of landscape points,
    // and every row must have exactly 11 comma-separated fields (10 commas), so
    // a row/header mismatch is caught.
    size_t rows = 0;
    std::string line;
    while (std::getline(file, line))
    {
        if (!line.empty())
        {
            ++rows;
            const size_t nCommas = std::count(line.begin(), line.end(), ',');
            CHECK_EQUAL(size_t(10), nCommas);
        }
    }
    file.close();

    CHECK_EQUAL(ls.nPoints(), rows);

    // Clean up: the file is written to the test's CWD, which is not guaranteed
    // to be a scratch directory.
    std::remove(fname.c_str());
}

#ifdef gsHDF5_ENABLED

// ---------------------------------------------------------------------------
// HDF5 round-trip coverage. In THIS build gsHDF5_ENABLED is
// defined (build/gsCore/gsConfigExt.h), so these three tests EXECUTE.
// ---------------------------------------------------------------------------

// Solution constructor that gives every visited state a DISTINCT deformed
// geometry: a unit BSplineSquare whose control points are translated by the
// state (u1,u2). Two states thus yield two different coefficient matrices,
// so the per-point geometry round trip is a non-trivial identity check.
gsALMExploration<real_t>::SolutionConstructor_t makeGeometryConstructor()
{
    return [](const gsVector<real_t> & u, gsMultiPatch<real_t> & mp) -> bool
    {
        gsNurbsCreator<real_t>::TensorBSpline2Ptr sq =
            gsNurbsCreator<real_t>::BSplineSquare(1.0, 0.0, 0.0);
        mp.clear();
        mp.addPatch(*sq);
        mp.patch(0).coefs().col(0).array() += u(0);
        mp.patch(0).coefs().col(1).array() += u(1);
        return true;
    };
}

// Same exploration as runToyExploration but WITH a solution constructor set, so
// every stored point (regular and singular) carries a real deformed multipatch.
gsALMLandscape<real_t> runToyExplorationWithGeometry(real_t tau, index_t maxCurves,
                                                     index_t branchPoints, real_t length)
{
    AlmProblem prob = pitchforkProblem();

    gsALMLoadControl<real_t> solver(prob.Jacobian, prob.ALResidual, prob.Force);
    solver.options().setString("Solver","SimplicialLDLT");
    solver.options().setInt   ("BifurcationMethod",0);
    solver.options().setReal  ("Length",length);
    solver.options().setReal  ("Perturbation",tau);
    solver.options().setReal  ("SingularPointComputeTolE",1e-8);
    solver.options().setReal  ("SingularPointComputeTolB",1e-6);
    solver.options().setReal  ("SingularPointTestTol",1e-6);
    solver.options().setReal  ("Tol",1e-10);
    solver.options().setInt   ("MaxIter",50);
    solver.options().setSwitch("Verbose",false);
    solver.applyOptions();
    solver.initialize();

    gsALMExplorationAdapter<real_t> access(&solver);
    gsALMExploration<real_t> expl(&access);
    expl.options().setInt   ("MaxCurves",maxCurves);
    expl.options().setInt   ("MaxPointsPerCurve",40);
    expl.options().setReal  ("Length",length);
    expl.options().setReal  ("SwitchLength",length);
    expl.options().setInt   ("BranchPoints",branchPoints);
    expl.options().setReal  ("DedupTol",1e-4);
    expl.options().setInt   ("StartSteps",3);
    expl.options().setSwitch("Verbose",false);

    gsALMExploration<real_t>::SolutionConstructor_t ctor = makeGeometryConstructor();
    expl.setSolutionConstructor(ctor);

    gsVector<real_t> U0 = gsVector<real_t>::Zero(2);
    expl.solve(U0, 0.0);

    return expl.landscape();
}

// ---------------------------------------------------------------------------
// Full round trip WITH real deformed geometry on every point.
// ---------------------------------------------------------------------------
TEST(hdf5_roundtrip)
{
    const gsALMLandscape<real_t> ls =
        runToyExplorationWithGeometry(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                                      /*length*/0.05);

    // Non-trivial oracle: a working serializer must be distinguishable from one
    // that dropped content, so the source landscape must be non-empty.
    CHECK(ls.nCurves() >= 2);
    CHECK(ls.bifurcationIndices(0).size() >= 1);

    const std::string f = "gsALMExploration_test_roundtrip.h5";
    ls.saveHDF5(f);

    gsALMLandscape<real_t> ls2;
    ls2.loadHDF5(f);

    CHECK_EQUAL(ls.nCurves(), ls2.nCurves());
    CHECK_EQUAL(ls.nPoints(), ls2.nPoints());

    real_t maxUdiff = 0.0, maxCoefDiff = 0.0;
    index_t geomPoints = 0;
    // The equilibrium and unresolved flags must survive the round trip too.
    // Discrimination guard, see below.
    index_t nBif = 0;
    // Discrimination guard for the negatives field: ordinary points carry a
    // recorded (>= 0) tangent inertia count, the refined singular point stores
    // the "not recorded" sentinel (-1, see gsALMExploration.hpp addPoint site 2).
    // Both fixtures run the real explorer on the pitchfork problem, which
    // produces both kinds of point.
    index_t nNegSentinel = 0, nNegRecorded = 0;
    // A column that is written but NEVER VARIES is indistinguishable
    // from a column that is never written at all -- the whole point of `negatives`
    // is that it CHANGES at the inertia flip. Collect the DISTINCT recorded values.
    std::set<index_t> distinctNeg;
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & a = ls.curve(c);
        const gsALMLandscape<real_t>::Curve & b = ls2.curve(c);
        CHECK_EQUAL(a.points.size(),   b.points.size());
        CHECK_EQUAL(a.parentCurve,     b.parentCurve);
        CHECK_EQUAL(a.parentPointIdx,  b.parentPointIdx);

        for (size_t p = 0; p != a.points.size(); ++p)
        {
            const gsALMLandscape<real_t>::Point & pa = a.points[p];
            const gsALMLandscape<real_t>::Point & pb = b.points[p];

            // Scalars: bit-exact (HDF5 stores native real_t).
            CHECK_EQUAL(0.0, math::abs(pa.L - pb.L));
            CHECK_EQUAL(pa.stability,     pb.stability);
            CHECK_EQUAL(pa.negatives,     pb.negatives);
            CHECK_EQUAL(pa.isBifurcation, pb.isBifurcation);
            CHECK_EQUAL(pa.equilibrium,   pb.equilibrium);
            // `unresolved` is false for every
            // point of THIS fixture (the pitchfork explorer never fails to localize
            // here), so this equality compares false to false and cannot catch a
            // dropped/never-written unresolved column on its own. Genuine coverage
            // (a hand-built landscape with unresolved==true) is
            // hdf5_roundtrip_negatives_varies_and_unresolved_point_survives
            // below.
            CHECK_EQUAL(pa.unresolved,    pb.unresolved);
            if (pa.isBifurcation) ++nBif;
            if (pa.negatives < 0) ++nNegSentinel;
            else { ++nNegRecorded; distinctNeg.insert(pa.negatives); }

            const real_t ud = (pa.U - pb.U).norm();
            maxUdiff = math::max(maxUdiff, ud);
            CHECK(ud < 1e-14);

            // Geometry present on both sides, same patch count, matching coefs.
            CHECK_EQUAL(1u, pa.deformed.nPatches());
            CHECK_EQUAL(pa.deformed.nPatches(), pb.deformed.nPatches());
            if (pa.deformed.nPatches() == 1 && pb.deformed.nPatches() == 1)
            {
                const real_t cd = (pa.deformed.patch(0).coefs()
                                 - pb.deformed.patch(0).coefs()).norm();
                maxCoefDiff = math::max(maxCoefDiff, cd);
                CHECK(cd < 1e-14);
                ++geomPoints;
            }
        }
    }
    // Every point carried geometry.
    CHECK_EQUAL(static_cast<index_t>(ls.nPoints()), geomPoints);

    // Discrimination guard: `equilibrium` is uniformly true in this fixture BY DESIGN
    // (a converged extended solve certifies the point it accepted), so it cannot
    // discriminate here. isBifurcation is false on the
    // traced points and true on the stored singular point, so the per-point comparisons
    // above compare both values. The equilibrium == false case belongs to
    // the unresolved-singular path, covered by a dedicated fixture below.
    CHECK(nBif >= 1);

    // Discrimination guard: both a sentinel (-1) and a recorded (>= 0) negatives
    // value are genuinely reachable, so the per-point comparison above is not
    // vacuously all-sentinel or all-recorded.
    CHECK(nNegSentinel >= 1);
    CHECK(nNegRecorded >= 1);
    // At least two DISTINCT recorded negatives values
    // (0 before the fork, 1 after) -- a column that is written but never varies is
    // indistinguishable from one that is never written.
    CHECK(distinctNeg.size() >= 2);

    // The bifurcation-marked point survives the round trip exactly (bit-exact L,
    // flag preserved). Its value is ~1 (see pitchfork_detection test), but we
    // assert round-trip identity, not L==1.
    const std::vector<index_t> bifs = ls.bifurcationIndices(0);
    CHECK(bifs.size() >= 1);
    if (bifs.size() >= 1)
    {
        const gsALMLandscape<real_t>::Point & ba = ls.curve(0).points[bifs.front()];
        const gsALMLandscape<real_t>::Point & bb = ls2.curve(0).points[bifs.front()];
        CHECK(bb.isBifurcation);
        CHECK_EQUAL(0.0, math::abs(ba.L - bb.L));
        CHECK_CLOSE(1.0, bb.L, 1e-3); // sanity: the fork is near L=1
    }

    gsInfo << "  [hdf5_roundtrip] nCurves=" << ls.nCurves()
           << " nPoints=" << ls.nPoints()
           << " geomPoints=" << geomPoints
           << " nBif=" << nBif
           << " nNegSentinel=" << nNegSentinel
           << " nNegRecorded=" << nNegRecorded
           << " maxUdiff=" << maxUdiff
           << " maxCoefDiff=" << maxCoefDiff << "\n";

    std::remove(f.c_str());
}

// ---------------------------------------------------------------------------
// Round trip WITHOUT any geometry (hasgeom==0 path on every point).
// ---------------------------------------------------------------------------
TEST(hdf5_roundtrip_no_geometry)
{
    const gsALMLandscape<real_t> ls =
        runToyExploration(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                          /*length*/0.05, /*verbose*/false);

    CHECK(ls.nCurves() >= 2);

    const std::string f = "gsALMExploration_test_roundtrip_nogeom.h5";
    ls.saveHDF5(f);

    gsALMLandscape<real_t> ls2;
    ls2.loadHDF5(f);

    CHECK_EQUAL(ls.nCurves(), ls2.nCurves());
    CHECK_EQUAL(ls.nPoints(), ls2.nPoints());

    real_t maxUdiff = 0.0;
    index_t nBif = 0;   // see the discrimination guard below
    // Discrimination guard for the negatives field (see hdf5_roundtrip above).
    index_t nNegSentinel = 0, nNegRecorded = 0;
    std::set<index_t> distinctNeg;   // see hdf5_roundtrip above
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & a = ls.curve(c);
        const gsALMLandscape<real_t>::Curve & b = ls2.curve(c);
        CHECK_EQUAL(a.points.size(),  b.points.size());
        CHECK_EQUAL(a.parentCurve,    b.parentCurve);
        CHECK_EQUAL(a.parentPointIdx, b.parentPointIdx);
        for (size_t p = 0; p != a.points.size(); ++p)
        {
            const gsALMLandscape<real_t>::Point & pa = a.points[p];
            const gsALMLandscape<real_t>::Point & pb = b.points[p];
            CHECK_EQUAL(0.0, math::abs(pa.L - pb.L));
            CHECK_EQUAL(pa.stability,     pb.stability);
            CHECK_EQUAL(pa.negatives,     pb.negatives);
            CHECK_EQUAL(pa.isBifurcation, pb.isBifurcation);
            CHECK_EQUAL(pa.equilibrium,   pb.equilibrium);
            // See hdf5_roundtrip above; genuine unresolved coverage is
            // hdf5_roundtrip_negatives_varies_and_unresolved_point_survives below.
            CHECK_EQUAL(pa.unresolved,    pb.unresolved);
            if (pa.isBifurcation) ++nBif;
            if (pa.negatives < 0) ++nNegSentinel;
            else { ++nNegRecorded; distinctNeg.insert(pa.negatives); }
            const real_t ud = (pa.U - pb.U).norm();
            maxUdiff = math::max(maxUdiff, ud);
            CHECK(ud < 1e-14);
            // No solution constructor was set: no geometry on either side.
            CHECK_EQUAL(0u, pa.deformed.nPatches());
            CHECK_EQUAL(0u, pb.deformed.nPatches());
        }
    }

    // Discrimination guard: `equilibrium` is uniformly true in this fixture BY DESIGN
    // (a converged extended solve certifies the point it accepted), so it cannot
    // discriminate here. isBifurcation is false on the
    // traced points and true on the stored singular point, so the per-point comparisons
    // above compare both values. The equilibrium == false case belongs to
    // the unresolved-singular path, covered by a dedicated fixture below.
    CHECK(nBif >= 1);

    // Discrimination guard: both a sentinel (-1) and a recorded (>= 0) negatives
    // value are genuinely reachable.
    // At least two DISTINCT recorded negatives values.
    CHECK(distinctNeg.size() >= 2);
    CHECK(nNegSentinel >= 1);
    CHECK(nNegRecorded >= 1);

    gsInfo << "  [hdf5_roundtrip_no_geometry] nCurves=" << ls.nCurves()
           << " nPoints=" << ls.nPoints()
           << " nBif=" << nBif
           << " nNegSentinel=" << nNegSentinel
           << " nNegRecorded=" << nNegRecorded
           << " maxUdiff=" << maxUdiff << "\n";

    std::remove(f.c_str());
}

// ---------------------------------------------------------------------------
// The explorer's per-curve .h5 checkpoint is written and reloadable.
// ---------------------------------------------------------------------------
TEST(hdf5_curve_checkpoint)
{
    const std::string prefix = "gsALMExploration_test_ckpt";
    // Same validated regime as the pitchfork tests above (no dedup removal after a checkpoint).
    const gsALMLandscape<real_t> ls =
        runToyExploration(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                          /*length*/0.05, /*verbose*/false, prefix);

    CHECK(ls.nCurves() >= 2);

    const std::string h5 = prefix + ".h5";
    const std::string csv = prefix + ".csv";

    // The checkpoint file must exist after solve().
    std::ifstream check(h5.c_str());
    const bool exists = check.is_open();
    check.close();
    gsInfo << "  [hdf5_curve_checkpoint] checkpoint file '" << h5
           << "' exists=" << (exists ? "yes" : "no") << "\n";
    CHECK(exists);

    // Its final rewrite must match the in-memory landscape.
    gsALMLandscape<real_t> ls2;
    ls2.loadHDF5(h5);
    CHECK_EQUAL(ls.nCurves(), ls2.nCurves());
    CHECK_EQUAL(ls.nPoints(), ls2.nPoints());

    gsInfo << "  [hdf5_curve_checkpoint] in-memory nCurves=" << ls.nCurves()
           << " reloaded nCurves=" << ls2.nCurves() << "\n";

    // Clean up both the .h5 and its .csv twin.
    std::remove(h5.c_str());
    std::remove(csv.c_str());
}

// ---------------------------------------------------------------------------
// The root-group schema-version marker is written on saveHDF5, and a
// round trip with the marker in place still reproduces the landscape.
// ---------------------------------------------------------------------------
TEST(hdf5_schema_version_attribute_is_written_and_roundtrip_survives)
{
    const gsALMLandscape<real_t> ls =
        runToyExploration(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                          /*length*/0.05, /*verbose*/false);
    CHECK(ls.nCurves() >= 2);

    const std::string f = "gsALMExploration_test_schema_ok.h5";
    ls.saveHDF5(f);

    int storedVersion = -1;
    bool hasAttr = false;
    {   // scoped: the probe handle must close before loadHDF5 reopens the file
        H5::H5File h(f, H5F_ACC_RDONLY);
        H5::Group root = h.openGroup("/");          // non-const: h5ReadIntAttr takes H5Object&
        hasAttr = root.attrExists("gsALMLandscapeSchemaVersion");
        if (hasAttr)
            storedVersion = gismo::internal::h5ReadIntAttr(root, "gsALMLandscapeSchemaVersion");
    }
    CHECK(hasAttr);
    CHECK_EQUAL((int)gsALMLandscape<real_t>::hdf5SchemaVersion(), storedVersion);
    // Pins the format version deliberately: a future schema bump must come with
    // a deliberate test update, not slip through.
    CHECK_EQUAL(1, (int)gsALMLandscape<real_t>::hdf5SchemaVersion());

    gsALMLandscape<real_t> ls2;
    ls2.loadHDF5(f);

    CHECK_EQUAL(ls.nCurves(), ls2.nCurves());
    CHECK_EQUAL(ls.nPoints(), ls2.nPoints());

    real_t maxUdiff = 0.0;
    index_t comparedPoints = 0;
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & a = ls.curve(c);
        const gsALMLandscape<real_t>::Curve & b = ls2.curve(c);
        CHECK_EQUAL(a.points.size(), b.points.size());
        for (size_t p = 0; p != a.points.size(); ++p)
        {
            const gsALMLandscape<real_t>::Point & pa = a.points[p];
            const gsALMLandscape<real_t>::Point & pb = b.points[p];
            CHECK_EQUAL(0.0, math::abs(pa.L - pb.L));
            const real_t ud = (pa.U - pb.U).norm();
            maxUdiff = math::max(maxUdiff, ud);
            CHECK(ud < 1e-14);
            ++comparedPoints;
        }
    }
    // Discrimination guard: a comparison loop that never executes must not pass
    // silently.
    CHECK_EQUAL(static_cast<index_t>(ls.nPoints()), comparedPoints);

    gsInfo << "  [hdf5_schema_version] version=" << storedVersion
           << " nCurves=" << ls.nCurves()
           << " nPoints=" << ls.nPoints()
           << " maxUdiff=" << maxUdiff << "\n";

    std::remove(f.c_str());
}

// ---------------------------------------------------------------------------
// A checkpoint whose schema-version attribute is absent (as an older
// binary would have written it) is rejected with an actionable message, and
// the target landscape is left untouched by the rejected load.
// ---------------------------------------------------------------------------
TEST(hdf5_legacy_file_without_schema_attribute_is_rejected)
{
    const gsALMLandscape<real_t> ls =
        runToyExploration(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                          /*length*/0.05, /*verbose*/false);
    CHECK(ls.nCurves() >= 2);

    const std::string fRef    = "gsALMExploration_test_schema_ref.h5";
    const std::string fLegacy = "gsALMExploration_test_schema_legacy.h5";
    ls.saveHDF5(fRef);
    ls.saveHDF5(fLegacy);
    {   // scoped: HDF5 refuses a conflicting open while this handle lives
        H5::H5File h(fLegacy, H5F_ACC_RDWR);
        H5::Group root = h.openGroup("/");
        root.removeAttr("gsALMLandscapeSchemaVersion");   // now indistinguishable
    }                                                     // from a pre-versioning file

    // Load the intact file first, so the rejection below has something to damage.
    gsALMLandscape<real_t> ls2;
    ls2.loadHDF5(fRef);
    const size_t nBefore = ls2.nCurves();
    CHECK(nBefore >= 2);

    std::ostringstream captured;
    std::streambuf * const oldBuf = std::cerr.rdbuf(captured.rdbuf());
    bool threw = false;
    try                                  { ls2.loadHDF5(fLegacy); }
    catch (const std::runtime_error &)   { threw = true; }
    catch (...)                          { std::cerr.rdbuf(oldBuf); throw; }
    std::cerr.rdbuf(oldBuf);             // restored on every path

    CHECK(threw);
    // Load-bearing: distinguishes "detected and reported" from "failed somewhere
    // inside the read" -- a rejection before m_curves.clear() must not touch ls2.
    CHECK_EQUAL(nBefore, ls2.nCurves());

    // Literal tokens from gsALMLandscape.hpp:347-359 only -- prose gets reworded.
    CHECK(captured.str().find("gsALMLandscapeSchemaVersion") != std::string::npos);
    CHECK(captured.str().find("bracketProbes")              != std::string::npos);

    gsInfo << "  [hdf5_legacy_rejected] nBefore=" << nBefore
           << " threw=" << (threw ? "yes" : "no")
           << " capturedLen=" << captured.str().size() << "\n";

    std::remove(fRef.c_str());
    std::remove(fLegacy.c_str());
}

// ---------------------------------------------------------------------------
// A checkpoint whose schema-version attribute carries a different
// value is likewise rejected, with the mismatch reported and the target
// landscape left untouched.
// ---------------------------------------------------------------------------
TEST(hdf5_schema_version_mismatch_is_rejected)
{
    const gsALMLandscape<real_t> ls =
        runToyExploration(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                          /*length*/0.05, /*verbose*/false);
    CHECK(ls.nCurves() >= 2);

    const std::string fRef   = "gsALMExploration_test_schema_ref2.h5";
    const std::string fBogus = "gsALMExploration_test_schema_bogus.h5";
    ls.saveHDF5(fRef);
    ls.saveHDF5(fBogus);
    {   // scoped: see hdf5_legacy_file_without_schema_attribute_is_rejected above
        H5::H5File h(fBogus, H5F_ACC_RDWR);
        H5::Group root = h.openGroup("/");
        H5::Attribute a = root.openAttribute("gsALMLandscapeSchemaVersion");
        int bogus = 999;
        a.write(H5::PredType::NATIVE_INT, &bogus);
    }

    gsALMLandscape<real_t> ls2;
    ls2.loadHDF5(fRef);
    const size_t nBefore = ls2.nCurves();
    CHECK(nBefore >= 2);

    std::ostringstream captured;
    std::streambuf * const oldBuf = std::cerr.rdbuf(captured.rdbuf());
    bool threw = false;
    try                                  { ls2.loadHDF5(fBogus); }
    catch (const std::runtime_error &)   { threw = true; }
    catch (...)                          { std::cerr.rdbuf(oldBuf); throw; }
    std::cerr.rdbuf(oldBuf);             // restored on every path

    CHECK(threw);
    CHECK_EQUAL(nBefore, ls2.nCurves());

    // "schema version" occurs in BOTH messages (gsALMLandscape.hpp:352 and :356),
    // so it cannot discriminate the mismatch path from the absent-attribute path.
    // "was written with" is unique to the mismatch message (:356).
    CHECK(captured.str().find("999")             != std::string::npos);
    CHECK(captured.str().find("was written with") != std::string::npos);

    gsInfo << "  [hdf5_version_mismatch] injected=999"
           << " threw=" << (threw ? "yes" : "no") << "\n";

    std::remove(fRef.c_str());
    std::remove(fBogus.c_str());
}

#endif // gsHDF5_ENABLED

#ifndef gsHDF5_ENABLED
// Visible marker so a non-HDF5 build shows the suite shrank for a known reason.
TEST(hdf5_skipped_not_enabled)
{
    gsInfo << "gsALMExploration_test: HDF5 round-trip tests skipped "
              "(gsHDF5 not enabled in this build).\n";
}
#endif

// ===========================================================================
// Riks fold coverage: closed-form limit point + backward seed.
//
// == The fold model (fully closed-form, all-polynomial) ==
// This is "Fixture F" of gsALMTestProblems.h. Residual convention identical to
// the pitchfork toy above (R = F_int(u) - lambda*Force, K = +dR/du), but with a
// SINGLE fold instead of a pitchfork:
//     F_int(u) = ( 2*u1 - u1^2, u2 ),   Force = (1,0)^T
//     R1 = 2*u1 - u1^2 - lambda
//     R2 = u2
//     K  = diag( 2 - 2*u1, 1 )
// Equilibria: u2 = 0, lambda = 2*u1 - u1^2 -- one parabola with a fold at
// u* = (1,0), lambda* = 1. det K = 2 - 2*u1: stable (PD) for u1 < 1, unstable
// for u1 > 1. Critical mode at the fold is V = (1,0)^T => |V.Force| = 1 >> tol
// => LIMIT point (contrast the pitchfork's V.Force = 0 => branch point). No
// bifurcation anywhere => the explorer must create no branch jobs.
//
// These three tests exercise code paths the pitchfork tests never touch:
//   (1) gsALMRiks rounding a fold (gsALMLoadControl cannot);
//   (2) limit-point classification (marked, NO jobs) + the extended
//       singular-point solve CONVERGING AT a fold (fold tangent diag(0,1) ->
//       diagonal-shift ladder);
//   (3) backward seed tracing (Job.backward=true), never executed elsewhere.
// ===========================================================================

/// Records the (U,L) that the singular-point BISECTION stage hands to the
/// extended system. Behaviour-neutral: it delegates to the base implementation.
class ExtendedSeedProbe : public gsALMRiks<real_t>
{
    typedef gsALMRiks<real_t> Base;
public:
    ExtendedSeedProbe(const gsStructuralAnalysisOps<real_t>::Jacobian_t   & J,
                      const gsStructuralAnalysisOps<real_t>::ALResidual_t & R,
                      const gsVector<real_t>                              & F)
    : Base(J,R,F), m_extCalls(0), m_seedL(0) {}

    void    resetProbe() { m_extCalls = 0; }
    index_t extendedCalls() const { return m_extCalls; }
    const gsVector<real_t> & extendedSeedU() const { return m_seedU; }
    real_t                   extendedSeedL() const { return m_seedL; }

protected:
    bool _extendedSystemSolve(const gsVector<real_t> & U, const real_t L,
                              const real_t tol)
    {
        ++m_extCalls; m_seedU = U; m_seedL = L;
        return Base::_extendedSystemSolve(U,L,tol);
    }

private:
    index_t          m_extCalls;
    gsVector<real_t> m_seedU;
    real_t           m_seedL;
};

// Owns a LIVE gsALMRiks solver + explorer configured for the fold model. Unlike
// runToyExploration (which returns the landscape by value and lets its solver
// die), riks_fold_extended_solve needs the solver ALIVE after solve() to call
// computeSingularPoint, so the fixture holds solver + explorer as members. gsALMBase copies its
// callbacks/Force by value (gsALMBase.h: m_residualFun/m_forcing/m_jacobian), so
// the members' lifetimes are otherwise irrelevant to correctness. Option regime
// mirrors runToyExploration but with gsALMRiks (which can round a fold).
struct RiksFoldFixture
{
    AlmProblem               prob;
    ExtendedSeedProbe        solver;
    gsALMExplorationAdapter<real_t> access;
    gsALMExploration<real_t> expl;

    RiksFoldFixture()
    :
    prob(foldProblem()),
    solver(prob.Jacobian, prob.ALResidual, prob.Force),
    access(&solver),
    expl(&access)
    {
        solver.options().setString("Solver","SimplicialLDLT");
        solver.options().setInt   ("BifurcationMethod",0);   // 0: determinant
        solver.options().setReal  ("Length",0.05);
        solver.options().setReal  ("Perturbation",10);
        solver.options().setReal  ("SingularPointComputeTolE",1e-8);
        solver.options().setReal  ("SingularPointComputeTolB",1e-6); // bisection ON
        solver.options().setReal  ("SingularPointTestTol",1e-6);
        solver.options().setReal  ("Tol",1e-10);
        solver.options().setInt   ("MaxIter",50);
        solver.options().setSwitch("Verbose",false);
        solver.options().setSwitch("SingularPointComposite",true); // fold extended solve on-manifold
        solver.applyOptions();
        solver.initialize();

        expl.options().setInt   ("MaxCurves",4);
        expl.options().setInt   ("MaxPointsPerCurve",60);
        expl.options().setReal  ("Length",0.05);
        expl.options().setReal  ("SwitchLength",0.05);
        expl.options().setInt   ("BranchPoints",2);
        expl.options().setReal  ("DedupTol",1e-4);
        expl.options().setInt   ("StartSteps",3);
        expl.options().setSwitch("Verbose",false);
    }
};

// ---------------------------------------------------------------------------
// gsALMRiks rounds the fold; limit point => single curve, no jobs.
// ---------------------------------------------------------------------------
TEST(riks_fold_rounding)
{
    RiksFoldFixture fix;
    gsVector<real_t> U0 = gsVector<real_t>::Zero(2);   // rest state => no backward job
    fix.expl.solve(U0, 0.0);
    const gsALMLandscape<real_t> & ls = fix.expl.landscape();
    dumpLandscape(ls);

    // Limit point => no branch jobs; rest-state seed => no backward job => 1 curve.
    CHECK_EQUAL(1u, ls.nCurves());

    if (ls.nCurves() == 1)
    {
        const gsALMLandscape<real_t>::Curve & cv = ls.curve(0);

        // Exactly one stability sign change over regular (stability != 0) points,
        // and it is +1 -> -1 (stable arm below the fold, unstable arm above).
        index_t flips = 0, prevStab = 0;
        bool posToNeg = false;
        for (size_t p = 0; p != cv.points.size(); ++p)
        {
            const index_t s = cv.points[p].stability;
            if (s == 0) continue;                 // no singular markers on a limit point
            if (prevStab != 0 && s != prevStab)
            {
                ++flips;
                posToNeg = (prevStab == +1 && s == -1);
            }
            prevStab = s;
        }
        CHECK_EQUAL(1, flips);
        CHECK(posToNeg);

        // lambda never exceeds lambda* = 1 (beyond solver tol) and the trace
        // actually reaches the fold (near it 1-lambda = (1-u1)^2).
        real_t Lmax = cv.points.front().L;
        for (size_t p = 0; p != cv.points.size(); ++p)
            Lmax = math::max(Lmax, cv.points[p].L);
        CHECK(Lmax <= 1.0 + 1e-6);
        CHECK(Lmax >= 0.99);

        // The curve continues PAST the fold (Riks rounded it, did not die on it):
        // final point is on the unstable arm u1 > 1 with L < lambda_max.
        if (!cv.points.empty())
        {
            const gsALMLandscape<real_t>::Point & last = cv.points.back();
            CHECK(last.U[0] > 1.0);
            CHECK(last.L < Lmax);
        }
    }
}

// ---------------------------------------------------------------------------
// Extended singular-point solve CONVERGES AT the fold (u*=(1,0), L*=1).
// Exercises the diagonal-shift ladder (fold tangent diag(0,1)).
// ---------------------------------------------------------------------------
TEST(riks_fold_extended_solve)
{
    RiksFoldFixture fix;
    gsVector<real_t> U0 = gsVector<real_t>::Zero(2);
    fix.expl.solve(U0, 0.0);
    const gsALMLandscape<real_t> & ls = fix.expl.landscape();

    CHECK_EQUAL(1u, ls.nCurves());
    if (ls.nCurves() != 1)
        return;

    const gsALMLandscape<real_t>::Curve & cv = ls.curve(0);

    // First unstable (-1) point; the point just before it is the last stable
    // (+1) pre-crossing point that seeds the extended solve.
    index_t firstNeg = -1;
    for (size_t p = 0; p != cv.points.size(); ++p)
        if (cv.points[p].stability == -1) { firstNeg = static_cast<index_t>(p); break; }
    CHECK(firstNeg > 0);

    if (firstNeg > 0)
    {
        const index_t preFlip = firstNeg - 1;
        const gsVector<real_t> Uk = cv.points[preFlip].U;
        const real_t           Lk = cv.points[preFlip].L;

        // testPoint=false is REQUIRED: with true, _computeSingularPoint classifies
        // this as a limit point and skips the extended solve. jacobian=true so the
        // solve starts from a freshly assembled tangent at (Uk,Lk).
        fix.solver.resetProbe();
        gsStatus st = fix.solver.computeSingularPoint(Uk, Lk,
                          /*switchBranch=*/false, /*jacobian=*/true,
                          /*testPoint=*/false);

        CHECK(st == gsStatus::Success);
        if (st == gsStatus::Success)
        {
            CHECK_CLOSE(1.0, fix.solver.solutionL(), 1e-6);
            const gsVector<real_t> Ustar = fix.solver.solutionU();
            CHECK_CLOSE(1.0, Ustar[0], 1e-6);   // u1* = 1
            CHECK_CLOSE(0.0, Ustar[1], 1e-6);   // u2* = 0

            // The bisection stage must not DE-LOCALIZE its seed. Without this
            // check, an off-by-one corrector loop would march MaxIter-1 forward steps and hand
            // the extended solve L = 0.819767 for an input of L = 0.995861, with the fold at
            // L* = 1 -- i.e. this test would pass because stage 2 recovered from
            // stage 1, not because stage 1 was correct.
            gsInfo<<"  [G5] extended-solve seed: L = "<<fix.solver.extendedSeedL()
                  <<"  (input L = "<<Lk<<", fold L* = 1)\n";
            CHECK_EQUAL(1, fix.solver.extendedCalls());
            CHECK(math::abs(fix.solver.extendedSeedL() - 1.0)
                  <= math::abs(Lk - 1.0) + 1e-10);
        }
    }
}

// ---------------------------------------------------------------------------
// Backward seed tracing (Job.backward=true) from a mid-branch seed.
// ---------------------------------------------------------------------------
TEST(riks_backward_seed)
{
    RiksFoldFixture fix;
    // Exact mid-branch equilibrium: lambda = 2*u1 - u1^2 = 0.75 at u1 = 0.5,
    // u2 = 0. Non-rest seed => explorer queues BOTH a forward and a backward job.
    gsVector<real_t> U0(2); U0 << 0.5, 0.0;
    fix.expl.solve(U0, 0.75);
    const gsALMLandscape<real_t> & ls = fix.expl.landscape();
    dumpLandscape(ls);

    // Both arc-length directions are swept into ONE curve with two ends (no branch
    // jobs here: limit point only).
    CHECK_EQUAL(1u, ls.nCurves());
    if (ls.nCurves() != 1)
        return;

    const gsALMLandscape<real_t>::Curve & cv = ls.curve(0);
    CHECK(cv.points.size() > 2u);
    if (cv.points.size() <= 2u)
        return;

    // The curve carries BOTH behaviours: the direction that reaches the fold
    // gives a +1 -> -1 stability flip, the other stays stable down to low load.
    bool    hasFlip = false;
    index_t prev = 0, nNeg = 0, nPos = 0;
    real_t  Lmax = cv.points.front().L, Lmin = cv.points.front().L;
    for (size_t p = 0; p != cv.points.size(); ++p)
    {
        const index_t s = cv.points[p].stability;
        Lmax = math::max(Lmax, cv.points[p].L);
        Lmin = math::min(Lmin, cv.points[p].L);
        if (s == 0) continue;
        if (s == -1) ++nNeg; else ++nPos;
        if (prev != 0 && s != prev) hasFlip = true;
        prev = s;
    }
    CHECK(hasFlip);          // the fold is rounded within this one curve
    CHECK(nPos > 0);         // a stable stretch exists
    CHECK(nNeg > 0);         // an unstable stretch exists

    // One end reaches the fold (lambda -> lambda* = 1); the other traces back
    // through/past the rest state into lambda < 0.05.
    CHECK(Lmax >= 0.99);
    CHECK(Lmin <= 0.05);

    // Every stored point of BOTH SWEEPS lies on the closed-form manifold
    // (u2 = 0, lambda = 2*u1 - u1^2) to corrector tolerance.
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & cvc = ls.curve(c);
        for (size_t p = 0; p != cvc.points.size(); ++p)
        {
            const gsVector<real_t> & U = cvc.points[p].U;
            const real_t L  = cvc.points[p].L;
            const real_t u1 = U[0];
            CHECK(math::abs(U[1]) <= 1e-8);
            CHECK(math::abs(L - (2.0*u1 - u1*u1)) <= 1e-8);
        }
    }
}

// ---------------------------------------------------------------------------
// A step that did NOT return gsStatus::Success must
// never contribute a landscape point.
//
// MECHANISM UNDER TEST. If gsALMExploration<T>::traceCurve()'s retry predicate fired only on
// NotConverged/AssemblyError, a SolverError would fall through to
// the "Converged step: record the point" branch. What would be recorded there is the
// PREVIOUS state, unmoved: m_U += m_DeltaU happens in iterationFinish() only
// (gsALMLoadControl<T>::iterationFinish), which gsALMBase<T>::_step() reaches
// only on convergence -- so solutionU()/solutionL() still return the seed
// bit-exactly. traceCurve()'s progress guard rejects exactly that, but it is
// skipped while stepsTaken == 0, so the FIRST step of a curve would store its own
// seed as a traced point.
//
// This was measured on example_ModifiedBratuExploration --sptestit 7 -m 2,
// where the two seed-curve legs of the c = 1.5 seed each stored one row equal to
// the seed (L = 1.5*exp(-1.5), ||U|| = 1.5*sqrt(34)).
// ---------------------------------------------------------------------------

/// gsALMLoadControl that injects exactly \a nFail SolverErrors into the first
/// step(s) of the (0-based) \a atSweep-th SWEEP traced by gsALMExploration.
///
/// Returning without calling the base step() leaves m_U/m_L untouched, which is
/// precisely what a real throw-3 out of gsALMBase<T>::factorizeMatrix does: the
/// throw escapes before iterationFinish() commits anything.
///
/// The counter hangs off setPrevious(), which gsALMExploration<T>::traceSweep
/// calls exactly ONCE per SWEEP (its seeding block, next to
/// setIndicator(0)); every other state write goes through setSolution(). Counting
/// step() calls instead would depend on how many steps earlier sweeps take.
///
/// It counts SWEEPS, not curves: since one job sweeps both arc-length directions
/// into one curve, a two-direction curve seeds the solver twice. The arming index
/// is therefore a sweep index -- see runFlakyExploration for the mapping used here.
class FlakyLoadControl : public gsALMLoadControl<real_t>
{
    typedef gsALMLoadControl<real_t> Base;
public:
    FlakyLoadControl(ALMJacobian_t & Jacobian, ALMResidual_t & ALResidual,
                     gsVector<real_t> & Force)
    : Base(Jacobian,ALResidual,Force),
      m_sweep(-1), m_atSweep(-1), m_left(0), m_fired(0)
    {}

    /// Inject \a nFail SolverErrors starting at the first step of sweep \a atSweep.
    /// nFail == 0 arms the mock without injecting anything (the control state).
    void arm(index_t atSweep, index_t nFail)
    { m_atSweep = atSweep; m_left = nFail; m_fired = 0; }

    /// Number of SolverErrors actually injected (0 if the arming never landed).
    index_t fired() const { return m_fired; }

    void setPrevious(const gsVector<real_t> & Uprev, const real_t & Lprev)
    {
        ++m_sweep;                       // one call per traced SWEEP
        Base::setPrevious(Uprev,Lprev);
    }

    gsStatus step()
    {
        if (m_sweep == m_atSweep && m_left > 0)
        {
            --m_left; ++m_fired;
            return gsStatus::SolverError;  // m_U / m_L deliberately untouched
        }
        return Base::step();
    }

private:
    index_t m_sweep;    ///< index of the sweep currently being traced
    index_t m_atSweep;  ///< sweep to inject into (-1 = never)
    index_t m_left;     ///< injections remaining
    index_t m_fired;    ///< injections performed
};

/// Two-seed exploration on fixture P with a FlakyLoadControl.
///
/// Seed A is the pristine rest state, so it is swept in the FORWARD direction
/// only; seed B is the exact fundamental-branch equilibrium (u1 = lambda, u2 = 0)
/// at lambda = 0.5, which is swept forward AND backward into ONE curve. SWEEPS are
/// therefore ordered 0 = seed A forward, 1 = seed B forward, 2 = seed B backward,
/// giving TWO curves (0 = seed A, 1 = seed B, 6 points from 2 sweeps). The
/// injection targets sweep 1 -- the SECOND seed's first step, mirroring the driver
/// evidence.
/// Sweep 0 having run first also guarantees m_jacMat is populated, so the
/// fall-through's computeStability(false) has a matrix to work on.
///
/// POINT ORDER of the merged curve 1: traceCurve reverts the first sweep's block
/// so the curve reads far-end -> seed -> far-end. With MaxPointsPerCurve = 3 that
/// is points[0..2] = sweep 1 reversed and points[3..5] = sweep 2, so the point
/// traced FIRST by sweep 1 -- the one the defect under test would replace by a
/// phantom copy of the seed -- is points[2], not points[0].
gsALMLandscape<real_t> runFlakyExploration(index_t nFail, index_t & firedOut,
                                           real_t length = 0.05)
{
    AlmProblem prob = pitchforkProblem();

    FlakyLoadControl solver(prob.Jacobian, prob.ALResidual, prob.Force);
    solver.options().setString("Solver","SimplicialLDLT");
    solver.options().setInt   ("BifurcationMethod",0);   // 0: determinant
    solver.options().setReal  ("Length",length);
    solver.options().setReal  ("Tol",1e-10);
    solver.options().setInt   ("MaxIter",50);
    solver.options().setSwitch("Verbose",false);
    solver.applyOptions();
    solver.initialize();
    solver.arm(/*atSweep=*/1, nFail);

    gsALMExplorationAdapter<real_t> access(&solver);
    gsALMExploration<real_t> expl(&access);
    expl.options().setInt   ("MaxCurves",4);
    expl.options().setInt   ("MaxPointsPerCurve",3);
    expl.options().setReal  ("Length",length);
    expl.options().setReal  ("SwitchLength",length);
    expl.options().setInt   ("BranchPoints",0);   // no branch jobs: curve ids stay 0,1
    expl.options().setReal  ("DedupTol",1e-4);
    expl.options().setInt   ("StartSteps",3);
    expl.options().setSwitch("Verbose",false);

    std::vector<std::pair<gsVector<real_t>,real_t> > seeds;
    { gsVector<real_t> U(2); U << 0.0, 0.0; seeds.push_back(std::make_pair(U,0.0)); }
    { gsVector<real_t> U(2); U << 0.5, 0.0; seeds.push_back(std::make_pair(U,0.5)); }

    expl.solve(seeds);
    firedOut = solver.fired();
    return expl.landscape();
}

// ---------------------------------------------------------------------------
// Control: the mock ARMED WITH ZERO failures changes nothing.
//
// Declared before exploration_failed_step_is_not_recorded so that its verdict is on stdout even if the injected
// run misbehaves. Without this control, a failure of exploration_failed_step_is_not_recorded could equally be an
// artifact of the two-seed setup or of the subclass itself rather than of the
// injected SolverError. It carries its two seed checks but NOT the halved-arc-length
// assertion, which is specific to the retry.
// ---------------------------------------------------------------------------
TEST(exploration_flaky_mock_is_neutral_when_not_failing)
{
    const real_t     seedL = 0.5;
    gsVector<real_t> seedU(2); seedU << 0.5, 0.0;

    index_t fired = -1;
    const gsALMLandscape<real_t> ls = runFlakyExploration(/*nFail=*/0, fired);
    dumpLandscape(ls);

    CHECK_EQUAL(0, fired);              // nothing was injected
    CHECK_EQUAL(2u, ls.nCurves());      // seed A (1 sweep), seed B (2 sweeps, one curve)
    if (ls.nCurves() != 2) return;

    CHECK_EQUAL(3u, ls.curve(0).points.size());
    CHECK_EQUAL(6u, ls.curve(1).points.size());   // 3 + 3, both directions
    if (ls.curve(1).points.size() != 6) return;

    // The same two tolerance-free gates exploration_failed_step_is_not_recorded uses, in an ORDER-INDEPENDENT
    // form: an unmocked step never records the seed, so NO point of the merged
    // curve may equal it. Written over all points so that the gate cannot be
    // defeated by a change of point ordering.
    for (size_t p = 0; p != ls.curve(1).points.size(); ++p)
    {
        const gsALMLandscape<real_t>::Point & pt = ls.curve(1).points[p];
        CHECK(pt.L != seedL || (pt.U - seedU).norm() > 0);
    }

    // A plain load-control step from the seed advances lambda by the full arc
    // length. points[2] is the point traced FIRST by sweep 1 (see the point-order
    // note on runFlakyExploration).
    const gsALMLandscape<real_t>::Point & p0 = ls.curve(1).points[2];
    CHECK(p0.L != seedL);
    CHECK((p0.U - seedU).norm() > 0);
    CHECK_CLOSE(seedL + 0.05, p0.L, 1e-12);
}

// ---------------------------------------------------------------------------
// A SolverError on a curve's FIRST step must not be recorded.
//
// The two seed checks are the gates and are deliberately TOLERANCE-FREE: a
// recorded failed step stores the seed BIT-EXACTLY, because nothing committed.
//
// There is deliberately no row-count assertion: with
// MaxPointsPerCurve = 3 every curve is capped, so the phantom row DISPLACES a
// real row rather than adding one -- ls.nPoints() is 9 with or without the
// phantom row and would pin nothing. Row COUNT is only a usable signal on the driver,
// where a curve that stores nothing is dropped entirely by traceCurve's
// closing "points.empty() => removeLastCurve()" branch.
// ---------------------------------------------------------------------------
TEST(exploration_failed_step_is_not_recorded)
{
    const real_t     seedL = 0.5;
    gsVector<real_t> seedU(2); seedU << 0.5, 0.0;

    index_t fired = -1;
    const gsALMLandscape<real_t> ls = runFlakyExploration(/*nFail=*/1, fired);
    dumpLandscape(ls);

    // The injection landed: a silent mis-arm would make the gates below pass for
    // the wrong reason.
    CHECK_EQUAL(1, fired);
    CHECK_EQUAL(2u, ls.nCurves());
    if (ls.nCurves() != 2) return;
    CHECK_EQUAL(6u, ls.curve(1).points.size());
    if (ls.curve(1).points.size() != 6) return;

    // ORDER-INDEPENDENT: the phantom row a recorded failed step produces is the
    // seed BIT-EXACTLY, so no point of the merged curve may equal the seed --
    // wherever the two-sweep assembly happens to put it.
    for (size_t p = 0; p != ls.curve(1).points.size(); ++p)
    {
        const gsALMLandscape<real_t>::Point & pt = ls.curve(1).points[p];
        CHECK(pt.L != seedL || (pt.U - seedU).norm() > 0);
    }

    const gsALMLandscape<real_t>::Point & p0 = ls.curve(1).points[2];
    CHECK(p0.L != seedL);
    CHECK((p0.U - seedU).norm() > 0);

    // The retry halves the arc length once and then succeeds.
    CHECK_CLOSE(seedL + 0.05/2, p0.L, 1e-12);

    // Curve 0 never saw an injection and is unaffected.
    CHECK_EQUAL(3u, ls.curve(0).points.size());
}

// ===========================================================================
// Localize BEFORE classify: the bisected crossing lands on the
// analytic fork, not on the coarse accepted-point grid.
// (classifying at the raw pre-crossing accepted point, 0.2 from lambda* = 1, is the failure
// this guards against).
// ===========================================================================

/// Reaches the protected _localizeCrossing() (gsALMExploration.h) the way C++
/// intends, by deriving.
class ExplorationLocalizeProbe : public gsALMExploration<real_t>
{
    typedef gsALMExploration<real_t> Base;
public:
    explicit ExplorationLocalizeProbe(gsALMExplorationSolver<real_t> * solver) : Base(solver) {}

    bool localizeCrossing(const gsVector<real_t> & Uold, real_t Lold, index_t negOld,
                          const gsVector<real_t> & Ucur, real_t Lcur, index_t negCur,
                          real_t dLb, real_t dLb0, index_t cid,
                          gsVector<real_t> & Uloc, real_t & Lloc, real_t & bracket)
    {
        return this->_localizeCrossing(Uold,Lold,negOld,Ucur,Lcur,negCur,dLb,dLb0,cid,
                                       Uloc,Lloc,bracket);
    }
};

TEST(localized_crossing_lands_on_the_analytic_fork)
{
    // Fixture P, gsALMLoadControl (Length IS the lambda increment): with
    // Length=0.4 the accepted points land at lambda=0.4,0.8,1.2, so the inertia
    // flip (0->1) is bracketed on [0.8,1.2] and the raw pre-crossing point sits
    // 0.2 away from lambda*=1.
    AlmProblem prob = pitchforkProblem();
    gsALMLoadControl<real_t> solver(prob.Jacobian, prob.ALResidual, prob.Force);
    solver.options().setString("Solver","SimplicialLDLT");
    solver.options().setInt   ("BifurcationMethod",0);
    solver.options().setReal  ("Length",0.4);
    solver.options().setReal  ("SingularPointComputeTolE",1e-8);
    solver.options().setReal  ("SingularPointComputeTolB",1e-6);
    solver.options().setReal  ("SingularPointTestTol",1e-6);
    solver.options().setReal  ("Tol",1e-10);
    solver.options().setInt   ("MaxIter",50);
    solver.options().setSwitch("Verbose",false);
    solver.applyOptions();
    solver.initialize();

    gsALMExplorationAdapter<real_t> access(&solver);
    ExplorationLocalizeProbe expl(&access);
    expl.options().setReal("Length",0.4);   // read back below, not hard-coded in the assertion
    // BisecMax/BisecLengthFloor left at their defaults (defaultOptions()).

    gsVector<real_t> Uold(2); Uold << 0.8, 0.0;
    gsVector<real_t> Ucur(2); Ucur << 1.2, 0.0;
    const real_t Lold = 0.8, Lcur = 1.2;
    const real_t dLb = 0.4, dLb0 = 0.4;
    const index_t negOld = 0, negCur = 1;   // K=diag(1,1-lambda): negatives=0 for lambda<1, 1 for lambda>1

    // Seed the solver first, mirroring traceSweep's own FALLBACK-NUDGE seeding
    // block: each bisection trial is a
    // corrector-converged step FROM (Uold,Lold).
    solver.setSolution(Uold,Lold);
    solver.setPrevious(Uold,Lold);
    solver.setIndicator(0);
    solver.setLength(dLb);

    gsVector<real_t> Uloc; real_t Lloc = 0.0, bracket = 0.0;
    const bool localized = expl.localizeCrossing(Uold,Lold,negOld, Ucur,Lcur,negCur,
                                                  dLb,dLb0, /*cid*/0, Uloc,Lloc,bracket);
    CHECK(localized);

    const real_t  length   = expl.options().getReal("Length");
    const index_t bisecMax = expl.options().getInt("BisecMax");
    const real_t  errLoc   = math::abs(Lloc - 1.0);
    gsInfo<<"  localized: Lloc="<<Lloc<<"  Uloc=("<<Uloc[0]<<","<<Uloc[1]
          <<")  bracket="<<bracket<<"  |Lloc-1|="<<errLoc
          <<"  |Lloc-1|/bracket="<<errLoc/bracket
          <<"  (Length="<<length<<", BisecMax="<<bisecMax<<")\n";

    // Accuracy bound. The dyadic bound |Lloc-1| <= Length/2^BisecMax does not follow from the
    // algorithm: the ladder spends 1 FAILED probe at the singular midpoint and a failed probe
    // does not halve the bracket, so the true bracket is ~3x that bound (the measured error
    // 3.90625e-4 equals Length/2^BisecMax, so that bound held only through a 1e-8 slack).
    //
    // What the algorithm DOES guarantee (_localizeCrossing): Lloc is the lambda of
    // the LOW (pre-crossing) bracket endpoint, bracket = |shi-slo|, and the loop
    // invariant negLo != negHi keeps the crossing INSIDE [slo,shi]. Here lambda is
    // affine and increasing in s (gsALMLoadControl: Length IS the lambda
    // increment), so lambda* = 1 must satisfy Lloc <= 1 <= Lloc + bracket. Same
    // reasoning as the sibling test's Arm B consistency check.
    //
    // The bound below is therefore ~3x looser than the dyadic one; discriminating power comes
    // from the ONE-SIDED check, whose sensitivity (3.9e-4 upward) is of the dyadic order.
    //
    // No slack term is added anywhere below, on purpose: the measured margins are
    // 3.9e-4 / 7.8e-4 / ~341x, i.e. ~1e12 ULP of double, so a slack could only hide a
    // wrong bound.
    //
    // Arm A below pins `bracket` itself against a mechanism prediction that contains
    // 2^BisecMax. The accuracy bound reads the reported bracket, so a change in the
    // failed-probe count moves Arm A's pin only and cannot flip this bound into a
    // false FAIL.
    CHECK(bracket > 0.0);                       // out-parameter observability: `bracket` is
                                                // initialised 0.0 above, so this proves the callee
                                                // wrote it (cf. the mis-arm concern earlier in this
                                                // file) and it is load-bearing for the negative
                                                // control below, which is vacuous at bracket == 0.
    CHECK(bracket < math::abs(dLb));            // the bracket actually NARROWED from its initial
                                                // shi-slo = dLb = 0.4 (measured 1.171875e-3, ~341x):
                                                // fails exactly when the localization did nothing.
    CHECK(Lloc <= 1.0);                         // low endpoint is on the PRE-crossing side
    CHECK(1.0 <= Lloc + bracket);               // ... and the crossing is inside the bracket
    CHECK(errLoc <= bracket);                   // the headline accuracy form; IMPLIED by the
                                                // two containment checks above.

    // Non-vacuity control, asserted in the SAME test: the SAME predicate REJECTS a
    // localization displaced by two bracket widths.
    const real_t LlocBad = Lloc - 2.0*bracket;
    CHECK(!(LlocBad <= 1.0 && 1.0 <= LlocBad + bracket));

    // Arm A -- WHICH stop condition ended the bisection. reason/probes are locals of
    // _localizeCrossing and are printed only under
    // Verbose, so the reason is inferred from `bracket` and the options.
    //
    // NOT the naive dyadic guess |dLb|/2^BisecMax (MEASURED
    // ratio against that guess is 3, not 1). Mechanism, confirmed with a
    // Verbose=true run: sprobe is initialised to
    // (slo+shi)/2 = dLb/2 = 0.2 BEFORE the loop, i.e. the FIRST probe lands exactly
    // at lambda = Lold+0.2 = 1 = lambda*, where K* = diag(1,0) is SINGULAR -- the
    // corrector cannot converge there. That probe fails, taking
    // _localizeCrossing()'s non-converged-probe branch (`sprobe = (slo + sprobe) / (T)2;`),
    // consuming one of the BisecMax attempts and
    // retreating sprobe to 0.1, which DOES converge and sets slo=0.1 -- narrowing
    // the effective bracket from dLb=0.4 to 0.3 using 2 of the BisecMax probes.
    // Every remaining probe is then a clean midpoint halving of THAT 0.3, so
    // bracket = 0.3/2^(BisecMax-2) = 3*|dLb|/2^BisecMax. The Verbose trace confirms
    // this exactly: "10 probe(s), stopped on BisecMax, bracket width = 0.00117188"
    // = 3*0.4/1024. This is deterministic for this pure-algebra fixture (the
    // corrector always fails at the exact singular midpoint); a future change to
    // corrector robustness at a singular Jacobian could move it, which is exactly
    // the kind of regression an EQUALITY (not a <= bound) is meant to catch.
    const real_t floorA      = expl.options().getReal("BisecLengthFloor") * math::abs(dLb0);
    const real_t capBracketA = 3.0 * math::abs(dLb) / math::pow(2.0,(double)bisecMax);
    gsInfo<<"  bracket="<<bracket<<"  cap=3*|dLb|/2^BisecMax="<<capBracketA
          <<"  ratio="<<bracket/capBracketA<<"  floor="<<floorA<<"\n";
    CHECK_CLOSE(capBracketA, bracket, 1e-9*capBracketA);   // stopped on BisecMax: one failed probe at the singular midpoint narrows 0.4 to 0.3, then every remaining probe is a clean midpoint halving of that 0.3
    CHECK(bracket > floorA);                               // the FLOOR branch did not stop it

    // Contrast, asserted in the SAME test so it cannot be vacuous: the raw
    // pre-crossing point is NOT close, and the localization is a genuine
    // improvement of several orders of magnitude.
    CHECK(math::abs(Lold - 1.0) > 0.1);
    const real_t ratio = math::abs(Lold - 1.0) / math::max(math::abs(Lloc - 1.0),(real_t)1e-300);
    gsInfo<<"  |Lold-L*| / |Lloc-L*| = "<<ratio<<" (expect large)\n";

    // --- supporting black-box half: the full explorer, default SingularPointTestTol
    const gsALMLandscape<real_t> ls =
        runToyExploration(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                          /*length*/0.4, /*verbose*/true);
    CHECK(ls.nCurves() >= 2);
    const std::vector<index_t> bifs = ls.bifurcationIndices(0);
    CHECK(!bifs.empty());
    if (!bifs.empty())
    {
        const gsALMLandscape<real_t>::Point & bp = ls.curve(0).points[bifs.front()];
        CHECK_CLOSE(1.0, bp.L,    1e-5);
        CHECK_CLOSE(1.0, bp.U[0], 1e-5);
    }

    // Diagnostic only (this number moves by orders of magnitude with
    // SingularPointTestIt -- printed, never gated).
    gsALMLoadControl<real_t> diag(prob.Jacobian, prob.ALResidual, prob.Force);
    diag.options().setString("Solver","SimplicialLDLT");
    diag.options().setInt   ("BifurcationMethod",0);
    diag.options().setSwitch("Verbose",false);
    diag.applyOptions();
    diag.initialize();
    diag.setSolution(Uold,Lold);
    diag.isBifurcation(true);
    const real_t diagCosine = math::abs(diag.solutionV().normalized().dot(prob.Force))
                             / prob.Force.norm();
    gsInfo<<"  raw pre-crossing (lambda=0.8) mode-force cosine = "
          <<diagCosine<<" (diagnostic only)\n";
}

// Same fixture/options as runToyExploration (tau=10, maxCurves=4,
// branchPoints=2, length=0.4 -- the exact configuration the black-box half of
// localized_crossing_lands_on_the_analytic_fork
// uses, and which MEASUREMENT shows brackets the inertia flip
// deterministically on lambda in [0.8,1.2], one failed probe landing at
// exactly lambda=1), but additionally exposes BisecMax and LocalizeRetries so
// this test can force the FIRST localization attempt to fail and control
// whether the retry runs -- through the real traceSweep() path, no shim.
gsALMLandscape<real_t> runToyExplorationLocalizeRetries(index_t bisecMax,
                                                         index_t localizeRetries,
                                                         bool verbose)
{
    AlmProblem prob = pitchforkProblem();

    gsALMLoadControl<real_t> solver(prob.Jacobian, prob.ALResidual, prob.Force);
    solver.options().setString("Solver","SimplicialLDLT");
    solver.options().setInt   ("BifurcationMethod",0);
    solver.options().setReal  ("Length",0.4);
    solver.options().setReal  ("Perturbation",10);
    solver.options().setReal  ("SingularPointComputeTolE",1e-8);
    solver.options().setReal  ("SingularPointComputeTolB",1e-6);
    solver.options().setReal  ("SingularPointTestTol",1e-6);
    solver.options().setReal  ("Tol",1e-10);
    solver.options().setInt   ("MaxIter",50);
    solver.options().setSwitch("Verbose",false);
    solver.applyOptions();
    solver.initialize();

    gsALMExplorationAdapter<real_t> access(&solver);
    gsALMExploration<real_t> expl(&access);
    expl.options().setInt   ("MaxCurves",4);
    expl.options().setInt   ("MaxPointsPerCurve",40);
    expl.options().setReal  ("Length",0.4);
    expl.options().setReal  ("SwitchLength",0.4);
    expl.options().setInt   ("BranchPoints",2);
    expl.options().setReal  ("DedupTol",1e-4);
    expl.options().setInt   ("StartSteps",3);
    expl.options().setInt   ("BisecMax",bisecMax);
    expl.options().setInt   ("LocalizeRetries",localizeRetries);
    expl.options().setSwitch("Verbose",verbose);

    gsVector<real_t> U0 = gsVector<real_t>::Zero(2);
    expl.solve(U0, 0.0);

    return expl.landscape();
}

// ===========================================================================
// LocalizeRetries: a FAILED localization must not lose the branch
// permanently. Black-box, driven through gsALMExploration::solve() (no
// ExplorationLocalizeProbe shim: reaching _localizeCrossing() directly
// exercises none of the retry loop in traceSweep(), so it would pass with or
// without the retry). BisecMax=1 forces the SAME first-attempt failure that
// localized_crossing_lands_on_the_analytic_fork
// measures at its own default BisecMax (one probe at the exactly-singular
// midpoint lambda=1, refined stays false); LocalizeRetries then decides
// whether that failure is permanent.
// ===========================================================================
TEST(localization_failure_is_recovered_by_the_retry)
{
    // Arm A -- LocalizeRetries=0 (retry disabled).
    // The crossing on curve 0 is left unresolved and no branch is followed
    // from it: this is the "branch lost" observation.
    const gsALMLandscape<real_t> lsA =
        runToyExplorationLocalizeRetries(/*bisecMax*/1, /*localizeRetries*/0, /*verbose*/true);
    const std::vector<index_t> bifsA = lsA.bifurcationIndices(0);
    CHECK(!bifsA.empty());
    if (!bifsA.empty())
    {
        // bifurcationIndices(0) mixes certified and unresolved points; on this
        // fixture the pitchfork inertia flips exactly once (K=diag(1,1-lambda)
        // never re-crosses), so the front entry is unambiguously this crossing.
        const gsALMLandscape<real_t>::Point & bpA = lsA.curve(0).points[bifsA.front()];
        gsInfo<<"  LocalizeRetries=0: unresolved="<<bpA.unresolved
              <<"  equilibrium="<<bpA.equilibrium
              <<"  bracket=["<<bpA.bracketLo<<","<<bpA.bracketHi<<"]"
              <<"  probes="<<bpA.bracketProbes<<"\n";
        CHECK(bpA.unresolved);    // branch permanently lost
        CHECK(!bpA.equilibrium);
        CHECK(bpA.bracketProbes >= 0);        // the failed bracket WAS recorded
        CHECK_CLOSE(0.8, bpA.bracketLo, 1e-6);
        CHECK_CLOSE(1.2, bpA.bracketHi, 1e-6);
    }

    // Arm B -- LocalizeRetries=1 (the default). The identical first attempt
    // fails identically, but the retry (BisecMax doubled, BisecLengthFloor
    // halved, for that call only) recovers it: the "branch recovered"
    // observation, in the same test, discriminated on the SAME field
    // (unresolved) that arm A pins the other way.
    const gsALMLandscape<real_t> lsB =
        runToyExplorationLocalizeRetries(/*bisecMax*/1, /*localizeRetries*/1, /*verbose*/true);
    const std::vector<index_t> bifsB = lsB.bifurcationIndices(0);
    CHECK(!bifsB.empty());
    if (!bifsB.empty())
    {
        const gsALMLandscape<real_t>::Point & bpB = lsB.curve(0).points[bifsB.front()];
        gsInfo<<"  LocalizeRetries=1: unresolved="<<bpB.unresolved
              <<"  L="<<bpB.L<<"\n";
        CHECK(!bpB.unresolved);   // recovered: not marked unresolved
    }

    // Supporting assertion, not over-pinned to an exact curve count: recovering
    // the branch lets BranchPoints=2 emanate a child curve that arm A, with the
    // crossing left unresolved, never gets to try.
    CHECK(lsB.nCurves() > lsA.nCurves());
}

// Same fixture/options as runToyExplorationLocalizeRetries, additionally
// pinning BisecLengthFloor so every _localizeCrossing attempt (first call and
// every retry) can be made to fail regardless of BisecMax: with BisecMax=10
// (the option default) never the binding exit, the probe spend at each
// attempt is attributable to the floor escalation alone, which is what lets
// LocalizeRetries>=2 be discriminated from 0 and 1 by probesTotal.
gsALMLandscape<real_t> runToyExplorationLocalizeFloor(index_t bisecMax,
                                                       index_t localizeRetries,
                                                       real_t floorFrac,
                                                       bool verbose)
{
    AlmProblem prob = pitchforkProblem();

    gsALMLoadControl<real_t> solver(prob.Jacobian, prob.ALResidual, prob.Force);
    solver.options().setString("Solver","SimplicialLDLT");
    solver.options().setInt   ("BifurcationMethod",0);
    solver.options().setReal  ("Length",0.4);
    solver.options().setReal  ("Perturbation",10);
    solver.options().setReal  ("SingularPointComputeTolE",1e-8);
    solver.options().setReal  ("SingularPointComputeTolB",1e-6);
    solver.options().setReal  ("SingularPointTestTol",1e-6);
    solver.options().setReal  ("Tol",1e-10);
    solver.options().setInt   ("MaxIter",50);
    solver.options().setSwitch("Verbose",false);
    solver.applyOptions();
    solver.initialize();

    gsALMExplorationAdapter<real_t> access(&solver);
    gsALMExploration<real_t> expl(&access);
    expl.options().setInt   ("MaxCurves",4);
    expl.options().setInt   ("MaxPointsPerCurve",40);
    expl.options().setReal  ("Length",0.4);
    expl.options().setReal  ("SwitchLength",0.4);
    expl.options().setInt   ("BranchPoints",2);
    expl.options().setReal  ("DedupTol",1e-4);
    expl.options().setInt   ("StartSteps",3);
    expl.options().setInt   ("BisecMax",bisecMax);
    expl.options().setInt   ("LocalizeRetries",localizeRetries);
    expl.options().setReal  ("BisecLengthFloor", floorFrac);
    expl.options().setSwitch("Verbose",verbose);

    gsVector<real_t> U0 = gsVector<real_t>::Zero(2);
    expl.solve(U0, 0.0);

    return expl.landscape();
}

// ===========================================================================
// LocalizeRetries: the SECOND retry must be observable at runtime.
// The escalation compounds across attempts (attempt N runs at the running
// pair doubled/halved once per attempt, from a base read once before the
// loop), so retry 2 runs at a floor halved twice. A flat per-attempt reset
// would halve only once, making retries 1 and 2 indistinguishable -- which
// is why this test is the only one that can see the second retry.
// localization_failure_is_recovered_by_the_retry
// only exercises LocalizeRetries 0 and 1, for which compounding vs. a
// flat per-attempt reset are provably identical (a single halving either
// way). Here BisecLengthFloor is tuned so EVERY attempt fails to localize
// (the fixture never recovers the branch), which keeps bracketProbes -- the
// only field markUnresolvedSingular() writes -- as the discriminator: retry
// 2's floor only drops enough to buy a second (still non-converging-to-
// refined) probe once the halving compounds, so probesTotal at
// LocalizeRetries=2 exceeds LocalizeRetries=0/1 when the escalation
// compounds and equals them when it does not.
// ===========================================================================
TEST(second_localization_retry_buys_a_measurably_different_probe_budget)
{
    // BisecLengthFloor as a FRACTION of |dLb0|=0.4 (the fixture's arc-length
    // increment; see _localizeCrossing's floor = BisecLengthFloor*|dLb0|):
    // F0=3.0 is chosen from the measured r = (first attempt's printed
    // "bracket width") / 0.4 -- r=1 here, since the first probe always lands
    // at the exactly-singular midpoint lambda=1 and no halving precedes that
    // step -- so that F0 in [2r,4r) puts only the twice-compounded floor
    // (F0/4) inside the 1-probe band, while the once-halved floor (F0/2,
    // which retries 1 and 2 would share if the escalation did not compound)
    // stays in the 0-probe band. A floor fraction above 1 (i.e. above the
    // base arc length) is a legal option value: BisecLengthFloor is read,
    // never validated or clamped.
    const real_t floorFrac = 3.0;

    const gsALMLandscape<real_t> ls0 =
        runToyExplorationLocalizeFloor(/*bisecMax*/10, /*localizeRetries*/0, floorFrac, /*verbose*/true);
    const gsALMLandscape<real_t> ls1 =
        runToyExplorationLocalizeFloor(/*bisecMax*/10, /*localizeRetries*/1, floorFrac, /*verbose*/true);
    const gsALMLandscape<real_t> ls2 =
        runToyExplorationLocalizeFloor(/*bisecMax*/10, /*localizeRetries*/2, floorFrac, /*verbose*/true);

    const std::vector<index_t> bifs0 = ls0.bifurcationIndices(0);
    const std::vector<index_t> bifs1 = ls1.bifurcationIndices(0);
    const std::vector<index_t> bifs2 = ls2.bifurcationIndices(0);
    CHECK(!bifs0.empty());
    CHECK(!bifs1.empty());
    CHECK(!bifs2.empty());
    if (bifs0.empty() || bifs1.empty() || bifs2.empty())
        return;

    const gsALMLandscape<real_t>::Point & bp0 = ls0.curve(0).points[bifs0.front()];
    const gsALMLandscape<real_t>::Point & bp1 = ls1.curve(0).points[bifs1.front()];
    const gsALMLandscape<real_t>::Point & bp2 = ls2.curve(0).points[bifs2.front()];

    // Preconditions, checked on EVERY arm before the discriminator: without
    // these, a mistuned floor that lets localization SUCCEED would also make
    // the discriminator below RED, but by the opposite (and indistinguishable) failure
    // mode -- bracketProbes reverting to the -1 "not recorded" sentinel
    // rather than the compounding regressing.
    CHECK(bp0.unresolved);
    CHECK(bp1.unresolved);
    CHECK(bp2.unresolved);
    CHECK(bp0.bracketProbes >= 0);
    CHECK(bp1.bracketProbes >= 0);
    CHECK(bp2.bracketProbes >= 0);
    CHECK_CLOSE(0.8, bp0.bracketLo, 1e-6);
    CHECK_CLOSE(1.2, bp0.bracketHi, 1e-6);
    CHECK_CLOSE(0.8, bp1.bracketLo, 1e-6);
    CHECK_CLOSE(1.2, bp1.bracketHi, 1e-6);
    CHECK_CLOSE(0.8, bp2.bracketLo, 1e-6);
    CHECK_CLOSE(1.2, bp2.bracketHi, 1e-6);

    gsInfo<<"  BisecLengthFloor="<<floorFrac<<" probes(retries=0,1,2) = "
          <<bp0.bracketProbes<<", "<<bp1.bracketProbes<<", "<<bp2.bracketProbes<<"\n";

    // One retry buys nothing at this floor -- the "0 and 1
    // unchanged" half of the claim, identical whether or not the escalation
    // compounds.
    CHECK_EQUAL(bp0.bracketProbes, bp1.bracketProbes);
    // The discriminator this test exists for: the SECOND retry must
    // spend strictly more probes than the first; it does so only if the
    // halving compounds. A flat per-attempt reset (a single 2x/0.5x step
    // applied to the caller's values on every attempt, instead of to the
    // running pair) turns this CHECK RED.
    CHECK(bp2.bracketProbes > bp1.bracketProbes);
}

// ===========================================================================
// A flip suppressed by the branch-curve guard on a BRANCH
// curve is DEFERRED, not absorbed: it fires at the first unsuppressed step.
// ===========================================================================
// Fixture PF (subcritical pitchfork with a fold on the emanating branch): the
// emanating branch is born UNSTABLE (negatives=1 for t<1/2) and RE-STABILISES
// at a fold (negatives=0 for t>1/2). The child curve's accepted point 1 only
// initialises negPrevAccepted; accepted point 2 is the only step at which the
// flip can be suppressed (stepsTaken<=2 on a branch curve); a PERSISTING
// change must then fire at accepted point 3; if it were absorbed instead, the
// fold on the emanating branch would never be marked.
struct RiksSubPitchforkFixture
{
    AlmProblem               prob;
    gsALMRiks<real_t>        solver;
    gsALMExplorationAdapter<real_t> access;
    gsALMExploration<real_t> expl;

    RiksSubPitchforkFixture(real_t switchLength, real_t branchEscape)
    :
    prob(subPitchforkProblem()),
    solver(prob.Jacobian, prob.ALResidual, prob.Force),
    access(&solver),
    expl(&access)
    {
        solver.options().setString("Solver","SimplicialLDLT");
        solver.options().setInt   ("BifurcationMethod",0);
        solver.options().setReal  ("Length",0.05);
        solver.options().setReal  ("SingularPointComputeTolE",1e-8);
        solver.options().setReal  ("SingularPointComputeTolB",1e-6);
        solver.options().setReal  ("SingularPointTestTol",1e-6);
        solver.options().setReal  ("Tol",1e-10);
        solver.options().setInt   ("MaxIter",50);
        solver.options().setSwitch("Verbose",false);
        solver.applyOptions();
        solver.initialize();

        expl.options().setInt   ("MaxCurves",4);
        expl.options().setInt   ("MaxPointsPerCurve",60);
        expl.options().setReal  ("Length",0.05);
        expl.options().setReal  ("SwitchLength",switchLength);
        expl.options().setInt   ("BranchPoints",2);
        expl.options().setReal  ("DedupTol",1e-4);
        expl.options().setInt   ("StartSteps",3);
        expl.options().setSwitch("Verbose",false);
        // BranchEscape: the TANGENT-path Euler-predictor escape
        // magnitude, DECOUPLED from the solver's "Perturbation" (which only
        // governs the FALLBACK-NUDGE path -- see gsALMExploration.h's
        // defaultOptions doc). Set directly here rather than via Perturbation.
        expl.options().setReal  ("BranchEscape",branchEscape);
    }
};

/// Scans curve \a cv for a 3-POINT LEG, walking the index in ONE direction
/// (+1 or -1), whose stability sequence is [-1,+1,+1] AND whose |U[1]| is
/// STRICTLY INCREASING along that direction. The strictly-increasing |U[1]|
/// requirement is what makes this a genuine SWEEP-ORDER leg (one sweep's own
/// trace order is a contiguous, |U[1]|-monotonic index run -- see the
/// "STORAGE ORDER OF A BOTH-DIRECTIONS CURVE" note on gsALMExploration.h,
/// which reverses sweep 1's block so the merged array reads far-end -> start
/// -> far-end and the START STATE sits in the MIDDLE, NOT at index 0), rather
/// than an accidental index coincidence spanning the two merged sweeps.
/// Returns the (start,dir) pair of the FIRST match found, or (-1,0) if none.
std::pair<index_t,index_t> findDeferredFlipLeg(const gsALMLandscape<real_t>::Curve & cv)
{
    const index_t n = static_cast<index_t>(cv.points.size());
    for (index_t dir = -1; dir <= 1; dir += 2)
        for (index_t i0 = 0; i0 != n; ++i0)
        {
            const index_t i1 = i0 + dir, i2 = i0 + 2*dir;
            if (i1 < 0 || i1 >= n || i2 < 0 || i2 >= n) continue;
            if (cv.points[i0].stability != -1) continue;
            if (cv.points[i1].stability != +1) continue;
            if (cv.points[i2].stability != +1) continue;
            if (!(math::abs(cv.points[i1].U[1]) > math::abs(cv.points[i0].U[1]))) continue;
            if (!(math::abs(cv.points[i2].U[1]) > math::abs(cv.points[i1].U[1]))) continue;
            return std::make_pair(i0,dir);
        }
    return std::make_pair((index_t)-1,(index_t)0);
}

TEST(deferred_inertia_flip_fires_at_step_three)
{
    // The deferred path needs the fold crossed at ACCEPTED POINT 2 of a branch
    // SWEEP (stepsTaken<=2 is exactly where the branch-curve guard suppresses
    // detection), so SwitchLength must be close to HALF the fork->fold branch
    // arc length (~0.76, see the fixture header): ~0.38.
    //
    // The TANGENT-path escape used here is governed by the explorer's own
    // "BranchEscape" option (decoupled per gsALMExploration.h's defaultOptions
    // doc), not by the solver's "Perturbation", which only governs the
    // FALLBACK-NUDGE path. cv.points[0..2] cannot be read by raw index on a
    // both-directions curve -- points[0] is a FAR END, not a sweep's first
    // accepted point -- so the detection code locates the pattern leg-relatively
    // via findDeferredFlipLeg (see its doc). The grid below sweeps
    // (BranchEscape, SwitchLength) bounded 3x3.
    const real_t escapeCandidates[] = {0.03, 0.05, 0.08};
    const real_t lengthCandidates[] = {0.30, 0.38, 0.45};

    bool       found = false;
    index_t    foundChild = -1;
    index_t    foundStart = -1, foundDir = 0;
    gsALMLandscape<real_t> * foundLs = nullptr;
    real_t     usedEscape = 0.0, usedLength = 0.0;

    for (index_t e = 0; e != 3 && !found; ++e)
    for (index_t l = 0; l != 3 && !found; ++l)
    {
        RiksSubPitchforkFixture fix(lengthCandidates[l], escapeCandidates[e]);
        gsVector<real_t> U0 = gsVector<real_t>::Zero(2);
        fix.expl.solve(U0, 0.0);
        const gsALMLandscape<real_t> & ls = fix.expl.landscape();

        gsInfo<<"  BranchEscape="<<escapeCandidates[e]
              <<"  SwitchLength="<<lengthCandidates[l]<<": "<<ls.nCurves()<<" curve(s)\n";
        for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
        {
            const gsALMLandscape<real_t>::Curve & cv = ls.curve(c);
            if (cv.parentCurve != 0) continue;   // only curves emanating from the fork
            gsInfo<<"    curve "<<c<<" (parentCurve="<<cv.parentCurve<<", "
                  <<cv.points.size()<<" points):\n";
            for (size_t p = 0; p != cv.points.size(); ++p)
                gsInfo<<"      p"<<p<<"  L="<<cv.points[p].L
                      <<"  U0="<<cv.points[p].U[0]<<"  U1="<<cv.points[p].U[1]
                      <<"  stability="<<cv.points[p].stability
                      <<(cv.points[p].isBifurcation?"  <BIF>":"")<<"\n";

            const std::pair<index_t,index_t> leg = findDeferredFlipLeg(cv);
            if (!found && leg.first != -1)
            {
                found      = true;
                foundChild = c;
                foundStart = leg.first;
                foundDir   = leg.second;
                usedEscape = escapeCandidates[e];
                usedLength = lengthCandidates[l];
                foundLs    = new gsALMLandscape<real_t>(ls);
            }
        }
    }

    gsInfo<<"  arrangement [-1,+1,+1] found = "<<(found?"yes":"no")
          <<(found?("  at BranchEscape="+std::to_string(usedEscape)
                    +", SwitchLength="+std::to_string(usedLength)
                    +", child curve "+std::to_string(foundChild)):"")<<"\n";

    if (!found)
    {
        gsInfo<<"  BLOCKED: no (BranchEscape,SwitchLength) cell of the 3x3 grid "
                "produced a leg with the required [-1,+1,+1] stability arrangement -- "
                "see the per-cell dump above.\n";
        CHECK(found);   // fails loudly rather than passing vacuously
        return;
    }

    const gsALMLandscape<real_t>::Curve & cv = foundLs->curve(foundChild);
    CHECK(cv.parentCurve == 0);   // this really is a BRANCH curve

    const index_t i0 = foundStart, dir = foundDir;
    const index_t i1 = i0 + dir, i2 = i0 + 2*dir;

    // Precondition, asserted explicitly on the LEG (not on raw index 0..2 of the
    // merged curve, which is a FAR END -- see findDeferredFlipLeg): a future
    // change that moves the fold elsewhere must make this test fail loudly, not pass
    // vacuously.
    CHECK_EQUAL(-1, cv.points[i0].stability);
    CHECK_EQUAL(+1, cv.points[i1].stability);
    CHECK_EQUAL(+1, cv.points[i2].stability);

    // The pin: the deferred flip fires (this leg's accepted point 3, i.e. i2),
    // i.e. the fold on the emanating branch IS marked SOMEWHERE past i2 on this
    // leg. If traceSweep()'s step-fail retry block absorbed the flip,
    // this list would be empty.
    const std::vector<index_t> bifs = foundLs->bifurcationIndices(foundChild);
    CHECK(!bifs.empty());

    // The mark is the RIGHT point, not an accidental one: past the fold
    // (|u2| > 1/sqrt(2)), re-stabilised (stability==+1), and on THIS leg (index
    // reachable from i2 by continuing in the same direction `dir`).
    bool markOnLeg = false;
    for (size_t b = 0; b != bifs.size() && !markOnLeg; ++b)
    {
        const index_t bi = bifs[b];
        const bool sameSide = (dir > 0) ? (bi >= i2) : (bi <= i2);
        if (!sameSide) continue;
        const gsALMLandscape<real_t>::Point & pt = cv.points[bi];
        gsInfo<<"  marked point (index "<<bi<<"): L="<<pt.L<<"  U=("<<pt.U[0]<<","<<pt.U[1]
              <<")  stability="<<pt.stability<<"\n";
        if (math::abs(pt.U[1]) > 0.70710678 && pt.stability == +1)
            markOnLeg = true;
    }
    CHECK(markOnLeg);

    delete foundLs;
}

// ===========================================================================
// StepGrowth: off reproduces the default step sequence exactly;
// on, a halved step recovers by doubling and never exceeds the ceiling, on
// BOTH a forward and a BACKWARD sweep (dLb < 0 there -- the trap: a clamp
// written without math::abs passes forward and fails backward).
// ===========================================================================

/// Combines FlakyLoadControl's sweep-counting fault injection (one FORCED
/// SolverError at the FIRST step() attempt of EVERY sweep, both forward and
/// backward -- see FlakyLoadControl above for the setPrevious()-per-sweep
/// idiom) with a getLength() LOG taken on every step() call, so the test can inspect
/// the StepGrowth arc-length trajectory the explorer itself drove. traceSweep()
/// is not virtual and cannot be probed directly; this is the same technique
/// other tests use to observe it indirectly through the solver.
class GrowthLoggingLoadControl : public gsALMLoadControl<real_t>
{
    typedef gsALMLoadControl<real_t> Base;
public:
    GrowthLoggingLoadControl(ALMJacobian_t & Jacobian, ALMResidual_t & ALResidual,
                             gsVector<real_t> & Force)
    : Base(Jacobian,ALResidual,Force), m_stepsThisSweep(0) {}

    void setPrevious(const gsVector<real_t> & Uprev, const real_t & Lprev)
    {
        m_stepsThisSweep = 0;
        Base::setPrevious(Uprev,Lprev);
    }

    gsStatus step()
    {
        m_lengths.push_back(this->getLength());
        const bool injectHere = (m_stepsThisSweep == 0);
        ++m_stepsThisSweep;
        if (injectHere)
            return gsStatus::SolverError;   // m_U/m_L deliberately untouched
        return Base::step();
    }

    const std::vector<real_t> & lengths() const { return m_lengths; }

private:
    index_t              m_stepsThisSweep;
    std::vector<real_t>  m_lengths;
};

TEST(step_growth_clamps_and_respects_sweep_direction)
{
    // --- (1) StepGrowth=false (default) reproduces the default step sequence -
    // exactly: the default (untouched option) and an explicit false must give
    // BIT-IDENTICAL landscapes on the same fixture.
    {
        const gsALMLandscape<real_t> lsDefault =
            runToyExploration(/*tau*/10, /*maxCurves*/4, /*branchPoints*/2,
                              /*length*/0.05, /*verbose*/false);

        AlmProblem prob = pitchforkProblem();
        gsALMLoadControl<real_t> solver(prob.Jacobian, prob.ALResidual, prob.Force);
        solver.options().setString("Solver","SimplicialLDLT");
        solver.options().setInt   ("BifurcationMethod",0);
        solver.options().setReal  ("Length",0.05);
        solver.options().setReal  ("Perturbation",10);
        solver.options().setReal  ("SingularPointComputeTolE",1e-8);
        solver.options().setReal  ("SingularPointComputeTolB",1e-6);
        solver.options().setReal  ("SingularPointTestTol",1e-6);
        solver.options().setReal  ("Tol",1e-10);
        solver.options().setInt   ("MaxIter",50);
        solver.options().setSwitch("Verbose",false);
        solver.applyOptions();
        solver.initialize();

        gsALMExplorationAdapter<real_t> access(&solver);
        gsALMExploration<real_t> expl(&access);
        expl.options().setInt   ("MaxCurves",4);
        expl.options().setInt   ("MaxPointsPerCurve",40);
        expl.options().setReal  ("Length",0.05);
        expl.options().setReal  ("SwitchLength",0.05);
        expl.options().setInt   ("BranchPoints",2);
        expl.options().setReal  ("DedupTol",1e-4);
        expl.options().setInt   ("StartSteps",3);
        expl.options().setSwitch("Verbose",false);
        expl.options().setSwitch("StepGrowth",false);   // explicit: must be a no-op vs default

        gsVector<real_t> U0 = gsVector<real_t>::Zero(2);
        expl.solve(U0, 0.0);
        const gsALMLandscape<real_t> & lsExplicit = expl.landscape();

        CHECK_EQUAL(lsDefault.nCurves(), lsExplicit.nCurves());
        CHECK_EQUAL(lsDefault.nPoints(), lsExplicit.nPoints());
        for (index_t c = 0; c != static_cast<index_t>(lsDefault.nCurves()); ++c)
        {
            const gsALMLandscape<real_t>::Curve & a = lsDefault.curve(c);
            const gsALMLandscape<real_t>::Curve & b = lsExplicit.curve(c);
            CHECK_EQUAL(a.points.size(), b.points.size());
            for (size_t p = 0; p != a.points.size() && p != b.points.size(); ++p)
            {
                CHECK_EQUAL(0.0, math::abs(a.points[p].L - b.points[p].L));
                CHECK((a.points[p].U - b.points[p].U).norm() == 0.0);
            }
        }
        gsInfo<<"  StepGrowth default vs explicit false: "<<lsDefault.nCurves()
              <<" curves, "<<lsDefault.nPoints()<<" points, bit-identical\n";
    }

    // --- (2) StepGrowth=true: recovers by doubling, never exceeds the ceiling,
    // on a forward AND a backward sweep --------------------------------------
    {
        AlmProblem prob = pitchforkProblem();
        GrowthLoggingLoadControl solver(prob.Jacobian, prob.ALResidual, prob.Force);
        solver.options().setString("Solver","SimplicialLDLT");
        solver.options().setInt   ("BifurcationMethod",0);
        solver.options().setReal  ("Length",0.05);
        solver.options().setReal  ("Tol",1e-10);
        solver.options().setInt   ("MaxIter",50);
        solver.options().setSwitch("Verbose",false);
        solver.applyOptions();
        solver.initialize();

        gsALMExplorationAdapter<real_t> access(&solver);
        gsALMExploration<real_t> expl(&access);
        expl.options().setInt   ("MaxCurves",1);
        expl.options().setInt   ("MaxPointsPerCurve",8);
        expl.options().setReal  ("Length",0.05);
        expl.options().setInt   ("BranchPoints",0);   // no branch jobs: one curve, two sweeps
        expl.options().setSwitch("Verbose",false);
        expl.options().setSwitch("StepGrowth",true);
        expl.options().setInt   ("StepGrowthIter",50);   // generous: every accepted step qualifies

        // Mid-branch, non-rest equilibrium: both directions are swept into one curve.
        gsVector<real_t> U0(2); U0 << 0.5, 0.0;
        expl.solve(U0, 0.5);

        const std::vector<real_t> & L = solver.lengths();
        gsInfo<<"  StepGrowth=true length log ("<<L.size()<<" step() calls):";
        for (size_t i = 0; i != L.size(); ++i) gsInfo<<" "<<L[i];
        gsInfo<<"\n";

        CHECK(!L.empty());
        const real_t baseLen = 0.05;
        bool haveNegative = false, haveGrowthForward = false, haveGrowthBackward = false;
        for (size_t i = 0; i != L.size(); ++i)
        {
            // THE TRAP: the ceiling clamp must hold on EITHER sign of dLb. A clamp
            // written without math::abs (e.g. `if (dLb > dLb0) dLb = dLb0;`) never
            // fires for a growing NEGATIVE dLb, so this assertion is what a
            // forward-only test cannot fail on.
            CHECK(math::abs(L[i]) <= baseLen + 1e-12);
            if (L[i] < 0.0) haveNegative = true;
        }
        for (size_t i = 1; i != L.size(); ++i)
        {
            const bool sameSign = (L[i] > 0.0) == (L[i-1] > 0.0);
            const bool grew      = math::abs(L[i]) > math::abs(L[i-1]) + 1e-14;
            if (sameSign && grew)
            {
                if (L[i] > 0.0) haveGrowthForward  = true;
                else            haveGrowthBackward = true;
            }
        }
        gsInfo<<"  haveNegative="<<haveNegative<<"  haveGrowthForward="<<haveGrowthForward
              <<"  haveGrowthBackward="<<haveGrowthBackward<<"\n";
        CHECK(haveNegative);          // the backward sweep really ran (dLb < 0 reachable)
        CHECK(haveGrowthForward);     // recovery-by-doubling on the forward sweep
        CHECK(haveGrowthBackward);    // recovery-by-doubling on the backward sweep -- the TRAP
    }
}

// ===========================================================================
// The HDF5 round trip must be able to FAIL on the fields that matter: `negatives`
// must vary (>= 2 distinct recorded values, as also asserted by hdf5_roundtrip /
// hdf5_roundtrip_no_geometry above), and `unresolved` must be exercised by at least one
// TRUE point: comparing a constant column or an always-false column passes even when the
// column is dropped.
// ===========================================================================
#ifdef gsHDF5_ENABLED
TEST(hdf5_roundtrip_negatives_varies_and_unresolved_point_survives)
{
    // Hand-built landscape (gsALMLandscape's public API: addCurve/addPoint/
    // markBifurcation/markUnresolvedSingular): the HDF5 round trip is a
    // property of the CONTAINER, not of the explorer, so no exploration run is
    // needed to exercise it.
    gsALMLandscape<real_t> ls;
    const index_t c0 = ls.addCurve();
    gsVector<real_t> U(2);
    U << 0.0, 0.0; ls.addPoint(c0, U, 0.0, +1, nullptr, false, true, /*negatives*/0);
    U << 0.5, 0.0; ls.addPoint(c0, U, 0.5, +1, nullptr, false, true, /*negatives*/0);
    U << 1.0, 0.0; ls.addPoint(c0, U, 1.0, -1, nullptr, false, true, /*negatives*/1);
    ls.markBifurcation(c0);                                    // a CERTIFIED singular point
    U << 1.2, 0.0; ls.addPoint(c0, U, 1.2, -1, nullptr, false, true, /*negatives*/1);
    // An UNRESOLVED singular point: no refined (U*,L*) exists, only the traced
    // post-crossing point -- see gsALMLandscape.h Point::unresolved.
    U << 1.4, 0.0; ls.addPoint(c0, U, 1.4, -1, nullptr, false, true, /*negatives*/1);
    ls.markUnresolvedSingular(c0);

    // Non-vacuity oracle, BEFORE the round trip: at least two DISTINCT recorded
    // negatives values, and at least one unresolved point.
    index_t nUnresolved = 0;
    std::set<index_t> distinctNeg;
    for (size_t p = 0; p != ls.curve(c0).points.size(); ++p)
    {
        const gsALMLandscape<real_t>::Point & pt = ls.curve(c0).points[p];
        if (pt.negatives >= 0) distinctNeg.insert(pt.negatives);
        if (pt.unresolved) ++nUnresolved;
    }
    CHECK(distinctNeg.size() >= 2);
    CHECK(nUnresolved >= 1);

    const std::string f = "gsALMExploration_test_t9_roundtrip.h5";
    ls.saveHDF5(f);
    gsALMLandscape<real_t> ls2;
    ls2.loadHDF5(f);

    CHECK_EQUAL(ls.nCurves(), ls2.nCurves());
    CHECK_EQUAL(ls.nPoints(), ls2.nPoints());

    index_t nUnresolved2 = 0;
    std::set<index_t> distinctNeg2;
    for (size_t p = 0; p != ls2.curve(0).points.size(); ++p)
    {
        const gsALMLandscape<real_t>::Point & pa = ls.curve(0).points[p];
        const gsALMLandscape<real_t>::Point & pb = ls2.curve(0).points[p];
        CHECK_EQUAL(pa.negatives,     pb.negatives);
        CHECK_EQUAL(pa.isBifurcation, pb.isBifurcation);
        CHECK_EQUAL(pa.unresolved,    pb.unresolved);
        CHECK_EQUAL(pa.equilibrium,   pb.equilibrium);
        if (pb.negatives >= 0) distinctNeg2.insert(pb.negatives);
        if (pb.unresolved) ++nUnresolved2;
    }
    // The discrimination guards themselves survive the round trip: a broken
    // serializer that dropped the `negatives`/`unresolved` columns entirely
    // (defaulting both sides to 0/false) would still pass a bare CHECK_EQUAL
    // (0==0, false==false) but would fail THESE non-vacuity counts.
    CHECK(distinctNeg2.size() >= 2);
    CHECK(nUnresolved2 >= 1);

    gsInfo<<"  hand-built landscape round trip: distinct negatives = "
          <<distinctNeg2.size()<<"  unresolved points = "<<nUnresolved2<<"\n";

    std::remove(f.c_str());
}
#endif // gsHDF5_ENABLED

// ===========================================================================
// The termination reason `_localizeCrossing` stops on
// is not exposed by its API, so this test moves each
// stop condition in turn and shows `bracket` follows it. Two arms; each sets
// BOTH BisecMax and BisecLengthFloor explicitly so neither inherits a value
// left behind by the other.
//
// KNOWN LIMITATION: the string "BisecLengthFloor" is reachable
// from two sites in _localizeCrossing -- the loop-head test (bracket at/below
// the floor, bracket <= floor) and the probe-retreat collapse (slo/shi never
// moved). Bracket-based inference cannot separate those two internally. It CAN
// separate "stopped on BisecMax with every remaining probe converged" (Arm A/C)
// from "stopped early on the length floor" (Arm B), which is what this test
// pins.
// ===========================================================================
TEST(localize_crossing_bracket_termination_reason_is_pinned)
{
    // Fixture P, gsALMLoadControl, same geometry as
    // localized_crossing_lands_on_the_analytic_fork above: Uold=(0.8,0),
    // Lold=0.8, Ucur=(1.2,0), Lcur=1.2, crossing at lambda*=1, dLb=dLb0=0.4.
    // UnitTest++ expands each TEST(...) into its own class, so nothing declared
    // in the sibling TEST above is visible here -- every local is redeclared.
    AlmProblem prob = pitchforkProblem();

    const gsVector<real_t> Uold0 = (gsVector<real_t>(2) << 0.8, 0.0).finished();
    const gsVector<real_t> Ucur0 = (gsVector<real_t>(2) << 1.2, 0.0).finished();
    const real_t Lold0 = 0.8, Lcur0 = 1.2;
    const real_t dLb = 0.4, dLb0 = 0.4;
    const index_t negOld = 0, negCur = 1;

    // Arm A's cap, recomputed locally: BisecMax=10 (the default, set explicitly in
    // Arm B). NOT the naive |dLb|/2^10: the first probe lands exactly at the
    // singular midpoint lambda=1 and fails, narrowing the effective interval from
    // 0.4 to 0.3 before the remaining probes cleanly halve it (see the derivation
    // in localized_crossing_lands_on_the_analytic_fork above) -- bracket =
    // 3*|dLb|/2^BisecMax, MEASURED and re-verified locally below via Arm A's own
    // reuse in Arm C's BisecMax=3 case.
    const real_t capBracketRef = 3.0 * math::abs(dLb) / math::pow(2.0,10.0);   // = 3*0.4/1024 = 0.001171875

    // --- Arm B: the length floor stops it, EARLIER than BisecMax would. -----------
    // With the effective post-first-failure interval 0.3 (see above), the halving
    // ladder is 0.3, 0.15, 0.075, 0.0375, 0.01875, 0.009375, ... .
    // BisecLengthFloor = 0.03515625 => floorB = 0.03515625*0.4 = 0.0140625, chosen
    // to sit strictly BETWEEN two levels of THAT ladder: 0.01875 > floorB >
    // 0.009375 (deliberately off-dyadic so a few ULPs of drift cannot flip the
    // stop by one level). _localizeCrossing()'s loop-head floor test
    // (`if (math::abs(shi - slo) <= floor) { reason = "BisecLengthFloor"; break; }`) first
    // fires after 7 probe attempts (1 failed + 6 converged), MEASURED via a
    // Verbose=true run:
    // "7 probe(s), stopped on BisecLengthFloor, bracket width = 0.009375".
    {
        gsALMLoadControl<real_t> solverB(prob.Jacobian, prob.ALResidual, prob.Force);
        solverB.options().setString("Solver","SimplicialLDLT");
        solverB.options().setInt   ("BifurcationMethod",0);
        solverB.options().setReal  ("Length",0.4);
        solverB.options().setReal  ("SingularPointComputeTolE",1e-8);
        solverB.options().setReal  ("SingularPointComputeTolB",1e-6);
        solverB.options().setReal  ("SingularPointTestTol",1e-6);
        solverB.options().setReal  ("Tol",1e-10);
        solverB.options().setInt   ("MaxIter",50);
        solverB.options().setSwitch("Verbose",false);
        solverB.applyOptions();
        solverB.initialize();

        gsALMExplorationAdapter<real_t> accessB(&solverB);
        ExplorationLocalizeProbe explB(&accessB);
        explB.options().setReal("Length",0.4);
        explB.options().setInt ("BisecMax",10);              // explicit, not inherited
        explB.options().setReal("BisecLengthFloor",0.03515625); // explicit, not inherited

        // Seeding, repeated verbatim before every call.
        solverB.setSolution(Uold0,Lold0);
        solverB.setPrevious(Uold0,Lold0);
        solverB.setIndicator(0);
        solverB.setLength(dLb);

        gsVector<real_t> UlocB; real_t LlocB = 0.0, bracketB = 0.0;
        const bool localizedB = explB.localizeCrossing(Uold0,Lold0,negOld, Ucur0,Lcur0,negCur,
                                                        dLb,dLb0, /*cid*/1, UlocB,LlocB,bracketB);
        const real_t floorB = explB.options().getReal("BisecLengthFloor") * math::abs(dLb0);
        gsInfo<<"  localized="<<localizedB<<"  LlocB="<<LlocB
              <<"  bracketB="<<bracketB<<"  floorB="<<floorB<<"\n";

        CHECK(localizedB);
        CHECK_CLOSE(0.3/32.0, bracketB, 1e-9*(0.3/32.0));      // = 0.009375 (0.3, 5 clean halvings)
        CHECK(bracketB <= floorB);                             // definitional for the BisecLengthFloor exit
        // The discriminator: Arm B stopped on a DIFFERENT reason than Arm A.
        // Measured ratio bracketB/capBracketRef = 0.009375/0.001171875 = 8, so the
        // threshold 2.0 leaves 4x headroom; the point is "a different stop reason",
        // not a calibrated number.
        CHECK(bracketB > 2.0*capBracketRef);
        // Consistency (s == dLambda here, so the true crossing lies inside the
        // bracket the low endpoint sits at).
        CHECK(math::abs(LlocB - 1.0) <= bracketB + 1e-8);
    }

    // --- Arm C: the probe cap moves WITH BisecMax. ---------------------------------
    // Restore BisecLengthFloor to its default (1e-6, floorC = 4e-7, far below any
    // reachable bracket here) and set BisecMax=3 => capBracketC = 3*|dLb|/2^3 =
    // 3*0.4/8 = 0.15 (the SAME 3x mechanism as Arm A/capBracketRef, just at a
    // different BisecMax -- MEASURED via a Verbose=true run: "3 probe(s),
    // stopped on BisecMax, bracket width = 0.15"). Arm C is NOT a duplicate of
    // Arm A: Arm A alone would still pass if BisecMax were hard-coded to 10 inside
    // the loop. Arm C is what shows the bound tracks the OPTION.
    {
        gsALMLoadControl<real_t> solverC(prob.Jacobian, prob.ALResidual, prob.Force);
        solverC.options().setString("Solver","SimplicialLDLT");
        solverC.options().setInt   ("BifurcationMethod",0);
        solverC.options().setReal  ("Length",0.4);
        solverC.options().setReal  ("SingularPointComputeTolE",1e-8);
        solverC.options().setReal  ("SingularPointComputeTolB",1e-6);
        solverC.options().setReal  ("SingularPointTestTol",1e-6);
        solverC.options().setReal  ("Tol",1e-10);
        solverC.options().setInt   ("MaxIter",50);
        solverC.options().setSwitch("Verbose",false);
        solverC.applyOptions();
        solverC.initialize();

        gsALMExplorationAdapter<real_t> accessC(&solverC);
        ExplorationLocalizeProbe explC(&accessC);
        explC.options().setReal("Length",0.4);
        explC.options().setReal("BisecLengthFloor",1e-6);   // explicit, not inherited
        explC.options().setInt ("BisecMax",3);               // explicit, not inherited

        // Seeding, repeated verbatim before every call.
        solverC.setSolution(Uold0,Lold0);
        solverC.setPrevious(Uold0,Lold0);
        solverC.setIndicator(0);
        solverC.setLength(dLb);

        gsVector<real_t> UlocC; real_t LlocC = 0.0, bracketC = 0.0;
        const bool localizedC = explC.localizeCrossing(Uold0,Lold0,negOld, Ucur0,Lcur0,negCur,
                                                        dLb,dLb0, /*cid*/2, UlocC,LlocC,bracketC);
        const real_t floorC = explC.options().getReal("BisecLengthFloor") * math::abs(dLb0);
        gsInfo<<"  localized="<<localizedC<<"  LlocC="<<LlocC
              <<"  bracketC="<<bracketC<<"  floorC="<<floorC<<"\n";

        CHECK(localizedC);
        CHECK_CLOSE(0.15, bracketC, 1e-9*0.15);
        CHECK(bracketC > floorC);
    }
}

// ---------------------------------------------------------------------------
// Coverage for the C_start dedup predicate (the
// "RetraceHits" two-clause rule -- gsALMExploration.hpp's C_start block,
// opened by `--- C_start dedup (simplified eq. 8.1)`).
//
// traceSweep's C_start block runs, for a branch curve, at EVERY accepted step
// with stepsTaken >= StartSteps.
// retraceDistance(Ucur,Lcur,cid,...) -- the MIN ratio over every OTHER curve's
// stored points, ratio = max(||dU||/max(1,||U_p||), |dL|/max(1,|L_p|)) -- is
// compared against retraceThreshold() = RetraceTol*sqrt(StartSteps*SwitchLength
// /Length), a value CALIBRATED at StartSteps arc-length units and held fixed
// for the rest of the sweep (it does not grow with stepsTaken). The DECISION
// is two clauses (RetraceHits):
//   clause A: stepsTaken == StartSteps, below threshold discards
//             unconditionally (RetraceHits <= 0 selects this clause ALONE:
//             clause B off).
//   clause B: RetraceHits (default 2) CONSECUTIVE below-threshold evaluations
//             past StartSteps discard the sweep (belowRun >= RetraceHits,
//             reset to 0 by any at-or-above-threshold evaluation, never reset
//             by the spawnedJobs guard). RetraceHits = 1 is the one-hit rule:
//             any single below-threshold evaluation discards.
// Clause A alone misses a child that escapes and later collapses; the one-hit
// rule discards a genuine branch after one transient dip; the default 2
// handles both. Each control/live pair below changes only this ONE option on
// the SAME fixture.
//
// Fixture P's constant SwitchLength == Length == 0.05 with StartSteps == 3
// gives effective threshold RetraceTol*sqrt(3) = 8e-2*sqrt(3) = 0.13856...
// (1.73x RetraceTol); both fixtures below use this configuration.
// ---------------------------------------------------------------------------

/// gsALMLoadControl that snaps the state onto fixture P's TRIVIAL branch
/// (lambda,0) -- an EXACT equilibrium of the fixture (R1 = lambda-0-lambda = 0,
/// R2 = 0-lambda*0+0 = 0) -- once a sweep has escaped past the fork on the
/// NEGATIVE mode. Models a branch child whose leg falls back onto branch A
/// AFTER having escaped: the geometry clause A alone misses (the merely transient dip of
/// TransientCrossLoadControl below is what the one-hit rule wrongly discards). Like
/// FlakyLoadControl it derives gsALMLoadControl<real_t> and overrides step(), which reaches
/// the explorer through the gsALMBase<real_t>* it holds (gsALMBase.h: step(),
/// setSolution(), solutionU(), solutionL(), all public virtual).
class FallBackLoadControl : public gsALMLoadControl<real_t>
{
    typedef gsALMLoadControl<real_t> Base;
public:
    FallBackLoadControl(ALMJacobian_t & Jacobian, ALMResidual_t & ALResidual,
                        gsVector<real_t> & Force)
    : Base(Jacobian,ALResidual,Force),
      m_armed(false), m_snapAboveL(0), m_snapped(0)
    {}

    /// Arm: snap the FIRST state past lambda = snapAboveL on the negative mode.
    void arm(real_t snapAboveL) { m_snapAboveL = snapAboveL; m_snapped = 0; m_armed = true; }

    /// Number of snaps actually injected (pinned to 1 by the tests below).
    index_t snapped() const { return m_snapped; }

    gsStatus step()
    {
        const gsStatus s = Base::step();
        // Snap ONLY a state that is (a) past the fork and (b) off the trivial
        // branch on the NEGATIVE mode: that selects exactly the negative-mode
        // child's outgoing leg, leaving the parent (u2 == 0) and the
        // positive-mode child untouched -- the positive-mode child is the
        // GENUINE control in the SAME run (the
        // fixtures below report whether it, or a grandchild, appears).
        if (s == gsStatus::Success && m_armed &&
            this->solutionL() > m_snapAboveL && this->solutionU()[1] < -0.1)
        {
            gsVector<real_t> Utriv(2);
            Utriv << this->solutionL(), 0.0;      // exact equilibrium: R1 = R2 = 0
            this->setSolution(Utriv, this->solutionL());
            ++m_snapped;
            // Explicit latch (hardening beyond "the condition self-disarms"): a
            // spurious singular-point detection at the snap step (the inertia
            // flips 0->1 crossing the trivial branch's own lambda=1 instability)
            // could in principle queue a grandchild that later re-visits
            // u2 < -0.1 past snapAboveL; this guard keeps the injection at
            // exactly one regardless, matching the CHECK_EQUAL(1, ...) below.
            m_armed = false;
        }
        return s;
    }
private:
    bool    m_armed;
    real_t  m_snapAboveL;
    index_t m_snapped;
};

/// gsALMLoadControl that models a GENUINE branch sweep transversally crossing
/// an already-stored curve: ONE forced near-miss state (close to, but NOT on,
/// the trivial branch -- see the note below on consistency with the main test's
/// invariant (no direct child point with L >= 1.02 and |u2| < 0.1)), then
/// immediately healed back onto fixture P's true bifurcated-branch equilibrium
/// at the very next accepted step, after which the sweep is never touched
/// again. No other fixture of this file has this shape: the existing fixtures in this
/// file are all MONOTONE-DEPARTING (retrace ratio only grows), so nothing
/// exercises a single dip-and-recover.
///
/// Why the near-miss point is NOT exactly (lambda,0) (unlike FallBackLoadControl
/// above): a point with L >= 1.02 and |u2| == 0 on a parentCurve == 0 child is
/// EXACTLY the shape that invariant forbids for a surviving direct child.
/// Placing the crossing there would make the suite assert P (FallBack test)
/// and not-P (this one) about the same library behaviour on the same kind of
/// point. Instead the near-miss magnitude is chosen to be simultaneously (a)
/// BELOW the effective retrace threshold against the parent's own point at the
/// same lambda, and (b) AT OR ABOVE that invariant's floor of 0.1 -- see
/// runTransientCrossExploration for the numbers.
class TransientCrossLoadControl : public gsALMLoadControl<real_t>
{
    typedef gsALMLoadControl<real_t> Base;
public:
    TransientCrossLoadControl(ALMJacobian_t & Jacobian, ALMResidual_t & ALResidual,
                              gsVector<real_t> & Force)
    : Base(Jacobian,ALResidual,Force),
      m_stage(0),
      m_crossAboveL(0), m_crossedU2(0), m_switchLength(0), m_crossL(0),
      m_crossed(0)
    {}

    /// Arm: at the FIRST state past lambda = crossAboveL on the POSITIVE mode,
    /// force u2 to crossedU2 for exactly one step, then heal back onto the
    /// analytic branch at the following FULL accepted step (switchLength is the
    /// sweep's own base arc length, needed to tell a real accepted step apart
    /// from an internal bisection probe -- see step()'s and setPrevious()'s
    /// own comments).
    void arm(real_t crossAboveL, real_t crossedU2, real_t switchLength)
    {
        m_crossAboveL = crossAboveL; m_crossedU2 = crossedU2;
        m_switchLength = switchLength;
        m_stage = 0; m_crossed = 0; m_crossL = 0;
    }

    /// Number of near-miss injections (stage 0->1 firings; pinned to 1 below).
    index_t crossed() const { return m_crossed; }

    /// MEASURED: this solver instance is SHARED across
    /// every sweep of every job in the exploration, so m_stage on its own is
    /// not enough to confine the heal to the sweep the cross fired in -- the
    /// sweep that fires stage 0->1 can itself be discarded (its single
    /// below-threshold hit rewound under a one-hit predicate) BEFORE stage 1's
    /// heal ever runs, leaving stage 1 armed when a LATER, wholly unrelated
    /// sweep (a different arc-length direction, or the sibling branch job's
    /// own sweep) starts. A naive "any setPrevious() call retires stage 1"
    /// guard (the assumption FlakyLoadControl's own "exactly once per SWEEP"
    /// doc relies on) is ALSO wrong here: when the cross triggers
    /// a spurious singular-point detection (its off-manifold state flips the
    /// tangent inertia), traceSweep's localization RESEEDS the corrector from
    /// the localized point via an EXTRA setPrevious() call -- MEASURED, with
    /// Lprev at that call close to the localized lambda, hence close to
    /// m_crossL -- so retiring on every call would kill the heal before the
    /// real next step even runs. Discriminate on Lprev instead: a reseed
    /// belonging to THIS sweep lands within 1.5 switchLengths of m_crossL (the
    /// localized crossing is between the previous accepted point and the cross
    /// point, at most one switchLength away); a genuinely different sweep/job
    /// starts from its own seed near the fork, several switchLengths away.
    /// MEASURED directly: without this Lprev discriminator, the untouched
    /// sibling (negative-mode) child's own natural trajectory got silently
    /// overwritten with forced positive-branch points once ITS OWN lambda
    /// cleared m_crossL + 0.5*switchLength.
    void setPrevious(const gsVector<real_t> & Uprev, const real_t & Lprev)
    {
        if (m_stage == 1 && math::abs(Lprev - m_crossL) > 1.5*m_switchLength)
            m_stage = 2;   // retire the heal: this reseed belongs to a different sweep
        Base::setPrevious(Uprev, Lprev);
    }

    gsStatus step()
    {
        const gsStatus s = Base::step();
        if (s != gsStatus::Success)
            return s; // never overrides a state that did not actually commit

        if (m_stage == 0 && this->solutionL() > m_crossAboveL &&
            this->solutionU()[1] > 0.1)
        {
            m_crossL = this->solutionL();
            gsVector<real_t> Unear(2);
            Unear << m_crossL, m_crossedU2;
            this->setSolution(Unear, m_crossL);
            ++m_crossed;
            m_stage = 1;                 // self-disarms stage 0: one crossing only
        }
        // MEASURED: the near-miss's off-manifold state
        // triggers an inertia flip, which traceSweep's singular-point detection
        // localizes via _localizeCrossing's OWN internal bisection probes --
        // and those probes ALSO call m_solver->step()
        // (_localizeCrossing's bisection probes leave
        // m_solver's arc length at whatever the LAST probe used, ~1000x
        // smaller than a full step). A naive "heal on the next successful
        // call" trigger fires on the FIRST such probe (lambda barely above
        // m_crossL), corrupting the probe's own state and leaving the REAL
        // next accepted step un-healed. Guarding on lambda having advanced by
        // at least half a full SwitchLength closes that: no bisection probe
        // in this module moves lambda that far (MEASURED: 10 probes, all
        // within [m_crossL - switchLength, m_crossL]). setPrevious() above
        // additionally confines the heal to the SAME sweep the cross fired in.
        else if (m_stage == 1 &&
                 this->solutionL() > m_crossL + 0.5*m_switchLength)
        {
            const real_t L = this->solutionL();
            gsVector<real_t> Ubranch(2);
            Ubranch << 2.0*L - 1.0, math::sqrt(2.0*(L - 1.0));
            this->setSolution(Ubranch, L);
            m_stage = 2;                 // self-disarms stage 1: heals exactly once
        }
        return s;
    }
private:
    index_t m_stage;                 ///< 0 = armed, 1 = crossed (awaiting heal), 2 = done
    real_t  m_crossAboveL, m_crossedU2, m_switchLength, m_crossL;
    index_t m_crossed;
};

/// Runner for FallBackLoadControl. length == SwitchLength == 0.05, StartSteps
/// == 3 (as runToyExploration), so effective threshold = 8e-2*sqrt(3) =
/// 0.13856. snapAboveL = 1.175 = 1.0 + 3.5*length fires the snap at the
/// negative-mode child's step 4 (lambda = 1.20): the closed-form value there is
/// |u2| = sqrt(2*0.20) = 0.6325, well past the fork (step 3, clause A's own
/// evaluation, reads |u2|=0.5477 at lambda=1.15, ratio 0.5477/1.15 = 0.4763 --
/// ABOVE threshold, so clause A does NOT catch this phantom, which is the
/// whole point: this leg escapes first, then collapses).
gsALMLandscape<real_t> runFallBackExploration(index_t retraceHits, bool verbose,
                                              index_t & snappedOut)
{
    AlmProblem prob = pitchforkProblem();

    FallBackLoadControl solver(prob.Jacobian, prob.ALResidual, prob.Force);
    solver.options().setString("Solver","SimplicialLDLT");
    solver.options().setInt   ("BifurcationMethod",0);
    solver.options().setReal  ("Length",0.05);
    solver.options().setReal  ("Perturbation",10);
    solver.options().setReal  ("SingularPointComputeTolE",1e-8);
    solver.options().setReal  ("SingularPointComputeTolB",1e-6);
    solver.options().setReal  ("SingularPointTestTol",1e-6);
    solver.options().setReal  ("Tol",1e-10);
    solver.options().setInt   ("MaxIter",50);
    solver.options().setSwitch("Verbose",false);
    solver.applyOptions();
    solver.initialize();
    solver.arm(/*snapAboveL*/1.175);

    gsALMExplorationAdapter<real_t> access(&solver);
    gsALMExploration<real_t> expl(&access);
    expl.options().setInt   ("MaxCurves",4);
    expl.options().setInt   ("MaxPointsPerCurve",40);
    expl.options().setReal  ("Length",0.05);
    expl.options().setReal  ("SwitchLength",0.05);
    expl.options().setInt   ("BranchPoints",2);
    expl.options().setReal  ("DedupTol",1e-4);
    expl.options().setInt   ("StartSteps",3);
    expl.options().setInt   ("RetraceHits",retraceHits);
    expl.options().setSwitch("Verbose",verbose);

    gsVector<real_t> U0 = gsVector<real_t>::Zero(2);
    expl.solve(U0, 0.0);

    snappedOut = solver.snapped();
    return expl.landscape();
}

/// Runner for TransientCrossLoadControl. Same base configuration as
/// runFallBackExploration (length == SwitchLength == 0.05, StartSteps == 3,
/// threshold 0.13856). crossAboveL = 1.22 fires the crossing at the
/// positive-mode child's step 5 (hand-derived lambda ~= 1.25; MEASURED actual
/// lambda = 1.25015 -- the corrector's own convergence tolerance, not the
/// nominal L0 + step*SwitchLength grid, decides the accepted lambda, so
/// consumers of the crossing point identify it by u2 == 0.14, not by lambda,
/// see the exclusion check in the live test below): forced u2 = 0.14 there
/// gives ratio (vs the parent's own point at the same lambda, ratioL ~= 0) =
/// |0.14-0|/max(1,1.25) = 0.112 -- 0.81x threshold, BELOW it (one hit), while
/// >= the main test's invariant floor of 0.1 (see TransientCrossLoadControl's own doc for
/// why that matters). At step 4 (natural, lambda=1.20, |u2|=0.6325) the ratio
/// is 0.6325/1.20 = 0.527, well above threshold, so the crossing genuinely
/// fires ONCE, not from step 4 onward. MEASURED: the heal fires
/// one step later at lambda = 1.29985, restoring u2 = 0.7744 = sqrt(2*0.29985)
/// exactly, and the sweep then continues naturally on the true branch.
gsALMLandscape<real_t> runTransientCrossExploration(index_t retraceHits, bool verbose,
                                                    index_t & crossedOut)
{
    AlmProblem prob = pitchforkProblem();

    TransientCrossLoadControl solver(prob.Jacobian, prob.ALResidual, prob.Force);
    solver.options().setString("Solver","SimplicialLDLT");
    solver.options().setInt   ("BifurcationMethod",0);
    solver.options().setReal  ("Length",0.05);
    solver.options().setReal  ("Perturbation",10);
    solver.options().setReal  ("SingularPointComputeTolE",1e-8);
    solver.options().setReal  ("SingularPointComputeTolB",1e-6);
    solver.options().setReal  ("SingularPointTestTol",1e-6);
    solver.options().setReal  ("Tol",1e-10);
    solver.options().setInt   ("MaxIter",50);
    solver.options().setSwitch("Verbose",false);
    solver.applyOptions();
    solver.initialize();
    solver.arm(/*crossAboveL*/1.22, /*crossedU2*/0.14, /*switchLength*/0.05);

    gsALMExplorationAdapter<real_t> access(&solver);
    gsALMExploration<real_t> expl(&access);
    expl.options().setInt   ("MaxCurves",4);
    expl.options().setInt   ("MaxPointsPerCurve",40);
    expl.options().setReal  ("Length",0.05);
    expl.options().setReal  ("SwitchLength",0.05);
    expl.options().setInt   ("BranchPoints",2);
    expl.options().setReal  ("DedupTol",1e-4);
    expl.options().setInt   ("StartSteps",3);
    expl.options().setInt   ("RetraceHits",retraceHits);
    expl.options().setSwitch("Verbose",verbose);

    gsVector<real_t> U0 = gsVector<real_t>::Zero(2);
    expl.solve(U0, 0.0);

    crossedOut = solver.crossed();
    return expl.landscape();
}

// ---------------------------------------------------------------------------
// Control for the escape-then-collapse fixture: RetraceHits <= 0 selects clause A only
// (evaluated once, at stepsTaken == StartSteps). Declared first, like the control/live pair
// TEST(exploration_flaky_mock_is_neutral_when_not_failing) /
// TEST(exploration_failed_step_is_not_recorded). The
// escaped-then-collapsed phantom SURVIVES, because clause A's one evaluation
// at step 3 reads ABOVE threshold (0.4763 vs 0.13856) and no later step is
// ever re-examined under this predicate.
// ---------------------------------------------------------------------------
TEST(exploration_escape_child_survives_under_pre01_predicate)
{
    index_t snapped = -1;
    const gsALMLandscape<real_t> ls = runFallBackExploration(/*retraceHits*/0, false, snapped);
    dumpLandscape(ls);

    CHECK_EQUAL(1, snapped);   // the injection landed

    // The phantom must be FOUND: a direct child (parentCurve == 0) with a
    // point at L >= 1.02 sitting on the trivial branch (|u2| < 0.1) -- exactly
    // the shape the main test below forbids. Its PRESENCE here shows that clause A
    // alone does not remove the phantom.
    bool foundPhantomPoint = false;
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & cv = ls.curve(c);
        if (cv.parentCurve != 0)
            continue;
        for (size_t p = 0; p != cv.points.size(); ++p)
        {
            const gsALMLandscape<real_t>::Point & pt = cv.points[p];
            if (pt.L >= 1.02 && math::abs(pt.U[1]) < 0.1)
                foundPhantomPoint = true;
        }
    }
    CHECK(foundPhantomPoint);
}

// ---------------------------------------------------------------------------
// The default C_start dedup (RetraceHits is set explicitly to 2 below, which equals the
// defaultOptions() default) removes the escape-then-collapse phantom while the genuine
// sibling survives. The control test above shows the same fixture keeps the phantom
// under clause A alone.
// ---------------------------------------------------------------------------
TEST(exploration_c_start_dedup_removes_escaped_and_collapsed_child)
{
    index_t snapped = -1;
    const gsALMLandscape<real_t> ls =
        runFallBackExploration(/*retraceHits*/2, false, snapped);
    dumpLandscape(ls);

    // Mock counter, pinned: the one-shot snap fired exactly once.
    CHECK_EQUAL(1, snapped);

    // Invariant, outcome-agnostic: no DIRECT child's point past
    // the fork may sit on the trivial branch. Scoped to parentCurve == 0, per
    // this file's own convention (TEST(branch_coordinates_and_stability) and
    // TEST(symmetric_branches_or_dedup)'s `cv.parentCurve != 0` guard) -- a grandchild
    // (parentCurve > 0) may legitimately land there and is reported, not
    // gated, below.
    index_t grandchildren = 0;
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & cv = ls.curve(c);
        if (cv.parentCurve > 0)
            ++grandchildren;
        if (cv.parentCurve != 0)
            continue;
        for (size_t p = 0; p != cv.points.size(); ++p)
        {
            const gsALMLandscape<real_t>::Point & pt = cv.points[p];
            if (pt.L >= 1.02)
                CHECK(math::abs(pt.U[1]) >= 0.1);
        }
    }
    gsInfo << "  grandchildren (parentCurve > 0) present: " << grandchildren << "\n";

    // Positive artifact, anti-vacuous: at least one direct child
    // still exists, is genuine (max|u2| >= 0.1), and its past-the-fork points
    // satisfy the analytic branch relations -- reusing TEST(branch_coordinates_and_stability)'s
    // exact pattern (the `2.0*pt.L - 1.0` / `2.0*(pt.L - 1.0)` branch-relation checks).
    bool genuineChildFound = false;
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & cv = ls.curve(c);
        if (cv.parentCurve != 0)
            continue;
        real_t u2max = 0.0;
        for (size_t p = 0; p != cv.points.size(); ++p)
            u2max = math::max(u2max, math::abs(cv.points[p].U[1]));
        if (u2max < 0.1)
            continue; // not the genuine one (or a curve the dedup emptied)
        genuineChildFound = true;
        for (size_t p = 0; p != cv.points.size(); ++p)
        {
            const gsALMLandscape<real_t>::Point & pt = cv.points[p];
            if (pt.L > 1.01)
            {
                CHECK_CLOSE(2.0*pt.L - 1.0,   pt.U[0],         1e-6);
                CHECK_CLOSE(2.0*(pt.L - 1.0), pt.U[1]*pt.U[1], 1e-6);
            }
        }
    }
    CHECK(genuineChildFound);
}

// ---------------------------------------------------------------------------
// Control for the transversal-crossing fixture: RetraceHits = 1 selects the one-hit rule
// (any single below-threshold evaluation discards the sweep). Declared before the live
// test, same convention as above. With it, the GENUINE crossing
// child is WRONGLY discarded by the single below-threshold hit at step 5,
// even though it resumes the true branch immediately afterwards.
// ---------------------------------------------------------------------------
TEST(exploration_transversal_crossing_discarded_under_onehit_predicate)
{
    index_t crossed = -1;
    const gsALMLandscape<real_t> ls =
        runTransientCrossExploration(/*retraceHits*/1, false, crossed);
    dumpLandscape(ls);

    CHECK_EQUAL(1, crossed);   // the injection landed

    // Expected outcome: no surviving direct child reaches the positive mode's
    // amplitude the crossing sweep was heading for (max|u2| >= 0.1 well past
    // the fork, e.g. at the sweep's own later points where the healed branch
    // would have reached |u2| > 0.3 by lambda = 1.4). A one-hit predicate
    // discards the WHOLE sweep at step 5, so the curve either vanishes or
    // survives only with its short pre-crossing stub (4 points, max|u2| < 1).
    bool genuineSurvived = false;
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & cv = ls.curve(c);
        if (cv.parentCurve != 0)
            continue;
        for (size_t p = 0; p != cv.points.size(); ++p)
            if (cv.points[p].L > 1.3 && cv.points[p].U[1] > 0.1)
                genuineSurvived = true;
    }
    CHECK(!genuineSurvived);
}

// ---------------------------------------------------------------------------
// The default C_start dedup does NOT discard a genuine branch that
// transversally crosses an already-stored curve once and then leaves again:
// the persistence-aware predicate tells this apart from FallBackLoadControl's
// permanent collapse above. RetraceHits is set explicitly to 2 below, which
// equals the default.
// ---------------------------------------------------------------------------
TEST(exploration_c_start_dedup_keeps_transversal_crossing_child)
{
    index_t crossed = -1;
    const gsALMLandscape<real_t> ls =
        runTransientCrossExploration(/*retraceHits*/2, false, crossed);
    dumpLandscape(ls);

    CHECK_EQUAL(1, crossed);

    index_t grandchildren = 0;
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
        if (ls.curve(c).parentCurve > 0)
            ++grandchildren;
    gsInfo << "  grandchildren (parentCurve > 0) present: " << grandchildren << "\n";

    // The genuine (positive-mode) child must survive with its healed tail
    // intact: max|u2| >= 0.1, and EVERY past-the-fork point except the single
    // forced near-miss (identified by L close to 1.25, the crossing's own
    // lambda) satisfies the analytic branch relation. This positively confirms
    // "one below-threshold hit, then leaving again" rather than merely
    // "not obviously broken".
    bool genuineChildFound = false;
    index_t nearMissPoints = 0, relationChecked = 0;
    // Effective retrace threshold for THIS fixture's config (length ==
    // SwitchLength == 0.05, StartSteps == 3): RetraceTol*sqrt(StartSteps*
    // SwitchLength/Length) = 8e-2*sqrt(3) -- reproduced here from the runner's
    // own derivation comment, not read off gsALMExploration (retraceThreshold()
    // is private), so this is a value CHECK, not a call into the class under
    // test.
    const real_t effectiveThreshold = 8e-2 * math::sqrt(3.0);
    for (index_t c = 0; c != static_cast<index_t>(ls.nCurves()); ++c)
    {
        const gsALMLandscape<real_t>::Curve & cv = ls.curve(c);
        if (cv.parentCurve != 0)
            continue;
        real_t u2max = 0.0;
        for (size_t p = 0; p != cv.points.size(); ++p)
            u2max = math::max(u2max, math::abs(cv.points[p].U[1]));
        if (u2max < 0.1)
            continue; // the (untouched) negative-mode sibling, or an emptied curve
        genuineChildFound = true;
        index_t nearMissIdx = -1;
        for (size_t p = 0; p != cv.points.size(); ++p)
        {
            const gsALMLandscape<real_t>::Point & pt = cv.points[p];
            if (pt.L <= 1.01)
                continue;
            if (math::abs(pt.U[1] - 0.14) < 1e-9)
            {
                // The forced near-miss point itself: off the analytic branch by
                // construction (u2 = 0.14 EXACTLY -- forced via setSolution, not
                // solved, so bit-identical -- not sqrt(2*(pt.L-1)) ~ 0.707 at its
                // own lambda ~1.25). Identified by u2, not by lambda: the actual
                // arc-length control does not land the crossing at EXACTLY
                // lambda = 1.25 (MEASURED: 1.25015, a few parts in 1e4 off the
                // hand-derived value used only to CHOOSE crossAboveL/crossedU2),
                // so a lambda-based match is the wrong key. This is the
                // crossing's own data point, reported not gated.
                ++nearMissPoints;
                nearMissIdx = static_cast<index_t>(p);
                continue;
            }
            CHECK_CLOSE(2.0*pt.L - 1.0,   pt.U[0],         1e-6);
            CHECK_CLOSE(2.0*(pt.L - 1.0), pt.U[1]*pt.U[1], 1e-6);
            ++relationChecked;
        }
        // Beyond the branch-relation checks: the
        // criteria above prove the healed point lies ON the analytic branch,
        // but NOT that its retrace distance to the parent is genuinely above
        // threshold -- CHECK_CLOSE's 1e-6 tolerance says nothing about that.
        // Assert it directly on the point immediately following the near-miss
        // (points are in natural accepted order here: this sweep's OTHER
        // direction was rewound and contributed nothing, so traceCurve never
        // reverses this block, see traceCurve()'s reversal guard's own comment,
        // its `nFirst > 1` condition). The nearest parent point at that
        // lambda is (lambda, 0) (curve 0, the trivial branch), so the ratio
        // is exactly |u2|/max(1,lambda) -- reproduces retraceDistance()'s own
        // formula for this specific comparison. MEASURED (OMP_NUM_THREADS=1,
        // Verbose=true, this exact config): "step 6, ratio 0.435907 vs
        // threshold 0.138564 (factor 3.14589) ... below-threshold run = 0 of
        // 2" -- the crossing genuinely leaves again, not merely "landed on
        // the right formula by coincidence of tolerance".
        if (nearMissIdx >= 0 && static_cast<size_t>(nearMissIdx + 1) < cv.points.size())
        {
            const gsALMLandscape<real_t>::Point & healed = cv.points[nearMissIdx + 1];
            const real_t ratio = math::abs(healed.U[1]) / math::max((real_t)1.0, healed.L);
            gsInfo << "  healed point: L=" << healed.L << " u2=" << healed.U[1]
                   << " ratio=" << ratio << " vs threshold=" << effectiveThreshold << "\n";
            CHECK(ratio > effectiveThreshold);
        }
    }
    CHECK(genuineChildFound);
    // Anti-vacuous: the relation check above must have actually run on more
    // than just the excluded near-miss point, and the near-miss point itself
    // must actually be present (proof the crossing survived AS DATA, not just
    // that some genuine curve happens to exist).
    CHECK(relationChecked >= 1);
    CHECK_EQUAL(1, nearMissPoints);
    gsInfo << "  near-miss points on the surviving child: " << nearMissPoints
           << ", branch-relation points checked: " << relationChecked << "\n";
}

// ---------------------------------------------------------------------------
// Pins the `alpha (pre-seed)` / `beta (post-seed)` diagnostics' claim in
// gsALMExploration::traceSweep -- the four
// seeding calls (setSolution/setPrevious/setIndicator/setLength) must reset
// far-end state and the inertia indicator regardless of what a prior sweep
// left the solver at. Exercises gsALMBase directly (no gsALMExploration
// involved) so the four calls are reproduced verbatim, in the FALLBACK-NUDGE
// path's exact order, and observed through the
// existing public indicator()/isStable() plus the read-only accessors
// of gsALMBase.h (getLengthPrev()/stepTaken()/solutionUPrev()/
// solutionLPrev()/stabilityPrev()).
//
// Not covered here: the claim's "not reset but proven unread" members
// (m_arcLength_prev on the fallback-nudge path, m_stepTaken, m_stabilityPrev,
// m_negatives, m_stabilityVec). Pinning them requires forcing those members to
// a wrong value from outside gsALMBase, which needs a write hook on gsALMBase.
// MEASURED instead: landscape.csv of example_ModifiedBratuExploration --sptestit 7, with and
// without --forcingCallback, is BYTE-IDENTICAL whether or not those members are
// corrupted after seeding.
// ---------------------------------------------------------------------------
TEST(seeding_resets_far_end_state_and_inertia_indicator)
{
    AlmProblem prob = pitchforkProblem();
    gsALMLoadControl<real_t> solver(prob.Jacobian, prob.ALResidual, prob.Force);
    solver.options().setString("Solver","SimplicialLDLT");
    solver.options().setInt   ("BifurcationMethod",0);   // 0: determinant
    solver.options().setReal  ("Length",0.4);
    solver.options().setReal  ("Tol",1e-10);
    solver.options().setInt   ("MaxIter",50);
    solver.applyOptions();
    solver.initialize();

    // Drive the solver well past the pitchfork (lambda* = 1) to a genuinely
    // UNSTABLE far-end point. Fixture P's primary branch is u2=0, u1=lambda,
    // K=diag(1,1-lambda); LoadControl fixes DeltaL=arcLength per step and
    // never perturbs u2 off the primary branch without a branch-switch nudge,
    // so 5 steps of length 0.4 from rest land exactly at lambda=2.0, u=(2,0),
    // indicator() = 1-lambda = -1 < 0.
    for (int i = 0; i < 5; ++i)
    {
        const gsStatus st = solver.step();
        CHECK_EQUAL((int)gsStatus::Success, (int)st);
        solver.computeStability(true); // as traceSweep does after every accepted step
    }
    CHECK_CLOSE(2.0, solver.solutionL(), 1e-8);   // genuinely past the pitchfork
    CHECK(!solver.isStable());                    // genuinely unstable: indicator() < 0
    CHECK(solver.stepTaken());

    // Seed a NEW sweep from the REST state, in the FALLBACK-NUDGE path's exact
    // order (setSolution, setPrevious,
    // setIndicator, setLength -- Uprev == Ustart, the fresh-start seed).
    const gsVector<real_t> Ustart = gsVector<real_t>::Zero(2);
    const real_t           Lstart = 0.0;
    const real_t           newLen = 0.1;
    solver.setSolution(Ustart, Lstart);
    solver.setPrevious(Ustart, Lstart);
    solver.setIndicator(0);
    solver.setLength(newLen);

    // Far-end state: setSolution/setPrevious must not leave any trace of the
    // unstable far point (lambda=2) the solver was just sitting at.
    CHECK_CLOSE(0.0, (double)(solver.solutionU() - Ustart).norm(), 1e-14);
    CHECK_CLOSE((double)Lstart, (double)solver.solutionL(), 1e-14);
    CHECK_CLOSE(0.0, (double)(solver.solutionUPrev() - Ustart).norm(), 1e-14);
    CHECK_CLOSE((double)Lstart, (double)solver.solutionLPrev(), 1e-14);

    // Inertia memory: setIndicator(0) must report STABLE regardless of the
    // unstable far point -- the claim's precise failure mode would be
    // isStable() still reporting false here.
    CHECK_CLOSE(0.0, (double)solver.indicator(), 1e-14);
    CHECK(solver.isStable());

    gsInfo << "  [post-seed state] indicator=" << solver.indicator()
           << ", isStable=" << solver.isStable()
           << ", getLengthPrev=" << solver.getLengthPrev() << " (newLen=" << newLen << ")"
           << ", stepTaken=" << solver.stepTaken() << ".\n";

    // The seeded solver must behave as a genuinely fresh rest-state solve: one
    // LoadControl step of the new (short) length must reproduce the SAME
    // trajectory a solver seeded from scratch (never having seen lambda=2)
    // would take -- the strongest available end-to-end check that nothing
    // from the unstable far point survives into the corrector.
    gsALMLoadControl<real_t> fresh(prob.Jacobian, prob.ALResidual, prob.Force);
    fresh.options().setString("Solver","SimplicialLDLT");
    fresh.options().setInt   ("BifurcationMethod",0);
    fresh.options().setReal  ("Length",newLen);
    fresh.options().setReal  ("Tol",1e-10);
    fresh.options().setInt   ("MaxIter",50);
    fresh.applyOptions();
    fresh.initialize();
    CHECK_EQUAL((int)gsStatus::Success, (int)solver.step());
    CHECK_EQUAL((int)gsStatus::Success, (int)fresh.step());
    CHECK_CLOSE(fresh.solutionL(), solver.solutionL(), 1e-12);
    CHECK_CLOSE(0.0, (fresh.solutionU()-solver.solutionU()).norm(), 1e-12);
}

// ---------------------------------------------------------------------------
// The solver interface gsALMExplorationSolver and its gsALMBase adapter
// ---------------------------------------------------------------------------

namespace
{

typedef gsALMBase<real_t>              BaseALM;
typedef gsALMExplorationSolver<real_t> SolverInterface;

// One name function per enum. Each switch lists every enumerator, has no
// default, and -Wswitch is an error inside this region: an enumerator added to
// either enum without a case here fails to compile. The pair tables of
// adapter_maps_every_enumerator_to_its_namesake must be extended by hand.
// The switch is over the enum type itself, since -Wswitch ignores an integer.
#if defined(__GNUC__)
#pragma GCC diagnostic push
#pragma GCC diagnostic error "-Wswitch"
#endif
std::string baseVerdictName(BaseALM::SPverdict::type v)
{
    switch (v)
    {
    case BaseALM::SPverdict::NotTested:  return "NotTested";
    case BaseALM::SPverdict::Unresolved: return "Unresolved";
    case BaseALM::SPverdict::Limit:      return "Limit";
    case BaseALM::SPverdict::Branch:     return "Branch";
    }
    return "<not an enumerator>";
}

std::string interfaceVerdictName(SolverInterface::singularPoint::type v)
{
    switch (v)
    {
    case SolverInterface::singularPoint::NotTested:  return "NotTested";
    case SolverInterface::singularPoint::Unresolved: return "Unresolved";
    case SolverInterface::singularPoint::Limit:      return "Limit";
    case SolverInterface::singularPoint::Branch:     return "Branch";
    }
    return "<not an enumerator>";
}

std::string baseTangentName(BaseALM::branchTangent::type v)
{
    switch (v)
    {
    case BaseALM::branchTangent::Success:        return "Success";
    case BaseALM::branchTangent::TrivialBranch:  return "TrivialBranch";
    case BaseALM::branchTangent::ModeUnresolved: return "ModeUnresolved";
    case BaseALM::branchTangent::Degenerate:     return "Degenerate";
    case BaseALM::branchTangent::AssemblyFailed: return "AssemblyFailed";
    }
    return "<not an enumerator>";
}

std::string interfaceTangentName(SolverInterface::branchTangent::type v)
{
    switch (v)
    {
    case SolverInterface::branchTangent::Success:        return "Success";
    case SolverInterface::branchTangent::TrivialBranch:  return "TrivialBranch";
    case SolverInterface::branchTangent::ModeUnresolved: return "ModeUnresolved";
    case SolverInterface::branchTangent::Degenerate:     return "Degenerate";
    case SolverInterface::branchTangent::AssemblyFailed: return "AssemblyFailed";
    }
    return "<not an enumerator>";
}
#if defined(__GNUC__)
#pragma GCC diagnostic pop
#endif

// The explorer prints the integer value of a branch-tangent outcome and of a
// verdict in verbose mode, so the two enums must agree numerically as well as
// by name.
static_assert((int)BaseALM::SPverdict::NotTested  == (int)SolverInterface::singularPoint::NotTested,  "verdict value mismatch: NotTested");
static_assert((int)BaseALM::SPverdict::Unresolved == (int)SolverInterface::singularPoint::Unresolved, "verdict value mismatch: Unresolved");
static_assert((int)BaseALM::SPverdict::Limit      == (int)SolverInterface::singularPoint::Limit,      "verdict value mismatch: Limit");
static_assert((int)BaseALM::SPverdict::Branch     == (int)SolverInterface::singularPoint::Branch,     "verdict value mismatch: Branch");
static_assert((int)BaseALM::branchTangent::Success        == (int)SolverInterface::branchTangent::Success,        "tangent value mismatch: Success");
static_assert((int)BaseALM::branchTangent::TrivialBranch  == (int)SolverInterface::branchTangent::TrivialBranch,  "tangent value mismatch: TrivialBranch");
static_assert((int)BaseALM::branchTangent::ModeUnresolved == (int)SolverInterface::branchTangent::ModeUnresolved, "tangent value mismatch: ModeUnresolved");
static_assert((int)BaseALM::branchTangent::Degenerate     == (int)SolverInterface::branchTangent::Degenerate,     "tangent value mismatch: Degenerate");
static_assert((int)BaseALM::branchTangent::AssemblyFailed == (int)SolverInterface::branchTangent::AssemblyFailed, "tangent value mismatch: AssemblyFailed");

/// A gsALMLoadControl whose forwarded gsALMBase virtuals compute nothing: each
/// override appends its own gsALMBase member name to \a calls, stores the
/// arguments it received, and answers with a preset value. An adapter that
/// forwards to the wrong member, with the wrong arguments, or twice, is then
/// visible in \a calls and in the stored arguments; an adapter that drops or
/// alters a result is visible in the value the interface call returns. The
/// operators of the problem are never evaluated, so none of this depends on a
/// solve. Option reads are not recorded: the key read by an option accessor is
/// observed by setting the option and reading it back.
class RecordingLoadControl : public gsALMLoadControl<real_t>
{
    typedef gsALMLoadControl<real_t> Base;
public:
    RecordingLoadControl(ALMJacobian_t & Jacobian, ALMResidual_t & ALResidual,
                         gsVector<real_t> & Force)
    : Base(Jacobian,ALResidual,Force),
      argL(-99), argLength(-99), argIndicator(-99), argLstar(-99), argTangentL(-99), argShift(-99),
      argJacobian(false), argSwitchBranch(false), argTestPoint(false),
      presetBifurcation(false), presetVerdict(BaseALM::SPverdict::NotTested),
      presetTangent(BaseALM::branchTangent::Success)
    {
        presetU.resize(2);     presetU     << 1.5, -2;
        presetV.resize(2);     presetV     << 0.5, 0.25;
        presetTau.resize(2);   presetTau   << 4, -4;
        presetUPrev.resize(2); presetUPrev << 3, 4;      // norm exactly 5
    }

    void setSolution(const gsVector<real_t> & U, const real_t & L) override
    { calls.push_back("setSolution"); argU = U; argL = L; }

    void setPrevious(const gsVector<real_t> & Uprev, const real_t & Lprev) override
    { calls.push_back("setPrevious"); argU = Uprev; argL = Lprev; }

    // gsALMBase has four setLength overloads, and the other three call the
    // one-argument one internally. Each is overridden under its own name, so
    // a forwarding to a different overload is visible in calls.
    void setLength(real_t length) override
    { calls.push_back("setLength"); argLength = length; }
    void setLength(real_t length, bool) override
    { calls.push_back("setLength(T,bool)"); argLength = length; }
    void setLength(real_t length, bool, index_t) override
    { calls.push_back("setLength(T,bool,index_t)"); argLength = length; }
    void setLength(real_t length, index_t) override
    { calls.push_back("setLength(T,index_t)"); argLength = length; }

    void setIndicator(real_t value) override
    { calls.push_back("setIndicator"); argIndicator = value; }

    const gsVector<real_t> & solutionU() const override { calls.push_back("solutionU"); return presetU; }
    real_t solutionL() const override { calls.push_back("solutionL"); return 0.75; }
    gsStatus step() override { calls.push_back("step"); return gsStatus::NotConverged; }
    index_t numIterations() const override { calls.push_back("numIterations"); return 7; }

    gsStatus computeStability(bool jacobian, real_t shift) override
    { calls.push_back("computeStability"); argJacobian = jacobian; argShift = shift; return gsStatus::AssemblyError; }

    real_t indicator() const override { calls.push_back("indicator"); return -2.5; }
    index_t negatives() const override { calls.push_back("negatives"); return 3; }

    bool isBifurcation(bool jacobian) override
    { calls.push_back("isBifurcation"); argJacobian = jacobian; return presetBifurcation; }

    index_t singularPointVerdict() const override
    { calls.push_back("singularPointVerdict"); return presetVerdict; }

    gsStatus computeSingularPoint(const gsVector<real_t> & U, const real_t & L,
                                  bool switchBranch, bool jacobian, bool testPoint) override
    {
        calls.push_back("computeSingularPoint");
        argU = U; argL = L;
        argSwitchBranch = switchBranch; argJacobian = jacobian; argTestPoint = testPoint;
        return gsStatus::OtherError;
    }

    const gsVector<real_t> & solutionV() const override { calls.push_back("solutionV"); return presetV; }

    BaseALM::branchTangent::type
    computeBranchTangent(const gsVector<real_t> & Ustar, const real_t & Lstar,
                         const gsVector<real_t> & phi1, const gsVector<real_t> & tangentU0,
                         const real_t & tangentL0, gsVector<real_t> & tau1U, real_t & tau1L) override
    {
        calls.push_back("computeBranchTangent");
        argUstar = Ustar; argLstar = Lstar; argPhi = phi1; argTangentU = tangentU0; argTangentL = tangentL0;
        tau1U = presetTau; tau1L = 0.0625;
        return presetTangent;
    }

    real_t foldTestFunction() const override { calls.push_back("foldTestFunction"); return 0.375; }
    const gsVector<real_t> & solutionUPrev() const override { calls.push_back("solutionUPrev"); return presetUPrev; }
    real_t solutionLPrev() const override { calls.push_back("solutionLPrev"); return 0.25; }
    real_t getLengthPrev() const override { calls.push_back("getLengthPrev"); return 0.125; }
    bool stepTaken() const override { calls.push_back("stepTaken"); return true; }
    index_t stabilityPrev() const override { calls.push_back("stabilityPrev"); return -1; }

    /// Names of the overridden members called since the last clear, in call order.
    mutable std::vector<std::string> calls;

    gsVector<real_t> argU, argUstar, argPhi, argTangentU;
    real_t argL, argLength, argIndicator, argLstar, argTangentL, argShift;
    bool argJacobian, argSwitchBranch, argTestPoint;

    bool presetBifurcation;
    index_t presetVerdict;
    BaseALM::branchTangent::type presetTangent;
    gsVector<real_t> presetU, presetV, presetTau, presetUPrev;
};

/// True when exactly one overridden member was called and it is \a name.
bool calledOnce(const RecordingLoadControl & rec, const std::string & name)
{
    return rec.calls.size() == 1 && rec.calls[0] == name;
}

/// True when the two vectors have the same size and identical entries. The
/// adapter copies or passes by reference, so equality is exact.
bool sameVector(const gsVector<real_t> & a, const gsVector<real_t> & b)
{
    return a.size() == b.size() && (a - b).norm() == 0;
}

/// A solver that implements only the pure virtuals of the interface, as
/// inert stubs. Every member is marked override, so a member renamed in the
/// interface is a compile error here; a pure virtual added to the interface is
/// a compile error where the class is instantiated, since it would be abstract;
/// printHistory and foldTestFunction keep the interface defaults.
class MinimalExplorationSolver : public gsALMExplorationSolver<real_t>
{
public:
    MinimalExplorationSolver() { m_U.setZero(2); }

    void setSolution(const gsVector<real_t> &, const real_t &) override { }
    void setPrevious(const gsVector<real_t> &, const real_t &) override { }
    void setLength(real_t) override { }
    void setIndicator(real_t) override { }
    const gsVector<real_t> & solutionU() const override { return m_U; }
    real_t solutionL() const override { return 0; }
    gsStatus step() override { return gsStatus::NotStarted; }
    index_t numIterations() const override { return 0; }
    index_t maxIterations() const override { return 0; }
    gsStatus computeStability() override { return gsStatus::NotStarted; }
    real_t indicator() const override { return 0; }
    index_t negatives() const override { return 0; }
    bool isBifurcation() override { return false; }
    singularPoint::type singularPointVerdict() const override { return singularPoint::NotTested; }
    gsStatus computeSingularPoint(const gsVector<real_t> &, const real_t &) override
    { return gsStatus::NotStarted; }
    const gsVector<real_t> & criticalMode() const override { return m_U; }
    bool compositeSingularPoint() const override { return false; }
    real_t perturbation() const override { return 0; }
    branchTangent::type computeBranchTangent(const gsVector<real_t> &, const real_t &,
                                             const gsVector<real_t> &, const gsVector<real_t> &,
                                             const real_t &, gsVector<real_t> &, real_t &) override
    { return branchTangent::ModeUnresolved; }

private:
    gsVector<real_t> m_U;
};

} // namespace

// Every interface member reaches the gsALMBase member it is documented to
// reach, exactly once, with the documented fixed arguments, and the result
// returned to the caller is the one the solver produced. The recording solver
// supplies values no other member returns, so a mis-wired forwarding (a
// neighbouring getter, an overload, a dropped result) changes the observable.
// singularPointVerdict is counted in adapter_maps_every_enumerator_to_its_namesake.
// Reference identity is checked for the two vector getters: the interface
// returns const gsVector<T>&, so the adapter must return the solver's own
// object, not a temporary or a copy.
// Observables are exact: the adapter copies or passes by reference and the
// preset values are exactly representable.
TEST(adapter_forwards_each_member_to_the_named_gsALMBase_call)
{
    AlmProblem prob = pitchforkProblem();
    RecordingLoadControl rec(prob.Jacobian, prob.ALResidual, prob.Force);
    gsALMExplorationAdapter<real_t> access(&rec);
    SolverInterface & solver = access;

    // Setters: the arguments arrive unchanged at the named member.
    gsVector<real_t> U(2), U2(2);
    U << 0.5, -1;
    U2 << -3, 0.125;
    solver.setSolution(U, 0.5);
    CHECK(calledOnce(rec, "setSolution"));
    CHECK(sameVector(U, rec.argU));
    CHECK_EQUAL(real_t(0.5), rec.argL);

    rec.calls.clear();
    solver.setPrevious(U2, 0.25);
    CHECK(calledOnce(rec, "setPrevious"));
    CHECK(sameVector(U2, rec.argU));
    CHECK_EQUAL(real_t(0.25), rec.argL);

    // gsALMBase has four setLength overloads, and the other three call the
    // one-argument one internally. Each is overridden in the recording solver
    // under its own name, so a forwarding to another overload fails calledOnce.
    rec.calls.clear();
    solver.setLength(real_t(0.03));
    CHECK(calledOnce(rec, "setLength"));
    CHECK_EQUAL(real_t(0.03), rec.argLength);

    rec.calls.clear();
    solver.setIndicator(-4);
    CHECK(calledOnce(rec, "setIndicator"));
    CHECK_EQUAL(real_t(-4), rec.argIndicator);

    // Getters: the preset answer of the named member comes back unchanged.
    rec.calls.clear();
    CHECK(&solver.solutionU() == &rec.presetU);
    CHECK(calledOnce(rec, "solutionU"));

    rec.calls.clear();
    CHECK_EQUAL(real_t(0.75), solver.solutionL());
    CHECK(calledOnce(rec, "solutionL"));

    rec.calls.clear();
    CHECK_EQUAL((int)gsStatus::NotConverged, (int)solver.step());
    CHECK(calledOnce(rec, "step"));

    rec.calls.clear();
    CHECK_EQUAL(7, solver.numIterations());
    CHECK(calledOnce(rec, "numIterations"));

    rec.calls.clear();
    CHECK_EQUAL(real_t(-2.5), solver.indicator());
    CHECK(calledOnce(rec, "indicator"));

    rec.calls.clear();
    CHECK_EQUAL(3, solver.negatives());
    CHECK(calledOnce(rec, "negatives"));

    rec.calls.clear();
    CHECK(&solver.criticalMode() == &rec.presetV);
    CHECK(calledOnce(rec, "solutionV"));

    rec.calls.clear();
    CHECK_EQUAL(real_t(0.375), solver.foldTestFunction());
    CHECK(calledOnce(rec, "foldTestFunction"));

    // Fixed arguments: the interface has no parameter for them, so the
    // adapter must supply the documented ones. The recorded flags start at
    // the opposite value so that an absent call cannot pass.
    rec.calls.clear();
    rec.argJacobian = false;
    rec.argShift = 0;
    CHECK_EQUAL((int)gsStatus::AssemblyError, (int)solver.computeStability());
    CHECK(calledOnce(rec, "computeStability"));
    CHECK_EQUAL(true, rec.argJacobian);
    CHECK_EQUAL(real_t(-1e2), rec.argShift);        // gsALMBase default shift

    rec.calls.clear();
    rec.argJacobian = false;
    rec.presetBifurcation = true;
    CHECK_EQUAL(true, solver.isBifurcation());
    CHECK(calledOnce(rec, "isBifurcation"));
    CHECK_EQUAL(true, rec.argJacobian);
    rec.calls.clear();
    rec.presetBifurcation = false;
    CHECK_EQUAL(false, solver.isBifurcation());
    CHECK(calledOnce(rec, "isBifurcation"));

    // computeSingularPoint: no branch switch, no recomputed Jacobian, no
    // re-classification (testPoint false). All three start at true.
    rec.calls.clear();
    rec.argSwitchBranch = rec.argJacobian = rec.argTestPoint = true;
    CHECK_EQUAL((int)gsStatus::OtherError, (int)solver.computeSingularPoint(U2, 0.9));
    CHECK(calledOnce(rec, "computeSingularPoint"));
    CHECK(sameVector(U2, rec.argU));
    CHECK_EQUAL(real_t(0.9), rec.argL);
    CHECK_EQUAL(false, rec.argSwitchBranch);
    CHECK_EQUAL(false, rec.argJacobian);
    CHECK_EQUAL(false, rec.argTestPoint);

    // computeBranchTangent: five inputs travel in, the two out-parameters of
    // the solver travel back into the caller's variables.
    gsVector<real_t> Ustar(2), phi(2), tU(2), tau1U(2);
    Ustar << 1, 2;
    phi   << -0.5, 4;
    tU    << 0.125, 8;
    tau1U << 11, 12;
    real_t tau1L = 13;
    rec.calls.clear();
    const SolverInterface::branchTangent::type outcome =
        solver.computeBranchTangent(Ustar, 1.25, phi, tU, 0.5, tau1U, tau1L);
    CHECK(calledOnce(rec, "computeBranchTangent"));
    CHECK(sameVector(Ustar, rec.argUstar));
    CHECK_EQUAL(real_t(1.25), rec.argLstar);
    CHECK(sameVector(phi, rec.argPhi));
    CHECK(sameVector(tU, rec.argTangentU));
    CHECK_EQUAL(real_t(0.5), rec.argTangentL);
    CHECK(sameVector(rec.presetTau, tau1U));
    CHECK_EQUAL(real_t(0.0625), tau1L);
    CHECK_EQUAL(std::string("Success"), interfaceTangentName(outcome));

    // Option reads are checked through state: options() is virtual but
    // recording it cannot show which key was read. A non-default value is set
    // on the wrapped solver and must come back through the interface; no other
    // gsALMBase virtual may be called on the way.
    rec.calls.clear();
    rec.options().setInt("MaxIter", 37);
    CHECK_EQUAL(37, solver.maxIterations());
    rec.options().setReal("Perturbation", real_t(2.5e3));
    CHECK_EQUAL(real_t(2.5e3), solver.perturbation());
    rec.options().setSwitch("SingularPointComposite", true);
    CHECK_EQUAL(true, solver.compositeSingularPoint());
    rec.options().setSwitch("SingularPointComposite", false);
    CHECK_EQUAL(false, solver.compositeSingularPoint());
    CHECK(rec.calls.empty());
}

// The adapter translates the verdict of gsALMBase (an index_t) and the outcome
// of computeBranchTangent into the enumerators of the interface by name, not by
// position. Each pair below is a namesake pair, written out by name, so the
// name comparison fails when the adapter maps an enumerator to a different one.
// A value outside the enum has no namesake and must make the adapter throw
// (GISMO_ERROR throws in every build type).
// What is caught where: an enumerator added to either enum without a case in
// the name functions is a compile error (-Wswitch region above); a changed
// numeric value is a compile error (static_assert); a wrong mapping in the
// adapter is a run-time failure here; a value that the adapter starts to map
// while the out-of-range probes below still expect a throw is a run-time
// failure. The throwing default prints an Error line to std::cerr, which is
// expected in the log.
TEST(adapter_maps_every_enumerator_to_its_namesake)
{
    AlmProblem prob = pitchforkProblem();
    RecordingLoadControl rec(prob.Jacobian, prob.ALResidual, prob.Force);
    gsALMExplorationAdapter<real_t> access(&rec);
    SolverInterface & solver = access;

    const std::pair<BaseALM::SPverdict::type, SolverInterface::singularPoint::type> verdicts[] =
    {
        { BaseALM::SPverdict::NotTested,  SolverInterface::singularPoint::NotTested  },
        { BaseALM::SPverdict::Unresolved, SolverInterface::singularPoint::Unresolved },
        { BaseALM::SPverdict::Limit,      SolverInterface::singularPoint::Limit      },
        { BaseALM::SPverdict::Branch,     SolverInterface::singularPoint::Branch     }
    };
    for (const auto & p : verdicts)
    {
        rec.presetVerdict = p.first;
        // The table pairs namesakes, and the adapter output equals the namesake.
        CHECK_EQUAL(baseVerdictName(p.first), interfaceVerdictName(p.second));
        rec.calls.clear();
        CHECK_EQUAL(interfaceVerdictName(p.second), interfaceVerdictName(solver.singularPointVerdict()));
        CHECK(calledOnce(rec, "singularPointVerdict"));
    }
    rec.presetVerdict = 2;
    CHECK_THROW(solver.singularPointVerdict(), std::runtime_error);
    rec.presetVerdict = -3;
    CHECK_THROW(solver.singularPointVerdict(), std::runtime_error);

    const std::pair<BaseALM::branchTangent::type, SolverInterface::branchTangent::type> tangents[] =
    {
        { BaseALM::branchTangent::Success,        SolverInterface::branchTangent::Success        },
        { BaseALM::branchTangent::TrivialBranch,  SolverInterface::branchTangent::TrivialBranch  },
        { BaseALM::branchTangent::ModeUnresolved, SolverInterface::branchTangent::ModeUnresolved },
        { BaseALM::branchTangent::Degenerate,     SolverInterface::branchTangent::Degenerate     },
        { BaseALM::branchTangent::AssemblyFailed, SolverInterface::branchTangent::AssemblyFailed }
    };
    gsVector<real_t> vec(2), tau1U(2);
    vec.setZero();
    real_t tau1L = 0;
    for (const auto & p : tangents)
    {
        rec.presetTangent = p.first;
        CHECK_EQUAL(baseTangentName(p.first), interfaceTangentName(p.second));
        CHECK_EQUAL(interfaceTangentName(p.second),
                    interfaceTangentName(solver.computeBranchTangent(vec, 0, vec, vec, 0, tau1U, tau1L)));
    }
    // 5 lies in the value range 0..7 of the enum (the smallest bit-field
    // holding 0..4 has three bits), so the cast is defined and yields a value
    // without namesake.
    rec.presetTangent = static_cast<BaseALM::branchTangent::type>(5);
    CHECK_THROW(solver.computeBranchTangent(vec, 0, vec, vec, 0, tau1U, tau1L), std::runtime_error);
}

// printHistory writes the seven values that the explorer's verbose output
// reports about the previous point, with these labels in this order, separated
// by ", ", with no leading prefix and no closing ".\n": the caller adds
// context. The preset values (|Uprev| = |(3,4)| = 5, 0.25, 0.125, true, -2.5, 3,
// -1) have at most three significant digits and are exact in binary, so they
// print identically at any stream precision of at least three in the default
// float format; the literal therefore pins labels, order, separators, the
// absent prefix and the absent suffix without depending on a precision
// default. The seven getters are called once each, in an unspecified order
// (the operands of one << chain are unsequenced before C++17), hence the set
// comparison on the call list.
TEST(adapter_printHistory_writes_the_seven_labelled_values_in_order)
{
    AlmProblem prob = pitchforkProblem();
    RecordingLoadControl rec(prob.Jacobian, prob.ALResidual, prob.Force);
    gsALMExplorationAdapter<real_t> access(&rec);
    SolverInterface & solver = access;

    std::ostringstream os;
    solver.printHistory(os);
    CHECK_EQUAL(std::string("|Uprev|=5, Lprev=0.25, lengthPrev=0.125, stepTaken=1, indicator=-2.5, negatives=3, stabilityPrev=-1"),
                os.str());

    std::vector<std::string> expected;
    expected.push_back("getLengthPrev");
    expected.push_back("indicator");
    expected.push_back("negatives");
    expected.push_back("solutionLPrev");
    expected.push_back("solutionUPrev");
    expected.push_back("stabilityPrev");
    expected.push_back("stepTaken");
    std::vector<std::string> sorted = rec.calls;
    std::sort(sorted.begin(), sorted.end());
    CHECK(expected == sorted);
}

// A solver that implements only the nineteen pure virtuals of the interface is
// a complete solver for the explorer: the class compiles (every member is
// marked override, so a member renamed in the interface is a compile error; the
// class is instantiated here, so a pure virtual added to the interface is a
// compile error too) and the explorer is constructed on it. The two optional
// members keep their defaults: no fold test function (NaN, the marker for
// "unavailable") and no history text. Construction calls no solver member; the
// option default read back shows that the constructor ran to its end.
TEST(solver_with_only_the_pure_virtuals_constructs_an_explorer)
{
    MinimalExplorationSolver minimal;
    gsALMExploration<real_t> expl(&minimal);
    CHECK_EQUAL(8, expl.options().getInt("MaxCurves"));

    const SolverInterface & solver = minimal;
    CHECK(math::isnan(solver.foldTestFunction()));
    std::ostringstream os;
    solver.printHistory(os);
    CHECK(os.str().empty());
}

} // SUITE(gsALMExploration_test)
