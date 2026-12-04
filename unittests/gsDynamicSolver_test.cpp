/** @file gsDynamicSolver_test.cpp

    @brief Regression recordings of gsDynamicNewmark<real_t,true> and gates of gsTimeDriver on a nonlinear 2-dof oscillator

    * Recording: integrates a fixed-dt trajectory and compares (t, |U|, |V|, |A|, Newton passes)
                 per step against reference arrays embedded in this file. Newton passes are
                 counted through the Jacobian op, which a gate checks equals numIterations().
                 Steps whose pass count changes under a scaling of the tolerances are marked
                 "boundary" and their pass count is not compared.
    * Stateful: the const step(t,dt,U,V,A) and the stateful step(dt) must agree bitwise.
    * Order: gsTimeDriver with rho_inf = 0.8 has observed order 2 in U and V (three-solution estimate).
    * Amplification: at omega*h = 1e4 the spectral radius of the one-step map of the driver is rho_inf,
                     and its characteristic polynomial approaches lambda (lambda + rho_inf)^3.
    * Failure: a step that fails (iteration limit, or an op returning false) leaves time and state
               unchanged, for gsTimeDriver and for the gsDynamicNewmark facade, and the next step is
               bitwise equal to that of a run that never failed.
    * Pure step: the pure step of gsTimeDriver equals the stateful step bitwise.
    * ExplicitEuler: on a linear problem the nonlinear branch with R = F - K U reproduces the linear branch.
    * Rigid body: gsTimeDriver on a unit-quaternion state (torque-free rigid body, gyroscopic force through
                  the damping force) conserves spatial angular momentum and kinetic energy to O(h^2).

    Setting the environment variable GSSA_STAGE0_PRINT prints the reference arrays as
    C++ initialisers to gsInfo and skips the comparison against the embedded references.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M.Verhelst
 **/

#include "gismo_unittest.h"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <gsStructuralAnalysis/src/gsDynamicSolvers/gsDynamicNewmark.h>
#include <gsStructuralAnalysis/src/gsDynamicSolvers/gsDynamicExplicitEuler.h>
#include <gsStructuralAnalysis/src/gsSolverDriver/gsTimeDriver.h>
#include "gsStage0Oscillator.h"

SUITE(gsDynamicSolver_test)
{

namespace
{

const index_t N = 50;
const real_t  dt = real_t(0.02);
const real_t  baseTol = real_t(1e-10);

struct Recording
{
    std::vector<double> t, nU, nV, nA;
    std::vector<int>    passes;
    bool                allSuccess;
};

gsVector<real_t> initialU() { gsVector<real_t> U(2); U << real_t(0.5), real_t(1.0); return U; }

template <class Solver>
void setOptions(Solver & solver, const real_t alpha, const real_t tolScale)
{
    gsOptionList & o = solver.options();
    o.setReal("alpha", alpha);
    o.setReal("delta", real_t(0.5));
    o.setReal("TolF", baseTol*tolScale);
    o.setReal("TolU", baseTol*tolScale);
    o.setInt("MaxIter", 100);
    o.setString("Solver", "SimplicialLDLT");
    o.setSwitch("Quasi", false);
    solver.setTimeStep(dt);
}

// Integrates N steps with the stateful step(dt). Tolerances are scaled by \a tolScale.
// Newton passes per step are the Jacobian-call increase; the residual-call increase must be passes+1.
Recording runTrajectory(const real_t alpha, const real_t tolScale)
{
    gsStage0Oscillator<real_t> osc;
    gsDynamicNewmark<real_t,true> solver(osc.massOp(), osc.dampingOp(), osc.jacobianOp(), osc.residualOp());
    setOptions(solver, alpha, tolScale);

    const gsVector<real_t> U0 = initialU();
    const gsVector<real_t> V0 = gsVector<real_t>::Zero(2);
    solver.setU(U0);
    solver.setV(V0);
    solver.setA(osc.initialAcceleration(U0, V0, 0));

    Recording rec;
    rec.allSuccess = true;
    for (index_t k = 0; k < N; ++k)
    {
        osc.resetCounters();
        const gsStatus status = solver.step();
        CHECK(status == gsStatus::Success);
        if (status != gsStatus::Success)
        {
            rec.allSuccess = false;
            break;
        }
        CHECK_EQUAL(osc.jacobianCalls + 1, osc.residualCalls);
        rec.t.push_back(double(solver.time()));
        rec.nU.push_back(double(solver.solutionU().norm()));
        rec.nV.push_back(double(solver.solutionV().norm()));
        rec.nA.push_back(double(solver.solutionA().norm()));
        rec.passes.push_back(int(osc.jacobianCalls));
    }
    return rec;
}

// Boundary flag per step: pass count differs between any two of the runs.
std::vector<int> boundaryFlags(const Recording & a, const Recording & b, const Recording & c)
{
    std::vector<int> flag(a.passes.size(), 0);
    for (size_t k = 0; k < flag.size(); ++k)
        flag[k] = (a.passes[k] != b.passes[k]) || (a.passes[k] != c.passes[k]) || (b.passes[k] != c.passes[k]);
    return flag;
}

template <class V>
void printArray(const char * type, const char * name, const V & v, const char * fmt)
{
    gsInfo << "static const " << type << " " << name << "[] = {\n";
    char buf[64];
    for (size_t k = 0; k < v.size(); ++k)
    {
        std::snprintf(buf, sizeof(buf), fmt, v[k]);
        gsInfo << buf << (k+1 < v.size() ? "," : "") << ((k+1)%5==0 || k+1==v.size() ? "\n" : " ");
    }
    gsInfo << "};\n";
}

// Reference recordings of gsDynamicNewmark<double,true> on gsStage0Oscillator, nominal run
// (alpha 0.25, delta 0.5, TolF = TolU = 1e-10, SimplicialLDLT, dt 0.02, N 50 steps).
// Oscillator: m1 = m2 = 1, k = 1, k3 = 10, c = 0.05, F0 = 1, omega = 2; U0 = (0.5, 1), V0 = 0,
// A0 = initialAcceleration(U0, V0, 0). Boundary flags come from runs with both tolerances scaled by 0.7 and 1.4.
// Generated on 2026-10-03 (gsStructuralAnalysis b5ec853) by
//   GSSA_STAGE0_PRINT=1 OMP_NUM_THREADS=1 bin/unittests gsDynamicSolver_test
static const double refT[] = {
0.02, 0.040000000000000001, 0.059999999999999998, 0.080000000000000002, 0.10000000000000001,
0.12000000000000001, 0.14000000000000001, 0.16, 0.17999999999999999, 0.19999999999999998,
0.21999999999999997, 0.23999999999999996, 0.25999999999999995, 0.27999999999999997, 0.29999999999999999,
0.32000000000000001, 0.34000000000000002, 0.36000000000000004, 0.38000000000000006, 0.40000000000000008,
0.4200000000000001, 0.44000000000000011, 0.46000000000000013, 0.48000000000000015, 0.50000000000000011,
0.52000000000000013, 0.54000000000000015, 0.56000000000000016, 0.58000000000000018, 0.6000000000000002,
0.62000000000000022, 0.64000000000000024, 0.66000000000000025, 0.68000000000000027, 0.70000000000000029,
0.72000000000000031, 0.74000000000000032, 0.76000000000000034, 0.78000000000000036, 0.80000000000000038,
0.8200000000000004, 0.84000000000000041, 0.86000000000000043, 0.88000000000000045, 0.90000000000000047,
0.92000000000000048, 0.9400000000000005, 0.96000000000000052, 0.98000000000000054, 1.0000000000000004
};
static const double refNormU[] = {
1.1177248124958392, 1.116805382231566, 1.1152924843025553, 1.1132040302392541, 1.1105589400191227,
1.1073770119318247, 1.1036787828791961, 1.099485383158842, 1.0948183898007295, 1.0896996823601732,
1.0841513047391289, 1.0781953361399619, 1.0718537736867157, 1.0651484286158386, 1.0581008372786564,
1.0507321875463864, 1.0430632605954337, 1.035114387500607, 1.0269054195947158, 1.0184557111761512,
1.0097841128665699, 1.0009089737381685, 0.99184815023911344, 0.98261901993771561, 0.97323849816969299,
0.9637230557957277, 0.9540887364452717, 0.94435117182432049, 0.93452559388756906, 0.92462684290822172,
0.91466937071252741, 0.90466723857333009, 0.89463410947172328, 0.88458323463409949, 0.87452743443076186,
0.86447907388041578, 0.85445003314193591, 0.84445167349132555, 0.8344947993788856, 0.82458961724081681,
0.8147456918025322, 0.80497190065961277, 0.79527638795823208, 0.78566651802137788, 0.776148829781387,
0.76672899288381802, 0.75741176632280993, 0.74820096045366202, 0.73909940320399758, 0.7301089112697875
};
static const double refNormV[] = {
0.034553514612398292, 0.068157806625341405, 0.10070417561973762, 0.13209249051264163, 0.16223304848756984,
0.19104814161270156, 0.21847329057199125, 0.24445811927486294, 0.26896685857180952, 0.29197848116020797,
0.31348648240883353, 0.33349833279809737, 0.35203463666025864, 0.36912803875777012, 0.38482192494390799,
0.39916896580516242, 0.41222955296800212, 0.4240701768916938, 0.43476179271301413, 0.44437821730525645,
0.45299459639324169, 0.46068597553440321, 0.46752600321621102, 0.47358578839757393, 0.47893292869345938,
0.48363071922574302, 0.48773754610451353, 0.49130646273694428, 0.49438494186440579, 0.49701479157687867,
0.49923221970280357, 0.50106802804507033, 0.50254791600644588, 0.50369287224151948, 0.50451963304978065,
0.50504118719288915, 0.50526730853945789, 0.50520510024073073, 0.50485953683113005, 0.50423399353778187,
0.50333075499377011, 0.50215149832442363, 0.50069774808673395, 0.49897130269315537, 0.49697463367771083,
0.49471126042765901, 0.49218610379416156, 0.48940582231406754, 0.48637913463745192, 0.48311713118375166
};
static const double refNormA[] = {
1.705352734995889, 1.6550984755958096, 1.5996589414201623, 1.5395869110111549, 1.4755552434594557,
1.4083437244540742, 1.3388243860682882, 1.2679458047556618, 1.1967166126364515, 1.1261880333726946,
1.0574346548256166, 0.99153189662372387, 0.929527849249284, 0.87240668861167825, 0.82104134326768918,
0.77613537833138668, 0.73815876941327985, 0.70728869271969663, 0.68337172834974391, 0.66592347957574483,
0.65417286324261126, 0.64714406163122817, 0.64375703991816746, 0.64292424419582572, 0.64362691305220787,
0.64496428128063521, 0.64617732939984318, 0.64665314590469369, 0.64591683253438503, 0.64361676348204511,
0.63950728419725633, 0.63343136583473936, 0.62530457801292716, 0.61510100032848714, 0.60284126397130178,
0.58858269422535614, 0.57241143171614772, 0.554436391392786, 0.53478494186274017, 0.51360023790183684,
0.4910402105212423, 0.46727831429990691, 0.44250625906411695, 0.41693912490697177, 0.39082348851837284,
0.36444947417061224, 0.33816793205604484, 0.31241403438407861, 0.28773786955330061, 0.26483966587883945
};
static const int refPasses[] = {
3, 3, 3, 3, 3,
3, 3, 3, 3, 3,
3, 3, 3, 3, 3,
3, 3, 3, 3, 3,
3, 3, 3, 3, 3,
3, 3, 3, 3, 3,
3, 3, 3, 3, 3,
3, 3, 3, 3, 3,
3, 3, 3, 3, 3,
3, 3, 3, 3, 3
};
static const int refBoundary[] = {
0, 0, 0, 0, 0,
0, 0, 0, 0, 0,
0, 0, 0, 0, 0,
0, 0, 0, 0, 0,
0, 0, 0, 0, 0,
0, 0, 0, 0, 0,
0, 0, 0, 0, 0,
0, 0, 0, 0, 0,
0, 0, 0, 0, 0,
0, 0, 0, 0, 0
};

template <class T, size_t n>
size_t length(const T (&)[n]) { return n; }

} // anonymous namespace

TEST(newmark_nonlinear_oscillator_recording)
{
    UNITTEST_TIME_CONSTRAINT(1000);

    const bool generate = (std::getenv("GSSA_STAGE0_PRINT") != NULL);
    const real_t alpha = real_t(0.25);

    const Recording nominal = runTrajectory(alpha, real_t(1));
    CHECK(nominal.allSuccess);
    CHECK_EQUAL(N, index_t(nominal.passes.size()));
    if (nominal.passes.size() != size_t(N))
        return;

    std::vector<int> flags;
    if (generate)
    {
        const Recording lo = runTrajectory(alpha, real_t(0.7));
        const Recording hi = runTrajectory(alpha, real_t(1.4));
        CHECK(lo.allSuccess && hi.allSuccess);
        CHECK_EQUAL(N, index_t(lo.passes.size()));
        CHECK_EQUAL(N, index_t(hi.passes.size()));
        if (lo.passes.size() != size_t(N) || hi.passes.size() != size_t(N))
            return;
        flags = boundaryFlags(lo, nominal, hi);

        gsInfo << "// REFERENCES-GENERATED-BEGIN\n";
        printArray("double", "refT", nominal.t, "%.17g");
        printArray("double", "refNormU", nominal.nU, "%.17g");
        printArray("double", "refNormV", nominal.nV, "%.17g");
        printArray("double", "refNormA", nominal.nA, "%.17g");
        printArray("int", "refPasses", nominal.passes, "%d");
        printArray("int", "refBoundary", flags, "%d");
        gsInfo << "// REFERENCES-GENERATED-END\n";
    }
    else
    {
        CHECK_EQUAL(size_t(N), length(refT));
        CHECK_EQUAL(size_t(N), length(refNormU));
        CHECK_EQUAL(size_t(N), length(refNormV));
        CHECK_EQUAL(size_t(N), length(refNormA));
        CHECK_EQUAL(size_t(N), length(refPasses));
        CHECK_EQUAL(size_t(N), length(refBoundary));
        if (length(refT) != size_t(N) || length(refNormU) != size_t(N) || length(refNormV) != size_t(N) ||
            length(refNormA) != size_t(N) || length(refPasses) != size_t(N) || length(refBoundary) != size_t(N))
            return;

        flags.assign(refBoundary, refBoundary + N);
        for (index_t k = 0; k < N; ++k)
        {
            CHECK(std::abs(nominal.t[k]  - refT[k])     <= 1e-14*std::abs(refT[k]));
            CHECK(std::abs(nominal.nU[k] - refNormU[k]) <= 1e-8*std::abs(refNormU[k]));
            CHECK(std::abs(nominal.nV[k] - refNormV[k]) <= 1e-8*std::abs(refNormV[k]));
            CHECK(std::abs(nominal.nA[k] - refNormA[k]) <= 1e-8*std::abs(refNormA[k]));
            if (!refBoundary[k])
                CHECK_EQUAL(refPasses[k], nominal.passes[k]);
        }
    }

    index_t nBoundary = 0, nNonlinear = 0;
    for (index_t k = 0; k < N; ++k)
    {
        nBoundary  += flags[k];
        nNonlinear += (nominal.passes[k] >= 3);
    }
    CHECK(5*(N - nBoundary) >= 4*N);
    CHECK(5*nNonlinear >= 4*N);
}

// Two gsDynamicNewmark<real_t,true> solvers with identical options take N = 50 steps
// of dt = 0.02 from the same initial state, one through the stateful step(dt) and one
// through the const step(t,dt,U,V,A). Both run the same arithmetic in the same order,
// so U, V, A and the time must agree bitwise after every step. The reference is the
// stateful run itself, hence no tolerance.
TEST(newmark_const_step_matches_stateful_step_bitwise)
{
    UNITTEST_TIME_CONSTRAINT(1000);

    // Each solver owns its oscillator: the operators capture the oscillator, which
    // holds the call counters, so the two runs share no state. setOptions selects
    // alpha (beta) = 0.25 and delta (gamma) = 0.5, the average-acceleration Newmark
    // scheme, with TolF = TolU = 1e-10, MaxIter 100 and SimplicialLDLT.
    gsStage0Oscillator<real_t> oscA, oscB;
    gsDynamicNewmark<real_t,true> stateful(oscA.massOp(), oscA.dampingOp(), oscA.jacobianOp(), oscA.residualOp());
    gsDynamicNewmark<real_t,true> constant(oscB.massOp(), oscB.dampingOp(), oscB.jacobianOp(), oscB.residualOp());
    setOptions(stateful, real_t(0.25), real_t(1));
    setOptions(constant, real_t(0.25), real_t(1));

    // Initial state U0 = (0.5, 1), V0 = 0 and the acceleration A0 consistent with
    // the equation of motion at t = 0. The stateful solver is seeded with it; the
    // const step works on its own copies U, V, A and t.
    const gsVector<real_t> U0 = initialU();
    const gsVector<real_t> V0 = gsVector<real_t>::Zero(2);
    const gsVector<real_t> A0 = oscA.initialAcceleration(U0, V0, 0);
    stateful.setU(U0);
    stateful.setV(V0);
    stateful.setA(A0);

    gsVector<real_t> U = U0, V = V0, A = A0;
    real_t t = 0;
    // Both steps must succeed; the static_cast to const selects the const overload.
    // The three vectors are compared entry by entry with ==, and the loop stops at
    // the first difference.
    for (index_t k = 0; k < N; ++k)
    {
        const gsStatus s1 = stateful.step(dt);
        const gsStatus s2 = static_cast<const gsDynamicNewmark<real_t,true> &>(constant).step(t, dt, U, V, A);
        t += dt;
        CHECK(s1 == gsStatus::Success);
        CHECK(s2 == gsStatus::Success);
        if (s1 != gsStatus::Success || s2 != gsStatus::Success)
            break;
        bool equal = true;
        for (index_t i = 0; i < 2; ++i)
            equal = equal && (stateful.solutionU()(i) == U(i)) && (stateful.solutionV()(i) == V(i))
                          && (stateful.solutionA()(i) == A(i));
        CHECK(equal);
        if (!equal)
            break;
    }
    // The stateful time is accumulated as m_time += dt; summing t += dt in the same
    // order makes the two times bitwise equal.
    CHECK(stateful.time() == t);
}

// ---- gsTimeDriver and facade gates: order, amplification, failure, pure step ----
//
// The oscillator of the recordings above is integrated with the generalized-alpha driver
// gsTimeDriver; its time-stepping properties are checked against analytic limits (order,
// high-frequency amplification) and against runs that never failed or never used the pure step.

namespace
{

typedef gsStructuralAnalysisOps<real_t> Ops;

// 1-dof linear undamped oscillator m u'' + k u = 0 with the op interface of gsStage0Oscillator
struct LinearSdof
{
    real_t m, k;
    index_t jacobianCalls, residualCalls;

    LinearSdof() : m(1), k(1), jacobianCalls(0), residualCalls(0) {}
    LinearSdof(const LinearSdof &) = delete;
    LinearSdof & operator=(const LinearSdof &) = delete;

    void resetCounters() { jacobianCalls = 0; residualCalls = 0; }

    static gsSparseMatrix<real_t> oneByOne(const real_t v)
    {
        gsSparseMatrix<real_t> A(1,1);
        A.insert(0,0) = v;
        A.makeCompressed();
        return A;
    }

    Ops::Mass_t massOp()
    { return [this](gsSparseMatrix<real_t> & M) { M = oneByOne(m); return true; }; }
    Ops::Damping_t dampingOp()
    { return [](const gsVector<real_t> &, gsSparseMatrix<real_t> & C) { C = oneByOne(0); return true; }; }
    Ops::Jacobian_t jacobianOp()
    { return [this](const gsVector<real_t> &, gsSparseMatrix<real_t> & K)
      { ++jacobianCalls; K = oneByOne(k); return true; }; }
    Ops::TResidual_t residualOp()
    { return [this](const gsVector<real_t> & u, const real_t, gsVector<real_t> & R)
      { ++residualCalls; R.resize(1); R(0) = -k*u(0); return true; }; }
};

// Oscillator, vector state space, dynamic problem and driver. The member order is the
// construction order: the driver holds references to the problem and the space.
// While failArmed is set, the second residual evaluation after arming reports failure.
template <class Osc>
struct DriverRig
{
    Osc osc;
    gsVectorStateSpace<real_t> S;
    gsDynamicProblem<real_t> P;
    gsTimeDriver<real_t> drv;
    Ops::TResidual_t resOp;
    Ops::Jacobian_t jacOp;
    Ops::Mass_t massOp;
    Ops::Damping_t dampOp;
    bool failArmed;
    index_t failEvals;

    explicit DriverRig(const gsVector<real_t> & U0)
    : osc(), S(U0), P(), drv(P, S), failArmed(false), failEvals(0)
    {
        resOp  = osc.residualOp();
        jacOp  = osc.jacobianOp();
        massOp = osc.massOp();
        dampOp = osc.dampingOp();
        P.residual = [this](real_t t, gsVector<real_t> & R, gsEvalMode) -> bool
        {
            if (failArmed && ++failEvals == 2)
                return false;
            return resOp(S.working(), t, R);
        };
        P.jacobian = [this](real_t, gsSparseMatrix<real_t> & K) { return jacOp(S.working(), K); };
        P.mass     = [this](real_t, gsSparseMatrix<real_t> & M) { return massOp(M); };
        P.damping  = [this](real_t, const gsVector<real_t> &, gsSparseMatrix<real_t> & C) { return dampOp(S.working(), C); };
    }

    void armFailure() { failArmed = true; failEvals = 0; }
    void disarmFailure() { failArmed = false; }
};

typedef DriverRig<gsStage0Oscillator<real_t> > StageRig;

// Driver for the 2-dof oscillator at initialU(), V0 = 0 and the consistent A0, with the
// gate of the recordings
void prepareStageRig(StageRig & rig, const real_t rho)
{
    const gsVector<real_t> V0 = gsVector<real_t>::Zero(2);
    rig.drv.setRhoInf(rho);
    rig.drv.setTest(gsTimeDriver<real_t>::makeNewmarkGate(baseTol, baseTol, 100));
    rig.drv.setVelocity(V0);
    rig.drv.setAcceleration(rig.osc.initialAcceleration(initialU(), V0, 0));
    CHECK(rig.drv.setup());
}

// ---- order ----

struct OrderOutcome
{
    bool ok;
    real_t pU, pV, eU, eV;
    OrderOutcome() : ok(false), pU(0), pV(0), eU(0), eV(0) {}
};

// Integrates to T = 1 with h = 0.02, 0.01, 0.005 and compares the three solutions at the 50
// common levels k*0.02. With e(h) = max_k |u_h - u_{h/2}| the observed order is log2(e(h)/e(h/2)),
// which needs no exact solution. eU, eV are the errors e(0.01) of the finer pair.
template <class Configure>
OrderOutcome observedOrder(Configure configure)
{
    const index_t levels = 50;
    const real_t hs[3] = { real_t(0.02), real_t(0.01), real_t(0.005) };
    std::vector<gsVector<real_t> > Us[3], Vs[3];
    OrderOutcome out;
    for (index_t r = 0; r < 3; ++r)
    {
        StageRig rig(initialU());
        configure(rig.drv);
        rig.drv.setTest(gsTimeDriver<real_t>::makeNewmarkGate(real_t(1e-12), real_t(1e-12), 50));
        const gsVector<real_t> V0 = gsVector<real_t>::Zero(2);
        rig.drv.setVelocity(V0);
        rig.drv.setAcceleration(rig.osc.initialAcceleration(initialU(), V0, 0));
        CHECK(rig.drv.setup());
        const index_t stride = index_t(1) << r;
        for (index_t k = 1; k <= levels*stride; ++k)
        {
            const gsStatus st = rig.drv.step(hs[r]);
            CHECK(st == gsStatus::Success);
            if (st != gsStatus::Success)
                return out;
            if (k % stride == 0)
            {
                Us[r].push_back(rig.S.committed());
                Vs[r].push_back(rig.drv.velocity());
            }
        }
    }
    real_t eU[2] = { 0, 0 }, eV[2] = { 0, 0 };
    for (index_t p = 0; p < 2; ++p)
        for (index_t j = 0; j < levels; ++j)
        {
            eU[p] = (std::max)(eU[p], (Us[p][j] - Us[p+1][j]).cwiseAbs().maxCoeff());
            eV[p] = (std::max)(eV[p], (Vs[p][j] - Vs[p+1][j]).cwiseAbs().maxCoeff());
        }
    out.ok = true;
    out.pU = std::log(eU[0]/eU[1])/std::log(real_t(2));
    out.pV = std::log(eV[0]/eV[1])/std::log(real_t(2));
    out.eU = eU[1];
    out.eV = eV[1];
    return out;
}

void checkObservedOrder(const OrderOutcome & o)
{
    CHECK(o.ok);
    if (!o.ok)
        return;
    CHECK(o.pU >= real_t(1.8) && o.pU <= real_t(2.5));
    CHECK(o.pV >= real_t(1.8) && o.pV <= real_t(2.5));
    CHECK(o.eU >= real_t(1e-9));
    CHECK(o.eV >= real_t(1e-9));
}

// ---- amplification ----

struct AmplificationMetrics
{
    bool ok;
    real_t radius, radiusDeviation, dev1, dev2, dev3, dev4;
    AmplificationMetrics() : ok(false), radius(0), radiusDeviation(0), dev1(0), dev2(0), dev3(0), dev4(0) {}
};

// One-step map of the driver on the state (U, V, A, Abar) for k = 1e8, m = 1, h = 1 (omega*h = 1e4),
// assembled from four pure steps on independent columns: Map = Y X^{-1}. With h = 1 the state
// is the dimensionless (U, hV, h^2 A, h^2 Abar) and the map is O(1). configure(drv) sets the
// scheme parameters; adjustColumn(A, Abar) may alter a column's input accelerations. Returns
// the spectral radius and the deviations of the characteristic-polynomial invariants of the
// map from those of lambda (lambda + rho)^3.
template <class Configure, class AdjustColumn>
AmplificationMetrics amplificationMetrics(const real_t rho, Configure configure, AdjustColumn adjustColumn)
{
    AmplificationMetrics m;
    gsVector<real_t> U0(1);
    U0 << real_t(1);
    DriverRig<LinearSdof> rig(U0);
    rig.osc.k = real_t(1e8);
    configure(rig.drv);
    rig.drv.setTest(gsTimeDriver<real_t>::makeNewmarkGate(real_t(1e-12), real_t(1e-12), 20));
    CHECK(rig.drv.setup());

    gsMatrix<real_t> X(4,4), Y(4,4);
    X << real_t(1),    real_t(0.2),  real_t(-0.1), real_t(0.3),
         real_t(0.3),  real_t(1),    real_t(0.5),  real_t(-0.4),
         real_t(-0.2), real_t(0.4),  real_t(1),    real_t(0.2),
         real_t(0.1),  real_t(-0.3), real_t(0.25), real_t(1);
    for (index_t j = 0; j < 4; ++j)
    {
        gsVector<real_t> U(1), V(1), A(1), Ab(1);
        U << X(0,j); V << X(1,j); A << X(2,j); Ab << X(3,j);
        adjustColumn(A, Ab);
        const gsStatus st = rig.drv.step(real_t(0), real_t(1), U, V, A, Ab);
        CHECK(st == gsStatus::Success);
        if (st != gsStatus::Success)
            return m;
        Y(0,j) = U(0); Y(1,j) = V(0); Y(2,j) = A(0); Y(3,j) = Ab(0);
    }
    const gsMatrix<real_t> Map = Y * X.inverse();

    gsMatrix<real_t>::EigenSolver es(Map);
    for (index_t i = 0; i < 4; ++i)
        m.radius = (std::max)(m.radius, real_t(std::abs(es.eigenvalues()(i))));
    m.radiusDeviation = std::abs(m.radius - rho);

    // Newton's identities: e_j are the elementary symmetric functions of the eigenvalues
    const gsMatrix<real_t> Map2 = Map*Map;
    const gsMatrix<real_t> Map3 = Map2*Map;
    const real_t t1 = Map.trace(), t2 = Map2.trace(), t3 = Map3.trace();
    const real_t e1 = t1;
    const real_t e2 = (t1*t1 - t2)/2;
    const real_t e3 = (t1*t1*t1 - 3*t1*t2 + 2*t3)/6;
    const real_t e4 = Map.determinant();
    m.dev1 = std::abs(e1 + 3*rho);
    m.dev2 = std::abs(e2 - 3*rho*rho);
    m.dev3 = std::abs(e3 + rho*rho*rho);
    m.dev4 = std::abs(e4);
    m.ok = true;
    return m;
}

void checkAmplification(const AmplificationMetrics & m)
{
    CHECK(m.ok);
    if (!m.ok)
        return;
    CHECK(m.radiusDeviation <= real_t(1e-2));
    CHECK(m.dev1 <= real_t(1e-5));
    CHECK(m.dev2 <= real_t(1e-5));
    CHECK(m.dev3 <= real_t(1e-5));
    CHECK(m.dev4 <= real_t(1e-5));
}

// ---- failure ----

struct FailureOutcome
{
    gsStatus iterationLimit, opFalse;
    index_t  iterationsAfterLimit;
    FailureOutcome() : iterationLimit(gsStatus::NotStarted), opFalse(gsStatus::NotStarted), iterationsAfterLimit(-2) {}
};

// Two failed steps of a driver that has taken three accepted steps at rho_inf = 0.8 (so that
// Abar differs from A): an iteration-limit failure and a residual op that fails at its second
// evaluation. stepFn(rig, dt) takes the stateful step. After each failure time, U, V, A, Abar
// are bitwise unchanged, and the step after disarming the failure is bitwise that of a driver
// that never failed.
template <class StepFn>
FailureOutcome timeDriverFailureCheck(StepFn stepFn)
{
    FailureOutcome out;
    for (index_t mode = 0; mode < 2; ++mode)
    {
        StageRig rig(initialU()), ref(initialU());
        prepareStageRig(rig, real_t(0.8));
        prepareStageRig(ref, real_t(0.8));
        for (index_t k = 0; k < 3; ++k)
        {
            CHECK(stepFn(rig, dt) == gsStatus::Success);
            CHECK(ref.drv.step(dt) == gsStatus::Success);
        }
        const real_t t0 = rig.drv.time();
        const gsVector<real_t> U0 = rig.S.committed(), V0 = rig.drv.velocity(),
                               A0 = rig.drv.acceleration(), Ab0 = rig.drv.algorithmicAcceleration();

        if (mode == 0)
        {
            rig.drv.setTest(gsTimeDriver<real_t>::makeNewmarkGate(real_t(1e-14), real_t(1e-14), 1));
            CHECK(rig.drv.setup());
        }
        else
            rig.armFailure();

        const gsStatus st = stepFn(rig, dt);
        if (mode == 0)
        {
            out.iterationLimit = st;
            out.iterationsAfterLimit = rig.drv.numIterations();
            CHECK(st == gsStatus::NotConverged);
            CHECK(rig.drv.report().failedOp == gsDriverOp::None);
            CHECK_EQUAL(index_t(1), rig.drv.numIterations());
        }
        else
        {
            out.opFalse = st;
            CHECK(st == gsStatus::AssemblyError);
            CHECK(rig.drv.report().failedOp == gsDriverOp::Residual);
            CHECK_EQUAL(index_t(1), rig.drv.report().iteration);
        }
        CHECK(rig.drv.time() == t0);
        CHECK(rig.S.committed() == U0);
        CHECK(rig.S.working() == rig.S.committed());
        CHECK(rig.drv.velocity() == V0);
        CHECK(rig.drv.acceleration() == A0);
        CHECK(rig.drv.algorithmicAcceleration() == Ab0);

        if (mode == 0)
        {
            rig.drv.setTest(gsTimeDriver<real_t>::makeNewmarkGate(baseTol, baseTol, 100));
            CHECK(rig.drv.setup());
        }
        else
            rig.disarmFailure();

        CHECK(stepFn(rig, dt) == gsStatus::Success);
        CHECK(ref.drv.step(dt) == gsStatus::Success);
        CHECK(rig.drv.time() == ref.drv.time());
        CHECK(rig.S.committed() == ref.S.committed());
        CHECK(rig.drv.velocity() == ref.drv.velocity());
        CHECK(rig.drv.acceleration() == ref.drv.acceleration());
        CHECK(rig.drv.algorithmicAcceleration() == ref.drv.algorithmicAcceleration());
    }
    return out;
}

// A pure step whose residual op fails mid-iteration reports the failure and leaves the caller's
// vectors and the driver's own state untouched.
void checkPureStepFailureLeavesArguments()
{
    StageRig rig(initialU());
    prepareStageRig(rig, real_t(0.8));
    for (index_t k = 0; k < 3; ++k)
        CHECK(rig.drv.step(dt) == gsStatus::Success);
    const real_t t0 = rig.drv.time();
    const gsVector<real_t> Us = rig.S.committed(), Vs = rig.drv.velocity(),
                           As = rig.drv.acceleration(), Abs = rig.drv.algorithmicAcceleration();

    gsVector<real_t> U = Us, V = Vs, A = As, Ab = Abs;
    gsSolverReport rep;
    rig.armFailure();
    const gsStatus st = rig.drv.step(t0, dt, U, V, A, Ab, &rep);
    CHECK(st == gsStatus::AssemblyError);
    CHECK(rep.status == gsStatus::AssemblyError);
    CHECK(rep.failedOp == gsDriverOp::Residual);
    CHECK_EQUAL(index_t(1), rep.iteration);
    CHECK(U == Us && V == Vs && A == As && Ab == Abs);
    CHECK(rig.drv.time() == t0);
    CHECK(rig.drv.velocity() == Vs && rig.drv.acceleration() == As && rig.drv.algorithmicAcceleration() == Abs);
}

struct NewmarkFailureOutcome
{
    gsStatus iterationLimit, opFalse;
    index_t  iterationsAfterLimit;
    NewmarkFailureOutcome() : iterationLimit(gsStatus::NotStarted), opFalse(gsStatus::NotStarted), iterationsAfterLimit(-2) {}
};

// The same two failures through gsDynamicBase::step(dt) of a Newmark solver that has taken
// three accepted steps; the reference never fails. On every successful step numIterations()
// is the number of Jacobian evaluations, i.e. the Newton updates.
template <class Solver>
NewmarkFailureOutcome newmarkFailureCheck()
{
    NewmarkFailureOutcome out;
    for (index_t mode = 0; mode < 2; ++mode)
    {
        gsStage0Oscillator<real_t> osc, oscRef;
        bool armed = false;
        index_t evals = 0;
        const Ops::TResidual_t inner = osc.residualOp();
        Ops::TResidual_t resOp = [&armed, &evals, &inner](const gsVector<real_t> & u, const real_t t, gsVector<real_t> & R) -> bool
        {
            if (armed && ++evals == 2)
                return false;
            return inner(u, t, R);
        };
        Ops::Mass_t massOp = osc.massOp();
        Ops::Damping_t dampOp = osc.dampingOp();
        Ops::Jacobian_t jacOp = osc.jacobianOp();
        Solver solver(massOp, dampOp, jacOp, resOp);
        gsDynamicNewmark<real_t,true> ref(oscRef.massOp(), oscRef.dampingOp(), oscRef.jacobianOp(), oscRef.residualOp());
        setOptions(solver, real_t(0.25), real_t(1));
        setOptions(ref, real_t(0.25), real_t(1));

        const gsVector<real_t> U0 = initialU();
        const gsVector<real_t> V0 = gsVector<real_t>::Zero(2);
        const gsVector<real_t> A0 = osc.initialAcceleration(U0, V0, 0);
        solver.setU(U0); solver.setV(V0); solver.setA(A0);
        ref.setU(U0); ref.setV(V0); ref.setA(A0);

        for (index_t k = 0; k < 3; ++k)
        {
            osc.resetCounters();
            oscRef.resetCounters();
            CHECK(solver.step(dt) == gsStatus::Success);
            CHECK(ref.step(dt) == gsStatus::Success);
            CHECK_EQUAL(osc.jacobianCalls, solver.numIterations());
            CHECK_EQUAL(oscRef.jacobianCalls, ref.numIterations());
        }
        const real_t t0 = solver.time();
        const gsVector<real_t> Us = solver.solutionU(), Vs = solver.solutionV(), As = solver.solutionA();

        if (mode == 0)
        {
            gsOptionList & o = solver.options();
            o.setReal("TolF", real_t(1e-14));
            o.setReal("TolU", real_t(1e-14));
            o.setInt("MaxIter", 1);
        }
        else
        {
            armed = true;
            evals = 0;
        }

        const gsStatus st = solver.step(dt);
        if (mode == 0)
        {
            out.iterationLimit = st;
            out.iterationsAfterLimit = solver.numIterations();
            CHECK(st == gsStatus::NotConverged);
            CHECK_EQUAL(index_t(1), solver.numIterations());
        }
        else
        {
            out.opFalse = st;
            CHECK(st == gsStatus::AssemblyError);
        }
        CHECK(solver.time() == t0);
        CHECK(solver.solutionU() == Us);
        CHECK(solver.solutionV() == Vs);
        CHECK(solver.solutionA() == As);

        if (mode == 0)
        {
            gsOptionList & o = solver.options();
            o.setReal("TolF", baseTol);
            o.setReal("TolU", baseTol);
            o.setInt("MaxIter", 100);
        }
        else
            armed = false;

        osc.resetCounters();
        oscRef.resetCounters();
        CHECK(solver.step(dt) == gsStatus::Success);
        CHECK(ref.step(dt) == gsStatus::Success);
        CHECK_EQUAL(osc.jacobianCalls, solver.numIterations());
        CHECK(solver.time() == ref.time());
        CHECK(solver.solutionU() == ref.solutionU());
        CHECK(solver.solutionV() == ref.solutionV());
        CHECK(solver.solutionA() == ref.solutionA());
    }
    return out;
}

// ---- pure step ----

// nsteps steps at rho_inf = 0.8, each taken once by the pure step (on copies, after
// prepare(U, V, A, Abar)) and once by the stateful step. The pure step leaves the shared space at
// the new point, so the space is given back its start state first when reimport is set.
// Returns the number of steps on which U, V, A, Abar and the time are bitwise equal.
template <class Prepare>
index_t pureVersusStatefulSteps(const index_t nsteps, Prepare prepare, const bool reimport)
{
    StageRig rig(initialU());
    prepareStageRig(rig, real_t(0.8));
    index_t bitwise = 0;
    for (index_t k = 0; k < nsteps; ++k)
    {
        const gsVector<real_t> Us = rig.S.committed(), Vs = rig.drv.velocity(),
                               As = rig.drv.acceleration(), Abs = rig.drv.algorithmicAcceleration();
        const real_t ts = rig.drv.time();

        gsVector<real_t> U = Us, V = Vs, A = As, Ab = Abs;
        prepare(U, V, A, Ab);
        rig.osc.resetCounters();
        const index_t f0 = rig.drv.linearSolver().numFactorizations();
        gsSolverReport rep;
        const gsStatus sp = rig.drv.step(ts, dt, U, V, A, Ab, &rep);
        CHECK_EQUAL(rig.osc.jacobianCalls, rig.drv.linearSolver().numFactorizations() - f0);
        CHECK(sp == gsStatus::Success);
        CHECK(rig.drv.time() == ts);
        CHECK(rig.drv.velocity() == Vs && rig.drv.acceleration() == As && rig.drv.algorithmicAcceleration() == Abs);

        if (reimport)
            CHECK(rig.S.importCommitted(Us));
        const gsStatus ss = rig.drv.step(dt);
        CHECK(ss == gsStatus::Success);
        if (sp != gsStatus::Success || ss != gsStatus::Success)
            break;
        const bool eq = (U == rig.S.committed()) && (V == rig.drv.velocity()) && (A == rig.drv.acceleration())
                        && (Ab == rig.drv.algorithmicAcceleration()) && (rig.drv.time() == ts + dt);
        CHECK(eq);
        bitwise += eq;
        CHECK(rep.status == rig.drv.report().status);
        CHECK(rep.failedOp == rig.drv.report().failedOp);
        CHECK_EQUAL(rig.drv.report().iteration, rep.iteration);
    }
    return bitwise;
}

// A state space without export and import cannot take the pure step: refused before any
// residual evaluation.
void checkNonCopyableSpaceRefusesPureStep()
{
    const gsVector<real_t> U0 = initialU();
    const gsVector<real_t> V0 = gsVector<real_t>::Zero(2);
    gsVector<real_t> w = U0, c = U0;
    gsFunctionalStateSpace<real_t> Sf = gsStateSpace<real_t>::fromOps(2,
        [&w](const gsVector<real_t> & d, real_t s) { w += s*d; return true; },
        [&w, &c]() { c = w; return true; },
        [&w, &c]() { w = c; return true; });
    StageRig other(U0);
    gsTimeDriver<real_t> drv(other.P, Sf);
    const gsVector<real_t> A0 = other.osc.initialAcceleration(U0, V0, 0);
    drv.setVelocity(V0);
    drv.setAcceleration(A0);
    CHECK(drv.setup());
    gsVector<real_t> U = U0, V = V0, A = A0, Ab = A0;
    gsSolverReport rep;
    other.osc.resetCounters();
    CHECK(drv.step(real_t(0), dt, U, V, A, Ab, &rep) == gsStatus::OtherError);
    CHECK(rep.failedOp == gsDriverOp::Import);
    CHECK_EQUAL(index_t(0), other.osc.residualCalls);
}

// No-op column and state adjustments for amplificationMetrics and pureVersusStatefulSteps
struct KeepAccelerations
{
    void operator()(gsVector<real_t> &, gsVector<real_t> &) const {}
};

struct KeepState
{
    void operator()(gsVector<real_t> &, gsVector<real_t> &, gsVector<real_t> &, gsVector<real_t> &) const {}
};

} // anonymous namespace

// With rho_inf = 0.8 both alpha parameters are nonzero and distinct (alpha_m = 1/3, alpha_f = 4/9,
// gamma = 1/2 + alpha_f - alpha_m, beta = (gamma + 1/2)^2/4), so the Abar recurrence and both
// weightings enter; rho_inf = 0.5 would give alpha_m = 0 and rho_inf = 1 is trapezoidal Newmark.
// The step sizes have omega*h <= 0.1 for the highest tangent frequency (about 4.7), where the
// next error term is O((omega h)^2) and the order is 2 up to a few percent, hence the window
// [1.8, 2.5]. The maximum over 50 common levels avoids a leading error coefficient that vanishes
// at one end time. The Newton tolerance 1e-12 keeps the iteration error far below the
// differences e(0.01) >= 1e-9, so the floor excludes steps that do not advance. A is not gated:
// the start Abar = A perturbs the acceleration transient, U and V carry the order.
TEST(timedriver_genalpha_observed_order)
{
    UNITTEST_TIME_CONSTRAINT(1000);
    checkObservedOrder(observedOrder([](gsTimeDriver<real_t> & drv) { drv.setRhoInf(real_t(0.8)); }));
}

// At omega*h = 1e4 the generalized-alpha map has the eigenvalue -rho_inf with multiplicity three
// (the fourth is 0 because converged states satisfy A = -k U). A perturbation e of the map moves
// a triple eigenvalue by e^{1/3}; the finite-Omega part O(Omega^-2) and the rounding of
// A = -k U (about 1e-16 Omega^2) are both about 1e-8, so the radius is only within about 2e-3 and the
// radius tolerance is 1e-2. The coefficients of the characteristic polynomial move by O(e) and
// are held to 1e-5 against lambda (lambda + rho_inf)^3.
TEST(timedriver_high_frequency_amplification)
{
    UNITTEST_TIME_CONSTRAINT(1000);
    const real_t rhos[3] = { real_t(0), real_t(0.5), real_t(0.9) };
    for (index_t i = 0; i < 3; ++i)
    {
        const real_t rho = rhos[i];
        checkAmplification(amplificationMetrics(rho,
            [rho](gsTimeDriver<real_t> & drv) { drv.setRhoInf(rho); }, KeepAccelerations()));
    }
}

// A failed step (iteration limit with MaxIter = 1 and tolerances 1e-14, which the first update
// cannot meet because the predictor has A = 0 and the relative update is then 1, or a residual op
// that fails mid-iteration) is rolled back: time, U, V, A and Abar are bitwise unchanged. The step taken
// afterwards must equal that of a driver that never failed. The pure step fails likewise without
// touching the caller's vectors.
TEST(timedriver_failure_leaves_state_unchanged)
{
    UNITTEST_TIME_CONSTRAINT(1000);
    const FailureOutcome out = timeDriverFailureCheck([](StageRig & rig, const real_t h) { return rig.drv.step(h); });
    CHECK(out.iterationLimit == gsStatus::NotConverged);
    CHECK(out.opFalse == gsStatus::AssemblyError);
    checkPureStepFailureLeavesArguments();
}

// The same failures through the facade: gsDynamicBase::step(dt) advances the time only on success
// and leaves U, V, A untouched on failure; on success numIterations() counts the Newton updates
// (one Jacobian evaluation each) and is 1 after an iteration-limit failure.
TEST(newmark_failure_leaves_state_unchanged)
{
    UNITTEST_TIME_CONSTRAINT(1000);
    const NewmarkFailureOutcome out = newmarkFailureCheck<gsDynamicNewmark<real_t,true> >();
    CHECK(out.iterationLimit == gsStatus::NotConverged);
    CHECK(out.opFalse == gsStatus::AssemblyError);
    CHECK_EQUAL(index_t(1), out.iterationsAfterLimit);
}

// The pure step from the saved state, with the shared space re-imported, is the stateful step
// bit for bit. At rho_inf = 0.8 Abar differs from A after the first step, so a pure step that
// dropped or aliased Abar would diverge; at rho_inf = 1 it would not.
TEST(timedriver_pure_step_matches_stateful_step_bitwise)
{
    UNITTEST_TIME_CONSTRAINT(1000);
    CHECK_EQUAL(index_t(20), pureVersusStatefulSteps(20, KeepState(), true));
    checkNonCopyableSpaceRefusesPureStep();
}

// ---- end of the gsTimeDriver and facade gates ----

// Explicit Euler integrates M a = R - C V with R = Fext - Fint. On a linear problem (k3 = 0) the
// nonlinear branch with R = F - K U must therefore reproduce the linear branch, which evaluates
// F - K U - C V directly. The two differ only in the association order of the same sum (a few ulp
// per step); explicit Euler amplifies by about (1 + (dt*omega)^2)^(N/2) ~ 1.03 over N = 50 steps at
// dt = 0.02 (omega_max ~ 1.62), so the accumulated difference stays below ~1e-14 and 1e-12 holds
// with margin. A flipped sign of R changes V by 0.02 already at the first step.
TEST(expliciteuler_nonlinear_matches_linear_on_linear_problem)
{
    UNITTEST_TIME_CONSTRAINT(1000);
    gsStage0Oscillator<real_t> osc;
    osc.k3 = 0;
    const gsSparseMatrix<real_t> K = osc.tangent(gsVector<real_t>::Zero(2));
    gsStructuralAnalysisOps<real_t>::Stiffness_t stiffness = [&K](gsSparseMatrix<real_t> & m) { m = K; return true; };
    gsStructuralAnalysisOps<real_t>::TForce_t    force     = [&osc](const real_t t, gsVector<real_t> & F) { F = osc.force(t); return true; };
    gsStructuralAnalysisOps<real_t>::Jacobian_t  jacobian  = [&K](const gsVector<real_t> &, gsSparseMatrix<real_t> & m) { m = K; return true; };
    gsStructuralAnalysisOps<real_t>::TResidual_t residual  = [&osc,&K](const gsVector<real_t> & u, const real_t t, gsVector<real_t> & R)
                                                             { R = osc.force(t) - K * u; return true; };
    gsStructuralAnalysisOps<real_t>::Mass_t      mass      = osc.massOp();
    gsStructuralAnalysisOps<real_t>::Damping_t   damping   = osc.dampingOp();

    gsDynamicExplicitEuler<real_t,false> lin(mass, damping, stiffness, force);
    gsDynamicExplicitEuler<real_t,true>  nl (mass, damping, jacobian,  residual);
    lin.setTimeStep(dt);
    nl.setTimeStep(dt);
    lin.setU(initialU());                  nl.setU(initialU());
    lin.setV(gsVector<real_t>::Zero(2));   nl.setV(gsVector<real_t>::Zero(2));
    lin.setA(gsVector<real_t>::Zero(2));   nl.setA(gsVector<real_t>::Zero(2));

    const real_t tol = real_t(1e-12);
    for (index_t k = 0; k < N; ++k)
    {
        const gsStatus sl = lin.step();
        const gsStatus sn = nl.step();
        CHECK(sl == gsStatus::Success);
        CHECK(sn == gsStatus::Success);
        if (sl != gsStatus::Success || sn != gsStatus::Success)
            break;
        if (k == 0)
        {
            // V1 = dt*(F(0) - K U0 - C V0) = 0.02*(0, -0.5)
            CHECK_CLOSE(real_t(0),     nl.solutionV()(0), real_t(1e-15));
            CHECK_CLOSE(real_t(-0.01), nl.solutionV()(1), real_t(1e-15));
        }
        for (index_t i = 0; i < 2; ++i)
        {
            CHECK_CLOSE(lin.solutionU()(i), nl.solutionU()(i), tol);
            CHECK_CLOSE(lin.solutionV()(i), nl.solutionV()(i), tol);
        }
    }
}

// ---- gsTimeDriver on a manifold state: torque-free rigid body ----

namespace
{

typedef gsEigen::Matrix<real_t,3,1> RbVec3;
typedef gsEigen::Matrix<real_t,3,3> RbMat3;

// Skew matrix [a]x with [a]x b = a x b.
RbMat3 rbSkew(const RbVec3 & a)
{
    RbMat3 S;
    S <<     0, -a(2),  a(1),
          a(2),     0, -a(0),
         -a(1),  a(0),     0;
    return S;
}

// Torque-free rigid body in the body frame, J w' + w x J w = 0, with the unit quaternion q (the
// orientation, R(q) maps body to space) as manifold state. The driver's unknown increment is the
// body-frame rotation vector, the retraction is q <- q (x) exp(s dU / 2), the velocity is the body
// angular velocity w and the gyroscopic term w x J w enters as the damping force. The member order
// is the construction order: the driver holds references to the problem and the space.
struct RigidBodyRig
{
    RbVec3 J;                         // principal moments of inertia
    gsEigen::Quaternion<real_t> qw;   // working orientation
    gsEigen::Quaternion<real_t> qc;   // committed orientation
    gsFunctionalStateSpace<real_t> S;
    gsDynamicProblem<real_t> P;
    gsTimeDriver<real_t> drv;

    explicit RigidBodyRig(const RbVec3 & moments)
    : J(moments),
      qw(gsEigen::Quaternion<real_t>::Identity()),
      qc(gsEigen::Quaternion<real_t>::Identity()),
      S(gsStateSpace<real_t>::fromOps(3,
          [this](const gsVector<real_t> & dU, real_t s)
          {
              const RbVec3 theta(s*dU(0), s*dU(1), s*dU(2));
              const real_t angle = theta.norm();
              if (angle > real_t(0))
              {
                  qw = qw * gsEigen::Quaternion<real_t>(gsEigen::AngleAxis<real_t>(angle, theta/angle));
                  qw.normalize();
              }
              return true;
          },
          [this]() { qc = qw; return true; },
          [this]() { qw = qc; return true; })),
      P(), drv(P, S)
    {
        // R = 0 and K = 0: no internal or external force. The driver requires R sized 3 and a 3x3 K.
        P.residual = [](real_t, gsVector<real_t> & R, gsEvalMode) { R.setZero(3); return true; };
        P.jacobian = [](real_t, gsSparseMatrix<real_t> & K) { K.resize(3,3); K.setZero(); return true; };
        P.mass     = [this](real_t, gsSparseMatrix<real_t> & M)
        {
            const RbMat3 Md = J.asDiagonal();
            M = Md.sparseView();
            return true;
        };
        // F_d = w x J w and its tangent C = dF_d/dw = [w]x J - [J w]x.
        P.dampingForce = [this](real_t, const gsVector<real_t> & V, gsVector<real_t> & Fd)
        {
            const RbVec3 w(V(0), V(1), V(2));
            Fd = w.cross(J.cwiseProduct(w));
            return true;
        };
        P.damping = [this](real_t, const gsVector<real_t> & V, gsSparseMatrix<real_t> & C)
        {
            const RbVec3 w(V(0), V(1), V(2));
            const RbMat3 Cd = rbSkew(w) * RbMat3(J.asDiagonal()) - rbSkew(J.cwiseProduct(w));
            C = Cd.sparseView();
            return true;
        };
    }
};

struct RigidBodyDrift
{
    bool allSucceeded;
    real_t momentum;   // max_k |pi_k - pi_0| / |pi_0|
    real_t energy;     // max_k |E_k - E_0| / E_0
};

// Integrates nSteps steps of size h from q = identity and w0 = (eps, 0, 1) on J = diag(1,2,3),
// rho_inf = 1, and returns the largest relative drift of the spatial angular momentum R(q) J w
// and of the kinetic energy w.J.w/2 over the run.
RigidBodyDrift rigidBodyDrift(const real_t eps, const real_t h, const index_t nSteps)
{
    RbVec3 moments;
    moments << 1, 2, 3;
    RigidBodyRig rig(moments);
    RbVec3 w0(eps, 0, 1);
    const RbVec3 A0 = -(w0.cross(moments.cwiseProduct(w0))).cwiseQuotient(moments);

    rig.drv.setRhoInf(real_t(1));
    rig.drv.linearSolver().setSolver("LU", false);
    rig.drv.setTest(gsTimeDriver<real_t>::makeNewmarkGate(real_t(1e-12), real_t(1e-12), 50));
    rig.drv.setVelocity(gsVector<real_t>(w0));
    rig.drv.setAcceleration(gsVector<real_t>(A0));

    RigidBodyDrift out;
    out.allSucceeded = rig.drv.setup();
    out.momentum = 0;
    out.energy = 0;
    const RbVec3 pi0 = moments.cwiseProduct(w0);
    const real_t E0 = real_t(0.5) * w0.dot(moments.cwiseProduct(w0));
    for (index_t k = 0; k < nSteps && out.allSucceeded; ++k)
    {
        if (rig.drv.step(h) != gsStatus::Success)
        {
            out.allSucceeded = false;
            break;
        }
        const gsVector<real_t> & V = rig.drv.velocity();
        const RbVec3 w(V(0), V(1), V(2));
        const RbVec3 Jw = moments.cwiseProduct(w);
        const RbVec3 pi = rig.qc.toRotationMatrix() * Jw;
        out.momentum = (std::max)(out.momentum, (pi - pi0).norm() / pi0.norm());
        out.energy   = (std::max)(out.energy, math::abs(real_t(0.5)*w.dot(Jw) - E0) / E0);
    }
    return out;
}

} // anonymous namespace

// Euler's torque-free rigid body J w' + w x J w = 0 with J = diag(1,2,3) conserves the spatial
// angular momentum pi = R(q) J w exactly and the kinetic energy E = w.J.w/2 exactly (analytic
// conservation laws, no reference solution needed). The start w0 = (0.1, 0, 1) spins about the
// major axis with a perturbation, so |w| ~ 1 and T = 400*0.01 = 4 turns the body by about 4 rad,
// far enough that a wrong angular momentum shows. The integrator is generalized-alpha at
// rho_inf = 1 (trapezoidal Newmark) with the quaternion retraction q <- q (x) exp(s dU/2); it
// conserves only to O(h^2). Measured on this problem (max over the run), unmutated:
//     h = 0.01  : momentum 8.07e-7, energy 8.33e-8
//     h = 0.005 : momentum 2.02e-7, energy 2.08e-8
// i.e. both drifts fall by 4.0 when h is halved, which identifies the scheme error and not the
// Newton gate (1e-12) as the source. The tolerances are 5 times the measured drift at h = 0.01:
// 4e-6 for the momentum and 4e-7 for the energy; the ratio is held to [3.5, 4.5] around the
// measured 4.0. With the gyroscopic force removed (dampingForce returning zero) the first step
// moves w once by h A0/2, A0 = (0, 0.1, 0), and w is constant afterwards, so R(q) J w rotates
// about a fixed axis: the relative momentum error reaches 2 |J w0 - (J w0.n) n| / |J w0| ~ 0.13
// (n = w0/|w0|), about 3e4 times its tolerance. The start-up kick is orthogonal to J w0 and
// changes E only at O(h^2), so both energy checks still pass.
TEST(timedriver_rigid_body_conserves_momentum_and_energy)
{
    UNITTEST_TIME_CONSTRAINT(1000);
    const real_t eps = real_t(0.1);
    const RigidBodyDrift d1 = rigidBodyDrift(eps, real_t(0.01), 400);
    const RigidBodyDrift d2 = rigidBodyDrift(eps, real_t(0.005), 800);
    // every step, including the Newton solve of each, reports success
    CHECK(d1.allSucceeded);
    CHECK(d2.allSucceeded);
    CHECK(d1.momentum < real_t(4e-6));
    CHECK(d1.energy < real_t(4e-7));
    // second-order convergence of the drift
    CHECK(d1.momentum / d2.momentum > real_t(3.5));
    CHECK(d1.momentum / d2.momentum < real_t(4.5));
    CHECK(d1.energy / d2.energy > real_t(3.5));
    CHECK(d1.energy / d2.energy < real_t(4.5));
}

}
