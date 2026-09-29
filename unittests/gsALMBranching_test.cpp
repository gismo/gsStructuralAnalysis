/** @file gsALMBranching_test.cpp

    @brief Unit tests for gsALMBranching<T> / gsALMBorderedSolver<T> (block kernel iteration,
           branch-point classification, bordered v^(0), finite-difference derivative kit) against
           closed-form fixtures derived independently in gsALMTestProblems.h and in this file.

    Every reference value is either an algebraic closed form re-derived from the fixture's own
    residual (never the helper's own output re-pasted as truth) or an exact finite-difference
    identity for fixture F6's exponential-ridge Jacobian (every central difference of an
    exponential reduces to a sinh in closed form, so the FD kit's OWN formula, truncation
    included, is known as a function of its step -- not just its h -> 0 limit).

    Author(s): H.M. Verhelst
 **/

#include "gismo_unittest.h"

#include <limits>
#include <stdexcept>
#include <vector>

#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMBranching.h>

#include "gsALMTestProblems.h"

SUITE(gsALMBranching_test)   // suite name == file basename
{

using namespace gsALMTest;

typedef gsALMBranching<real_t>       Branching;
typedef gsALMBorderedSolver<real_t>  Bordered;
typedef Branching::status            BStatus;
typedef Branching::pointType         BType;
typedef Branching::rangeRule         BRule;

// ===========================================================================
// Shared helpers
// ===========================================================================

/// Central-difference check of an AlmBranchProblem's Jacobian/Forcing against its own Residual
/// oracle: independent cross-verification that a fixture's three callbacks agree with each other,
/// so a sign or coefficient error in any one of them shows up here as a Jacobian/Forcing-vs-FD
/// mismatch rather than silently propagating into every test built on that fixture.
void checkFixtureSelfConsistency(const AlmBranchProblem & prob, const gsVector<real_t> & U, real_t L,
                                 real_t fdStep = 1e-6, real_t tol = 1e-7)
{
    gsSparseMatrix<real_t> Ksp;
    CHECK(prob.Jacobian(U, L, Ksp));
    const gsMatrix<real_t> K = gsMatrix<real_t>(Ksp);

    for (index_t j = 0; j != prob.n; ++j)
    {
        gsVector<real_t> Up = U, Um = U;
        Up[j] += fdStep; Um[j] -= fdStep;
        const gsVector<real_t> fd = (prob.Residual(Up,L) - prob.Residual(Um,L)) / (2*fdStep);
        gsInfo << "  [fixture FD] dR/dU_"<<j<<" fd=("<<fd.transpose()<<") jac=("<<K.col(j).transpose()<<")\n";
        CHECK((fd - K.col(j)).cwiseAbs().maxCoeff() <= tol);
    }

    gsVector<real_t> f;
    CHECK(prob.Forcing(U, L, f));
    const gsVector<real_t> fdL = (prob.Residual(U,L+fdStep) - prob.Residual(U,L-fdStep)) / (2*fdStep);
    gsInfo << "  [fixture FD] dR/dL fd=("<<fdL.transpose()<<") -forcing=("<<(-f).transpose()<<")\n";
    CHECK((fdL - (-f)).cwiseAbs().maxCoeff() <= tol);
}

/// F1 closed-form F_psipsi[a,b] (re-derived from d4wJacobianDense's own U-derivative).
gsVector<real_t> d4wFpsipsiClosed(real_t x, real_t y, real_t b, real_t c, real_t s,
                                  const gsVector<real_t> & a, const gsVector<real_t> & bv)
{
    gsVector<real_t> r(3);
    r[0] = s*( -6.0*x*a[0]*bv[0] - 2.0*b*y*(a[0]*bv[1]+a[1]*bv[0]) - 2.0*b*x*a[1]*bv[1]
             + c*(a[0]*bv[2]+a[2]*bv[0]) );
    r[1] = s*( -6.0*y*a[1]*bv[1] - 2.0*b*x*(a[0]*bv[1]+a[1]*bv[0]) - 2.0*b*y*a[0]*bv[0]
             + c*(a[1]*bv[2]+a[2]*bv[1]) );
    r[2] = s*( -2.0*(a[0]*bv[0]+a[1]*bv[1]) );
    return r;
}

/// F1 closed-form D^3F[a,b,d] (point-independent: R is cubic in U, so D^3R is constant).
gsVector<real_t> d4wD3Closed(real_t b, real_t s,
                             const gsVector<real_t> & a, const gsVector<real_t> & bv, const gsVector<real_t> & d)
{
    gsVector<real_t> r(3);
    r[0] = s*( -6.0*a[0]*bv[0]*d[0] - 2.0*b*(a[0]*bv[1]*d[1]+a[1]*bv[0]*d[1]+a[1]*bv[1]*d[0]) );
    r[1] = s*( -6.0*a[1]*bv[1]*d[1] - 2.0*b*(a[1]*bv[0]*d[0]+a[0]*bv[1]*d[0]+a[0]*bv[0]*d[1]) );
    r[2] = 0.0;
    return r;
}

/// F2 closed-form F_psipsi[a,b] (point-independent: R is exactly quadratic in U, so D^3R === 0
/// and the second U-derivative of R does not depend on the point).
gsVector<real_t> d3wFpsipsiClosed(const gsVector<real_t> & a, const gsVector<real_t> & bv, real_t c)
{
    gsVector<real_t> r(3);
    r[0] = 2.0*a[0]*bv[0] - 2.0*a[1]*bv[1] + c*(a[0]*bv[2]+a[2]*bv[0]);
    r[1] = -2.0*(a[0]*bv[1]+a[1]*bv[0]) + c*(a[1]*bv[2]+a[2]*bv[1]);
    r[2] = -2.0*(a[0]*bv[0]+a[1]*bv[1]);
    return r;
}

/// F6 exact (h -> 0) derivatives, re-derived in the file header from eta = p.U + alpha*L.
gsVector<real_t> expRidgeFpsipsiExact(real_t eta, real_t qa, real_t qb) { return math::exp(eta)*qa*qb*expRidgeW(); }
gsVector<real_t> expRidgeFpsiMuExact (real_t eta, real_t qa)           { return expRidgeAlpha*math::exp(eta)*qa*expRidgeW(); }
gsVector<real_t> expRidgeFmumuExact  (real_t eta)                      { return expRidgeAlpha*expRidgeAlpha*math::exp(eta)*expRidgeW(); }
gsVector<real_t> expRidgeD3Exact     (real_t eta, real_t qa, real_t qb, real_t qd) { return math::exp(eta)*qa*qb*qd*expRidgeW(); }

/// F6 exact values of the FD KIT'S OWN FORMULAS (truncation included) as functions of the step:
/// every central difference of an exponential reduces to a sinh (file header derivation).
gsVector<real_t> expRidgeFpsipsiFD(real_t eta, real_t qa, real_t qb, real_t h)
{ return math::exp(eta)*qb*expRidgeW()*(math::sinh(h*qa)/h); }
gsVector<real_t> expRidgeFpsiMuFD(real_t eta, real_t qa, real_t eps)
{ return math::exp(eta)*qa*expRidgeW()*(math::sinh(expRidgeAlpha*eps)/eps); }
gsVector<real_t> expRidgeFmumuFD(real_t eta, real_t eps)
{ return expRidgeAlpha*math::exp(eta)*expRidgeW()*(math::sinh(expRidgeAlpha*eps)/eps); }
gsVector<real_t> expRidgeD3FD(real_t eta, real_t qa, real_t qb, real_t qd, real_t h)
{ return math::exp(eta)*qd*expRidgeW()*( (math::sinh(h*qa)*math::sinh(h*qb)) / (h*h) ); }

/// Classical Gram-Schmidt of a small well-conditioned block, done independently of
/// gsALMBranching's own (private) MGS2 orthonormaliser.
gsMatrix<real_t> orthonormalizeColumns(const gsMatrix<real_t> & Y)
{
    gsMatrix<real_t> Q = Y;
    for (index_t j = 0; j != Q.cols(); ++j)
    {
        for (index_t i = 0; i != j; ++i)
            Q.col(j) -= Q.col(i).dot(Q.col(j)) * Q.col(i);
        Q.col(j) /= Q.col(j).norm();
    }
    return Q;
}

/// Counts Jacobian/Forcing calls made through it, forwarding each call to a wrapped
/// AlmBranchProblem: lets a test assert exactly how many assemblies a derivative-kit method
/// performs (e.g. that a zero direction short-circuits with no callback at all).
class BranchCallProbe
{
public:
    explicit BranchCallProbe(const AlmBranchProblem & problem) : m_problem(problem), m_jac(0), m_forcing(0) {}

    index_t jacCalls()     const { return m_jac; }
    index_t forcingCalls() const { return m_forcing; }
    void reset() { m_jac = 0; m_forcing = 0; }

    ALMBranchJacobian_t jacobian()
    {
        return [this](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
        { ++m_jac; return m_problem.Jacobian(U,L,K); };
    }
    ALMForce_t forcing()
    {
        return [this](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
        { ++m_forcing; return m_problem.Forcing(U,L,result); };
    }
private:
    AlmBranchProblem m_problem;
    index_t m_jac, m_forcing;
};

// ===========================================================================
// 1. Options
// ===========================================================================
TEST(options_defaults)
{
    gsOptionList opt = Branching::defaultOptions();
    CHECK_EQUAL(2,  opt.getInt("MaxKernelDim"));
    CHECK_EQUAL(50, opt.getInt("KernelMaxIt"));
    CHECK_EQUAL(1e-8, opt.getReal("KernelIterTol"));
    CHECK_EQUAL(1e-6, opt.getReal("KernelTol"));
    CHECK_EQUAL(1e-4, opt.getReal("RangeTol"));
    CHECK_EQUAL(1e-2, opt.getReal("LoadShareTol"));
    CHECK_EQUAL(1e-12, opt.getReal("ZeroForceTol"));

    const real_t fdStep  = math::pow(std::numeric_limits<real_t>::epsilon(), real_t(1)/real_t(3));
    const real_t fdStep3 = math::pow(std::numeric_limits<real_t>::epsilon(), real_t(1)/real_t(4));
    gsInfo << "  [options] FDStep="<<opt.getReal("FDStep")<<" (expect "<<fdStep<<")"
           << ", FDStep3="<<opt.getReal("FDStep3")<<" (expect "<<fdStep3<<")\n";
    CHECK_EQUAL(fdStep,  opt.getReal("FDStep"));
    CHECK_EQUAL(fdStep3, opt.getReal("FDStep3"));

    AlmBranchProblem d4w = d4wBranchProblem();
    Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
    gsOptionList upd;
    upd.addInt("MaxKernelDim", "", 5);
    upd.addInt("NotAnOption", "", 99);
    br.setOptions(upd);
    CHECK_EQUAL(5, br.options().getInt("MaxKernelDim"));
    // gsOptionList::exists() is private; askInt() returning the sentinel default is the public
    // way to confirm an entry is absent.
    CHECK_EQUAL(-12345, br.options().askInt("NotAnOption", -12345));
}

// ===========================================================================
// 2. Fixture self-consistency
// ===========================================================================
TEST(fixture_self_consistency)
{
    const gsVector<real_t> U3 = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
    const real_t L = 0.05;
    checkFixtureSelfConsistency(d4wBranchProblem(3.0,0.5,1.0,true), U3, L);
    checkFixtureSelfConsistency(d3wBranchProblem(0.5,true), U3, L);

    const gsVector<real_t> U2 = (gsVector<real_t>(2) << 0.3,-0.2).finished();
    checkFixtureSelfConsistency(twoCylinderBranchProblem(), U2, 0.05);

    const gsVector<real_t> U5 = (gsVector<real_t>(4) << 0.2,0.3,-0.5,0.0).finished();
    checkFixtureSelfConsistency(nonNormalBranchProblem(), U5, 0.5);

    checkFixtureSelfConsistency(expRidgeBranchProblem(true), U3, L);

    // -- branch-oracle points: |R| <= 1e-13 --
    const std::vector<real_t> axisX  = {0.1, -0.3};
    for (std::size_t i = 0; i != axisX.size(); ++i)
    {
        const real_t x = axisX[i];
        const real_t mu = d4wAxisMu(x, 0.5);
        gsVector<real_t> U(3); U << x, 0.0, mu + x*x;
        const gsVector<real_t> R = d4wResidual(U, mu, 3.0, 0.5, 1.0);
        gsInfo << "  [F1 axis] x="<<x<<" mu="<<mu<<" |R|="<<R.norm()<<"\n";
        CHECK(R.norm() <= 1e-13);
    }
    const std::vector<real_t> diagSign = {1.0, -1.0};
    for (std::size_t i = 0; i != diagSign.size(); ++i)
    {
        const real_t x = 0.2, y = diagSign[i]*x;
        const real_t mu = d4wDiagonalMu(x, 3.0, 0.5);
        gsVector<real_t> U(3); U << x, y, mu + x*x + y*y;
        const gsVector<real_t> R = d4wResidual(U, mu, 3.0, 0.5, 1.0);
        gsInfo << "  [F1 diag] x="<<x<<" y="<<y<<" mu="<<mu<<" |R|="<<R.norm()<<"\n";
        CHECK(R.norm() <= 1e-13);
    }
    // F2 transcritical lines z = t*e^{2 pi i k/3}, k = 0,1,2
    const real_t sqrt3over2 = math::sqrt(3.0)/2.0;
    gsMatrix<real_t> dirs(3,2);
    dirs << 1.0, 0.0,  -0.5, sqrt3over2,  -0.5, -sqrt3over2;
    const std::vector<real_t> ts = {0.2, -0.1};
    for (index_t k = 0; k != 3; ++k)
        for (std::size_t ti = 0; ti != ts.size(); ++ti)
        {
            const real_t t = ts[ti];
            const real_t x = t*dirs(k,0), y = t*dirs(k,1);
            const real_t mu = d3wLineMu(t, 0.5);
            gsVector<real_t> U(3); U << x, y, mu + t*t;
            const gsVector<real_t> R = d3wResidual(U, mu, 0.5);
            gsInfo << "  [F2 line] k="<<k<<" t="<<t<<" mu="<<mu<<" |R|="<<R.norm()<<"\n";
            CHECK(R.norm() <= 1e-13);
        }
    // F3
    {
        gsVector<real_t> U(2); U << 0.8, -0.8;
        const gsVector<real_t> R = twoCylinderResidual(U, 0.6);
        gsInfo << "  [F3] |R|="<<R.norm()<<"\n";
        CHECK(R.norm() <= 1e-13);
    }
    // F5: point on the trivial solution manifold U = L*v0 + right-kernel component
    {
        const gsMatrix<real_t> K0 = nonNormalK0();
        const gsVector<real_t> Fmu = nonNormalFmu();
        gsVector<real_t> U(4); U << 0.2,0.3,-0.5,0.0;
        const gsVector<real_t> R = K0*U + 0.5*Fmu;
        gsInfo << "  [F5] |R|="<<R.norm()<<"\n";
        CHECK(R.norm() <= 1e-13);
    }

    // -- F5 closed forms --
    {
        const gsMatrix<real_t> K0 = nonNormalK0();
        const gsVector<real_t> Fmu = nonNormalFmu();
        gsVector<real_t> y1(4); y1 << 1.0,0.0,-1.0,-0.25;
        gsVector<real_t> y2(4); y2 << 0.0,1.0,1.0,-0.5;
        gsInfo << "  [F5] K0^T y1=("<<(K0.transpose()*y1).transpose()<<") K0^T y2=("<<(K0.transpose()*y2).transpose()<<")\n";
        CHECK((K0.transpose()*y1).norm() <= 1e-12);
        CHECK((K0.transpose()*y2).norm() <= 1e-12);

        gsVector<real_t> v0(4); v0 << 0.0,0.0,-1.0,0.0;
        gsInfo << "  [F5] K0*v0=("<<(K0*v0).transpose()<<") -Fmu=("<<(-Fmu).transpose()<<")\n";
        CHECK((K0*v0 - (-Fmu)).norm() <= 1e-12);

        real_t colMax=0, rowMax=0;
        for (index_t j=0; j!=4; ++j) colMax = math::max(colMax, K0.col(j).cwiseAbs().sum());
        for (index_t i=0; i!=4; ++i) rowMax = math::max(rowMax, K0.row(i).cwiseAbs().sum());
        const real_t normK = math::max(colMax, rowMax);
        gsInfo << "  [F5] normK="<<normK<<"\n";
        CHECK_CLOSE(7.0, normK, 1e-12);
    }

    // -- F7: cross-checks Jacobian/Forcing against Residual by finite difference, and the
    // trivial-branch oracle Residual(0,mu) == 0 (exact, no noise term) --
    checkFixtureSelfConsistency(roundoffFmuBranchProblem(), (gsVector<real_t>(4) << 0.3,-0.2,0.1,0.4).finished(), 0.05);
    {
        const AlmBranchProblem f7 = roundoffFmuBranchProblem();
        const std::vector<real_t> mus = {-0.1, 0.2};
        for (std::size_t i = 0; i != mus.size(); ++i)
        {
            const gsVector<real_t> R = f7.Residual(gsVector<real_t>::Zero(4), mus[i]);
            gsInfo << "  [F7 trivial] mu="<<mus[i]<<" |R|="<<R.norm()<<"\n";
            CHECK_EQUAL(0.0, R.norm());
        }
    }
}

// ===========================================================================
// 3-8. Reference runs A-F
// ===========================================================================
TEST(runA_d4w_double_ldlt)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");

    gsVector<real_t> U(3); U << 0,0,0;
    gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;
    Branching::analysis res;
    const BStatus::type st = br.analyse(U, 0.0, true, tangentU0, 1.0, res);

    gsInfo << "  [runA] outcome="<<res.outcome<<" type="<<res.type<<" mult="<<res.multiplicity
           << " right.dim="<<res.right.dim<<" shift="<<res.right.shift<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK_EQUAL(2, res.right.dim);
    CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
    CHECK_EQUAL(2, res.multiplicity);
    CHECK(res.v0Computed);
    gsVector<real_t> v0ref(3); v0ref << 0,0,1;
    gsInfo << "  [runA] v0=("<<res.v0.transpose()<<")\n";
    CHECK((res.v0 - v0ref).norm() <= 1e-12);
    CHECK(res.v0Multiplier.norm() <= 1e-12);
    CHECK(res.rangeResidual <= 1e-12);
    CHECK(res.right.gapMeasured);
    CHECK(res.right.gapRatio <= 1e-10);
    CHECK(res.v0FromTangentComputed);
    CHECK(res.v0TangentRelDiff <= 1e-12);
    CHECK(res.right.shift > 0.0);

    // hybrid range rule: |Ldot|=1 dominates the tangent's Euclidean norm sqrt(2), so the curve
    // argument (Allgower-Georg) decides F_mu in R(F_psi) exactly, independent of rangeResidual.
    const real_t shareA = 1.0/math::sqrt(2.0);
    gsInfo << "  [runA] tangentLoadShare="<<res.tangentLoadShare<<" (expect "<<shareA<<")\n";
    CHECK(res.rangeVerified);
    CHECK(res.FmuInRange);
    CHECK_EQUAL((index_t)BRule::Tangent, (index_t)res.rule);
    CHECK_CLOSE(shareA, res.tangentLoadShare, 1e-15*shareA);

    // right.basis spans {e1,e2}
    CHECK(res.right.basis.row(2).cwiseAbs().maxCoeff() <= 1e-12);
    const gsMatrix<real_t> gram = res.right.basis.transpose()*res.right.basis;
    CHECK((gram - gsMatrix<real_t>::Identity(2,2)).cwiseAbs().maxCoeff() <= 1e-12);

    // statelessness: a second call is bitwise identical
    Branching::analysis res2;
    br.analyse(U, 0.0, true, tangentU0, 1.0, res2);
    CHECK(res.right.basis == res2.right.basis);
    CHECK(res.v0 == res2.v0);
}

TEST(runB_d4w_double_lu_transpose)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    Branching br(d4w.Jacobian, d4w.Forcing, "LU");
    gsVector<real_t> U(3); U << 0,0,0;
    gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;
    Branching::analysis res;
    const BStatus::type st = br.analyse(U, 0.0, false, tangentU0, 1.0, res);

    gsInfo << "  [runB] outcome="<<res.outcome<<" type="<<res.type<<" left.dim="<<res.left.dim<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK_EQUAL(2, res.right.dim);
    CHECK_EQUAL(2, res.left.dim);
    CHECK(!res.leftIsRight);
    CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
    CHECK_EQUAL(2, res.multiplicity);
    gsVector<real_t> v0ref(3); v0ref << 0,0,1;
    CHECK((res.v0 - v0ref).norm() <= 1e-12);
    CHECK(res.v0Multiplier.norm() <= 1e-12);
    CHECK(res.rangeResidual <= 1e-12);
    CHECK(res.right.gapMeasured);
    CHECK(res.right.gapRatio <= 1e-10);
    CHECK(res.v0TangentRelDiff <= 1e-12);
    CHECK(res.right.shift > 0.0);

    const real_t shareB = 1.0/math::sqrt(2.0);
    gsInfo << "  [runB] tangentLoadShare="<<res.tangentLoadShare<<" (expect "<<shareB<<")\n";
    CHECK(res.rangeVerified);
    CHECK(res.FmuInRange);
    CHECK_EQUAL((index_t)BRule::Tangent, (index_t)res.rule);
    CHECK_CLOSE(shareB, res.tangentLoadShare, 1e-15*shareB);
}

TEST(runC_near_singular_unshifted)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
    gsVector<real_t> U(3); U << 0,0,1e-7;
    Branching::analysis res;
    const BStatus::type st = br.analyse(U, 1e-7, true, res);
    gsInfo << "  [runC] outcome="<<res.outcome<<" right.dim="<<res.right.dim
           <<" shift="<<res.right.shift<<" residuals=("<<res.right.residuals.transpose()<<")\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK_EQUAL(2, res.right.dim);
    CHECK_EQUAL(0.0, res.right.shift);
    CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
}

TEST(runD_regular_negative_control)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
    gsVector<real_t> U(3); U << 0,0,0.1;
    Branching::analysis res;
    const BStatus::type st = br.analyse(U, 0.1, true, res);
    gsInfo << "  [runD] outcome="<<res.outcome<<" right.dim="<<res.right.dim<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK_EQUAL(0, res.right.dim);
    CHECK_EQUAL((index_t)BType::Regular, (index_t)res.type);
    CHECK_EQUAL(0, res.multiplicity);
}

TEST(runE_two_cylinder_multiplicity_one)
{
    // The ellipse tangent (Udot,Ldot) = ((1,+-1)/sqrt(2), 0) is horizontal (curve argument
    // inconclusive), K = 0 at (0,0;1) so normK = 0 and the noise floor is 0, and F_mu = (2,2) is a
    // genuine, non-round-off force above that floor: the Ratio rule alone decides, correctly, that
    // it is NOT in range (Wouters (2019) thesis Sec. 2.3 two-cylinder point).
    AlmBranchProblem tc = twoCylinderBranchProblem();
    const real_t s = 1.0/math::sqrt(2.0);
    const std::vector<real_t> signs = {1.0, -1.0};
    for (std::size_t i = 0; i != signs.size(); ++i)
    {
        Branching br(tc.Jacobian, tc.Forcing, "SimplicialLDLT");
        gsVector<real_t> U(2); U << 0,0;
        gsVector<real_t> tangentU0(2); tangentU0 << s, signs[i]*s;
        Branching::analysis res;
        const BStatus::type st = br.analyse(U, 1.0, true, tangentU0, 0.0, res);
        gsInfo << "  [runE sign="<<signs[i]<<"] outcome="<<res.outcome<<" right.dim="<<res.right.dim
               <<" tangentLoadShare="<<res.tangentLoadShare<<" rule="<<res.rule
               <<" rangeResidual="<<res.rangeResidual<<" rangeResidualNorm="<<res.rangeResidualNorm
               <<" rangeResidualAbs="<<res.rangeResidualAbs<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
        CHECK_EQUAL(2, res.right.dim);
        CHECK_EQUAL(0.0, res.tangentLoadShare);
        CHECK(res.rangeVerified);
        CHECK_EQUAL((index_t)BRule::Ratio, (index_t)res.rule);
        CHECK(!res.FmuInRange);
        CHECK(res.rangeResidual >= 0.70);
        CHECK_CLOSE(1.0, res.rangeResidualNorm, 1e-12);
        CHECK_CLOSE(2.0*math::sqrt(2.0), res.rangeResidualAbs, 1e-12);
        CHECK_EQUAL((index_t)BType::DoubleKernelMultiplicityOne, (index_t)res.type);
        CHECK_EQUAL(1, res.multiplicity);
        CHECK(!res.v0Computed);
    }
}

TEST(runF_ldlt_rejected_when_not_self_adjoint)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
    gsVector<real_t> U(3); U << 0,0,0;
    Branching::analysis res;
    const BStatus::type st = br.analyse(U, 0.0, false, res);
    gsInfo << "  [runF] outcome="<<res.outcome<<"\n";
    CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
    CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)res.outcome);
    CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
    CHECK_EQUAL(-1, res.multiplicity);
}

TEST(runG_d4w_kit_closed_forms)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");

    const gsVector<real_t> U = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
    const real_t L = 0.05;
    const gsVector<real_t> a = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();
    const gsVector<real_t> b = (gsVector<real_t>(3) << 0.5,-1.0,2.0).finished();
    const gsVector<real_t> d = (gsVector<real_t>(3) << -1.0,0.5,1.0).finished();

    // Hand-value self-check of the oracle code (b=3,c=0.5,s=1), independent of the helper.
    const gsVector<real_t> FpsipsiHand = d4wFpsipsiClosed(U[0],U[1],3.0,0.5,1.0,a,b);
    const gsVector<real_t> D3Hand      = d4wD3Closed(3.0,1.0,a,b,d);
    gsInfo << "  [runG] hand Fpsipsi=("<<FpsipsiHand.transpose()<<") hand D3=("<<D3Hand.transpose()<<")\n";
    gsVector<real_t> FpsipsiRef(3); FpsipsiRef << 3.45, 0.7, 3.0;
    gsVector<real_t> D3Ref(3);      D3Ref << -9.0, 4.5, 0.0;
    CHECK((FpsipsiHand - FpsipsiRef).cwiseAbs().maxCoeff() <= 1e-12);
    CHECK((D3Hand - D3Ref).cwiseAbs().maxCoeff() <= 1e-12);

    gsVector<real_t> Fpsipsi, FpsiMu, D3, Fmu, Fmumu;
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)br.Fpsipsi(U,L,a,b,Fpsipsi));
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)br.FpsiMu(U,L,a,FpsiMu));
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)br.D3F(U,L,a,b,d,D3));
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)br.Fmu(U,L,Fmu));
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)br.Fmumu(U,L,Fmumu));

    gsInfo << "  [runG] kit Fpsipsi=("<<Fpsipsi.transpose()<<") FpsiMu=("<<FpsiMu.transpose()
           <<") D3=("<<D3.transpose()<<") Fmu=("<<Fmu.transpose()<<") Fmumu=("<<Fmumu.transpose()<<")\n";

    CHECK((Fpsipsi - FpsipsiHand).norm()/FpsipsiHand.norm() <= 1e-8);
    gsVector<real_t> FpsiMuHand(3); FpsiMuHand << a[0], a[1], 0.0;
    CHECK((FpsiMu - FpsiMuHand).norm()/FpsiMuHand.norm() <= 1e-8);
    CHECK((D3 - D3Hand).norm()/D3Hand.norm() <= 1e-6);

    gsVector<real_t> f;
    d4w.Forcing(U,L,f);
    gsInfo << "  [runG] Fmu=("<<Fmu.transpose()<<") -forcing=("<<(-f).transpose()<<")\n";
    CHECK((Fmu + f).cwiseAbs().maxCoeff() == 0.0);
    CHECK_EQUAL(0.0, Fmumu.norm());
}

// ===========================================================================
// 10. Fixture F2 at the D3 branch point + quadratic terms
// ===========================================================================
TEST(d3w_double_point_and_quadratic_terms)
{
    AlmBranchProblem d3w = d3wBranchProblem();
    Branching br(d3w.Jacobian, d3w.Forcing, "SimplicialLDLT");

    gsVector<real_t> U0(3); U0 << 0,0,0;
    Branching::analysis res;
    const BStatus::type st = br.analyse(U0, 0.0, true, res);
    gsInfo << "  [d3w branch] outcome="<<res.outcome<<" type="<<res.type<<" mult="<<res.multiplicity<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
    CHECK_EQUAL(2, res.multiplicity);
    gsVector<real_t> v0ref(3); v0ref << 0,0,1;
    CHECK((res.v0 - v0ref).norm() <= 1e-12);

    gsVector<real_t> e1(3); e1<<1,0,0;
    gsVector<real_t> e2(3); e2<<0,1,0;
    gsVector<real_t> e3(3); e3<<0,0,1;

    gsVector<real_t> r;
    br.Fpsipsi(U0,0.0,e1,e1,r);
    gsInfo << "  [d3w] Fpsipsi(e1,e1)=("<<r.transpose()<<")\n";
    CHECK((r - d3wFpsipsiClosed(e1,e1,0.5)).cwiseAbs().maxCoeff() <= 1e-8);
    br.Fpsipsi(U0,0.0,e1,e2,r);
    CHECK((r - d3wFpsipsiClosed(e1,e2,0.5)).cwiseAbs().maxCoeff() <= 1e-8);
    br.Fpsipsi(U0,0.0,e2,e2,r);
    CHECK((r - d3wFpsipsiClosed(e2,e2,0.5)).cwiseAbs().maxCoeff() <= 1e-8);
    br.Fpsipsi(U0,0.0,e1,e3,r);
    CHECK((r - d3wFpsipsiClosed(e1,e3,0.5)).cwiseAbs().maxCoeff() <= 1e-8);

    gsVector<real_t> d3;
    br.D3F(U0,0.0,e1,e2,e1,d3);
    gsInfo << "  [d3w] D3F(e1,e2,e1)=("<<d3.transpose()<<") (D^3 R === 0 exactly)\n";
    CHECK(d3.norm() <= 1e-6);

    gsVector<real_t> fpm;
    br.FpsiMu(U0,0.0,e1,fpm);
    gsVector<real_t> fpmref(3); fpmref<<1,0,0;
    CHECK((fpm - fpmref).cwiseAbs().maxCoeff() <= 1e-8);

    const gsVector<real_t> U = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
    const real_t L = 0.05;
    const gsVector<real_t> a = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();
    const gsVector<real_t> b = (gsVector<real_t>(3) << 0.5,-1.0,2.0).finished();
    gsVector<real_t> fp;
    br.Fpsipsi(U,L,a,b,fp);
    const gsVector<real_t> closed = d3wFpsipsiClosed(a,b,0.5);
    gsInfo << "  [d3w] Fpsipsi(a,b)=("<<fp.transpose()<<") closed=("<<closed.transpose()<<")\n";
    CHECK((fp - closed).norm()/closed.norm() <= 1e-8);
}

// ===========================================================================
// 11-13. Fixture F5: non-normal kernel, bordered solve
// ===========================================================================
TEST(nonnormal_right_left_kernels_and_classification)
{
    AlmBranchProblem nn = nonNormalBranchProblem();
    Branching br(nn.Jacobian, nn.Forcing, "LU");
    gsVector<real_t> U(4); U << 0,0,0,0;
    Branching::analysis res;
    const BStatus::type st = br.analyse(U, 0.0, false, res);
    gsInfo << "  [F5] outcome="<<res.outcome<<" right.dim="<<res.right.dim<<" left.dim="<<res.left.dim
           <<" type="<<res.type<<" mult="<<res.multiplicity<<" normK="<<res.right.normK<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK_EQUAL(2, res.right.dim);
    CHECK_EQUAL(2, res.left.dim);
    CHECK(!res.leftIsRight);
    CHECK_EQUAL(7.0, res.right.normK);

    CHECK(res.right.basis.bottomRows(2).cwiseAbs().maxCoeff() <= 1e-10);
    const gsMatrix<real_t> K0 = nonNormalK0();
    CHECK((K0*res.right.basis).norm() <= 1e-12*7.0);

    gsVector<real_t> y1(4); y1 << 1.0,0.0,-1.0,-0.25;
    gsVector<real_t> y2(4); y2 << 0.0,1.0,1.0,-0.5;
    gsMatrix<real_t> Y(4,2); Y.col(0)=y1; Y.col(1)=y2;
    const gsMatrix<real_t> PY = Y*(Y.transpose()*Y).inverse()*Y.transpose();
    const gsMatrix<real_t> leftResidual = (gsMatrix<real_t>::Identity(4,4)-PY)*res.left.basis;
    gsInfo << "  [F5] ||(I-P_Y) left.basis||_F="<<leftResidual.norm()<<"\n";
    CHECK(leftResidual.norm() <= 1e-10);
    CHECK((K0.transpose()*res.left.basis).norm() <= 1e-12*7.0);

    const gsMatrix<real_t> Pright = res.right.basis*res.right.basis.transpose();
    const gsMatrix<real_t> diffSpans = (gsMatrix<real_t>::Identity(4,4)-Pright)*res.left.basis;
    gsInfo << "  [F5] ||(I-P_right) left.basis||_F="<<diffSpans.norm()<<" (closed form ~0.942)\n";
    CHECK(diffSpans.norm() >= 0.5);

    CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
    CHECK_EQUAL(2, res.multiplicity);
    CHECK(res.rangeResidual <= 1e-12);
    CHECK(res.FmuInRange);

    // 4-arg overload: no tangent given, so F_mu in R(F_psi) is ASSUMED (rule AssumedNoTangent), not
    // decided.
    CHECK(!res.rangeVerified);
    CHECK_EQUAL(-1.0, res.tangentLoadShare);
    CHECK_EQUAL((index_t)BRule::AssumedNoTangent, (index_t)res.rule);

    CHECK(res.right.gapMeasured);
    CHECK(res.right.gapRatio <= 1e-10);
    const real_t sqrt3 = math::sqrt(3.0);
    gsInfo << "  [F5] right.singularValues=("<<res.right.singularValues.transpose()<<") (sqrt3="<<sqrt3<<")\n";
    CHECK_CLOSE(sqrt3, res.right.singularValues[2], 1e-4*sqrt3);

    // fixture-discrimination witnesses
    const real_t w1 = (res.right.basis.transpose()*res.Fmu).norm();
    gsInfo << "  [F5] ||right.basis^T Fmu||="<<w1<<" (closed form sqrt2)\n";
    CHECK(w1 >= 1.0);

    const gsVector<real_t> Kw = K0*res.right.block.col(2);
    const real_t w2 = (res.right.basis.transpose()*Kw).norm();
    gsInfo << "  [F5] ||right.basis^T K0 right.block.col(2)||="<<w2<<" (closed form sqrt2, non-normality witness)\n";
    CHECK(w2 >= 0.5);

    const real_t detv = math::abs((res.left.basis.transpose()*res.right.basis).determinant());
    gsInfo << "  [F5] |det(left.basis^T right.basis)|="<<detv<<" (closed form ~0.508)\n";
    CHECK(detv >= 0.1);
}

TEST(nonnormal_bordered_v0_right_kernel_orthogonal)
{
    AlmBranchProblem nn = nonNormalBranchProblem();
    Branching br(nn.Jacobian, nn.Forcing, "LU");
    gsVector<real_t> U(4); U << 0,0,0,0;
    gsVector<real_t> tangentU0(4); tangentU0 << 0.3,-0.7,-2.0,0.0;
    Branching::analysis res;
    const BStatus::type st = br.analyse(U, 0.0, false, tangentU0, 2.0, res);
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK(res.v0Computed);
    gsVector<real_t> v0ref(4); v0ref << 0,0,-1,0;
    gsInfo << "  [F5 v0] v0=("<<res.v0.transpose()<<")\n";
    CHECK((res.v0 - v0ref).norm() <= 1e-10);

    // nrm = sqrt(0.3^2+0.7^2+2^2+2^2) = sqrt(8.58); share = |Ldot|/nrm = 2/sqrt(8.58).
    const real_t shareF5 = 2.0/math::sqrt(8.58);
    gsInfo << "  [F5 v0] tangentLoadShare="<<res.tangentLoadShare<<" (expect "<<shareF5<<")\n";
    CHECK(res.rangeVerified);
    CHECK_EQUAL((index_t)BRule::Tangent, (index_t)res.rule);
    CHECK_CLOSE(shareF5, res.tangentLoadShare, 1e-15*shareF5);

    const gsMatrix<real_t> K0 = nonNormalK0();
    const gsVector<real_t> Fmu = nonNormalFmu();
    CHECK((K0*res.v0 + Fmu).norm() <= 1e-10);
    CHECK((res.right.basis.transpose()*res.v0).norm() <= 1e-10);
    CHECK(res.v0Multiplier.norm() <= 1e-10);

    gsVector<real_t> y1(4); y1 << 1.0,0.0,-1.0,-0.25;
    gsVector<real_t> y2(4); y2 << 0.0,1.0,1.0,-0.5;
    gsMatrix<real_t> Y(4,2); Y.col(0)=y1; Y.col(1)=y2;
    const gsMatrix<real_t> PY = Y*(Y.transpose()*Y).inverse()*Y.transpose();
    const real_t witnessViaY = (PY*res.v0).norm();
    const real_t witnessViaBasis = (res.left.basis.transpose()*res.v0).norm();
    gsInfo << "  [F5 v0] ||left.basis^T v0||="<<witnessViaBasis<<"  ||P_left v0||="<<witnessViaY
           <<" (closed form ~0.813)\n";
    CHECK_CLOSE(witnessViaY, witnessViaBasis, 1e-10);
    CHECK(witnessViaBasis >= 0.5);

    CHECK(res.v0FromTangentComputed);
    gsInfo << "  [F5 v0] v0TangentRelDiff="<<res.v0TangentRelDiff<<"\n";
    CHECK(res.v0TangentRelDiff <= 1e-10);

    // Ldot = 0: the curve argument is inconclusive (a horizontal incoming tangent fits both a fold
    // and a symmetry-broken arm), so the fallback decides on F_mu itself. Here ||F_mu|| = sqrt(3) >
    // floor ZeroForceTol*normK*max(||U||,1) = 1e-12*7*1 = 7e-12, and the left-kernel ratio is 0
    // (F_mu is exactly in R(K0), see the F5 fixture header) <= RangeTol: Ratio decides in range.
    Branching::analysis res2;
    const BStatus::type st2 = br.analyse(U, 0.0, false, tangentU0, 0.0, res2);
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st2);
    CHECK(res2.rangeVerified);
    CHECK_EQUAL(0.0, res2.tangentLoadShare);
    CHECK_EQUAL((index_t)BRule::Ratio, (index_t)res2.rule);
    CHECK(res2.FmuInRange);
    CHECK_EQUAL((index_t)BType::Double, (index_t)res2.type);
    CHECK_EQUAL(2, res2.multiplicity);
    CHECK(res2.v0Computed);
    gsVector<real_t> v0ref5(4); v0ref5 << 0,0,-1,0;
    CHECK(res2.v0.size() == 4 && (res2.v0 - v0ref5).norm() <= 1e-10);
    CHECK(!res2.v0FromTangentComputed);
}

TEST(bordered_solver_direct)
{
    const gsMatrix<real_t> K0 = nonNormalK0();
    gsSparseMatrix<real_t> Ksp;
    toSparseDense(K0, Ksp);

    gsMatrix<real_t> Phi(4,2);
    Phi.col(0) << 1,0,0,0;
    Phi.col(1) << 0,1,0,0;

    gsVector<real_t> y1(4); y1 << 1.0,0.0,-1.0,-0.25;
    gsVector<real_t> y2(4); y2 << 0.0,1.0,1.0,-0.5;
    gsMatrix<real_t> Y(4,2); Y.col(0)=y1; Y.col(1)=y2;
    const gsMatrix<real_t> PhiLeft = orthonormalizeColumns(Y);

    Bordered solver;
    CHECK_EQUAL(0, solver.size());
    gsVector<real_t> v,c;
    CHECK(!solver.solve(gsVector<real_t>::Zero(4), v, c));

    CHECK(solver.compute(Ksp, PhiLeft, Phi));
    CHECK_EQUAL(4, solver.size());
    CHECK_EQUAL(2, solver.kernelDim());

    gsVector<real_t> rhs(4); rhs << 1,0,0,0;
    CHECK(solver.solve(rhs, v, c));
    gsInfo << "  [bordered] v=("<<v.transpose()<<") c=("<<c.transpose()<<")\n";
    CHECK((K0*v + PhiLeft*c - rhs).norm() <= 1e-12);
    CHECK((Phi.transpose()*v).norm() <= 1e-12);
    CHECK((c - PhiLeft.transpose()*rhs).norm() <= 1e-12);

    // Rotation
    const real_t theta = 0.3;
    gsMatrix<real_t> Q(2,2);
    Q << math::cos(theta), -math::sin(theta), math::sin(theta), math::cos(theta);
    Bordered solverRot;
    CHECK(solverRot.compute(Ksp, PhiLeft*Q, Phi));
    gsVector<real_t> vRot, cRot;
    CHECK(solverRot.solve(rhs, vRot, cRot));
    gsInfo << "  [bordered rot] v diff="<<(vRot-v).norm()<<" c' vs Q^T c diff="<<(cRot-Q.transpose()*c).norm()<<"\n";
    CHECK((vRot - v).norm() <= 1e-12);
    CHECK((cRot - Q.transpose()*c).norm() <= 1e-12);

    // Scaling
    gsSparseMatrix<real_t> Kscaled = 1e6*Ksp;
    Bordered solverScaled;
    CHECK(solverScaled.compute(Kscaled, PhiLeft, Phi));
    gsVector<real_t> vScaled, cScaled;
    CHECK(solverScaled.solve(rhs, vScaled, cScaled));
    gsInfo << "  [bordered scaled] c=("<<cScaled.transpose()<<")\n";
    const gsVector<real_t> cRef = PhiLeft.transpose()*rhs;
    CHECK((cScaled - cRef).norm()/cRef.norm() <= 1e-10);
    CHECK((1e6*(K0*vScaled) + PhiLeft*cScaled - rhs).norm() <= 1e-10);

    // size mismatch
    gsVector<real_t> badRhs(3); badRhs << 1,2,3;
    gsVector<real_t> v3,c3;
    CHECK(!solver.solve(badRhs, v3, c3));
}

// ===========================================================================
// 14. Kernel-tolerance scale invariance
// ===========================================================================
TEST(kernel_tolerance_is_relative_scale_invariance)
{
    const std::vector<real_t> scales = {1e-7, 1.0, 1e6};
    for (std::size_t si = 0; si != scales.size(); ++si)
    {
        const real_t s = scales[si];
        {
            AlmBranchProblem d4w = d4wBranchProblem(3.0,0.5,s);
            Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
            gsVector<real_t> U(3); U << 0,0,0;
            Branching::analysis res;
            const BStatus::type st = br.analyse(U, 0.0, true, res);
            gsInfo << "  [scale s="<<s<<", A] dim="<<res.right.dim<<" type="<<res.type
                   <<" mult="<<res.multiplicity<<"\n";
            CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
            CHECK_EQUAL(2, res.right.dim);
            CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
            CHECK_EQUAL(2, res.multiplicity);
            CHECK(res.v0Computed);
            gsVector<real_t> v0ref(3); v0ref << 0,0,1;
            CHECK((res.v0 - v0ref).norm() <= 1e-10);
        }
        {
            AlmBranchProblem d4w = d4wBranchProblem(3.0,0.5,s);
            Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
            gsVector<real_t> U(3); U << 0,0,1e-7;
            Branching::analysis res;
            const BStatus::type st = br.analyse(U, 1e-7, true, res);
            gsInfo << "  [scale s="<<s<<", C] dim="<<res.right.dim<<" type="<<res.type
                   <<" mult="<<res.multiplicity<<"\n";
            CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
            CHECK_EQUAL(2, res.right.dim);
            CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
            CHECK_EQUAL(2, res.multiplicity);
            CHECK(res.v0Computed);
            gsVector<real_t> v0ref(3); v0ref << 0,0,1;
            CHECK((res.v0 - v0ref).norm() <= 1e-10);
        }
        {
            AlmBranchProblem d4w = d4wBranchProblem(3.0,0.5,s);
            Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
            gsVector<real_t> U(3); U << 0,0,0.1;
            Branching::analysis res;
            const BStatus::type st = br.analyse(U, 0.1, true, res);
            gsInfo << "  [scale s="<<s<<", D] dim="<<res.right.dim<<" type="<<res.type
                   <<" mult="<<res.multiplicity<<"\n";
            CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
            CHECK_EQUAL(0, res.right.dim);
            CHECK_EQUAL((index_t)BType::Regular, (index_t)res.type);
            CHECK_EQUAL(0, res.multiplicity);
        }
    }
}

// ===========================================================================
// 15. Classification table (fixture F4)
// ===========================================================================
TEST(classification_table_linear)
{
    // diag(0,1,2), Fmu=e2 -> Simple/1
    {
        gsMatrix<real_t> K0 = gsMatrix<real_t>::Zero(3,3);
        K0(0,0)=0; K0(1,1)=1; K0(2,2)=2;
        gsVector<real_t> Fmu(3); Fmu << 0,1,0;
        AlmBranchProblem lp = linearBranchProblem(K0,Fmu);
        Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
        gsVector<real_t> U = gsVector<real_t>::Zero(3);
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,res);
        gsInfo << "  [F4 a] dim="<<res.right.dim<<" type="<<res.type<<" mult="<<res.multiplicity<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
        CHECK_EQUAL((index_t)BType::Simple,(index_t)res.type);
        CHECK_EQUAL(1, res.multiplicity);
        gsVector<real_t> v0ref(3); v0ref<<0,-1,0;
        CHECK((res.v0-v0ref).norm()<=1e-10);
    }
    // diag(0,1,2), Fmu=e1: 6-arg (tangent consistent with K0*e1=0, Ldot=0 forced since Fmu not in
    // range) -> TurningPoint/0. The 4-arg overload never returns TurningPoint: without a tangent,
    // F_mu in R(F_psi) is ASSUMED, so the SAME point classifies as Simple/1 instead, and the
    // non-zero multiplier is what exposes F_mu being, in fact, out of range.
    {
        gsMatrix<real_t> K0 = gsMatrix<real_t>::Zero(3,3);
        K0(0,0)=0; K0(1,1)=1; K0(2,2)=2;
        gsVector<real_t> Fmu(3); Fmu << 1,0,0;
        AlmBranchProblem lp = linearBranchProblem(K0,Fmu);
        {
            Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
            gsVector<real_t> U = gsVector<real_t>::Zero(3);
            gsVector<real_t> tangentU0(3); tangentU0 << 1,0,0;
            Branching::analysis res;
            const BStatus::type st = br.analyse(U,0.0,true,tangentU0,0.0,res);
            gsInfo << "  [F4 b, 6-arg] dim="<<res.right.dim<<" type="<<res.type<<" mult="<<res.multiplicity
                   <<" rule="<<res.rule<<" rangeResidual="<<res.rangeResidual<<"\n";
            CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
            CHECK(res.rangeVerified);
            CHECK_EQUAL((index_t)BRule::Ratio,(index_t)res.rule);
            CHECK_EQUAL((index_t)BType::TurningPoint,(index_t)res.type);
            CHECK_EQUAL(0, res.multiplicity);
            CHECK(!res.v0Computed);
        }
        {
            Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
            gsVector<real_t> U = gsVector<real_t>::Zero(3);
            Branching::analysis res;
            const BStatus::type st = br.analyse(U,0.0,true,res);
            gsInfo << "  [F4 b, 4-arg] dim="<<res.right.dim<<" type="<<res.type<<" mult="<<res.multiplicity
                   <<" v0Multiplier=("<<res.v0Multiplier.transpose()<<")\n";
            CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
            CHECK(!res.rangeVerified);
            CHECK_EQUAL((index_t)BRule::AssumedNoTangent,(index_t)res.rule);
            CHECK_EQUAL((index_t)BType::Simple,(index_t)res.type);
            CHECK_EQUAL(1, res.multiplicity);
            CHECK(res.v0Computed);
            if (res.v0Computed)
            {
                CHECK(res.v0.norm() <= 1e-12);
                CHECK_CLOSE(1.0, math::abs(res.v0Multiplier[0]), 1e-12);
            }
        }
    }
    // diag(0,0,1,3,5), Fmu=e3 -> Double/2
    {
        gsMatrix<real_t> K0 = gsMatrix<real_t>::Zero(5,5);
        K0(0,0)=0; K0(1,1)=0; K0(2,2)=1; K0(3,3)=3; K0(4,4)=5;
        gsVector<real_t> Fmu(5); Fmu << 0,0,1,0,0;
        AlmBranchProblem lp = linearBranchProblem(K0,Fmu);
        Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
        gsVector<real_t> U = gsVector<real_t>::Zero(5);
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,res);
        gsInfo << "  [F4 c] dim="<<res.right.dim<<" type="<<res.type<<" mult="<<res.multiplicity
               <<" gapRatio="<<res.right.gapRatio<<" block(2,2)="<<res.right.block(2,2)
               <<" sv(2)="<<res.right.singularValues[2]<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
        CHECK_EQUAL((index_t)BType::Double,(index_t)res.type);
        CHECK_EQUAL(2, res.multiplicity);
        CHECK(res.right.gapMeasured);
        CHECK(res.right.gapRatio <= 1e-10);
        CHECK(math::abs(res.right.block(2,2)) >= 1.0-1e-6);
        CHECK_CLOSE(1.0, res.right.singularValues[2], 1e-6);
        gsVector<real_t> v0ref(5); v0ref << 0,0,-1,0,0;
        CHECK((res.v0-v0ref).norm()<=1e-10);
    }
    // diag(0,0,0,1) with MaxKernelDim 3: Fmu=e4 -> HigherOrder/3; Fmu=e1 -> HigherOrder/2
    {
        gsMatrix<real_t> K0 = gsMatrix<real_t>::Zero(4,4);
        K0(3,3)=1;
        gsOptionList opt = Branching::defaultOptions();
        opt.setInt("MaxKernelDim",3);
        {
            gsVector<real_t> Fmu(4); Fmu << 0,0,0,1;
            AlmBranchProblem lp = linearBranchProblem(K0,Fmu);
            Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
            br.setOptions(opt);
            gsVector<real_t> U = gsVector<real_t>::Zero(4);
            Branching::analysis res;
            const BStatus::type st = br.analyse(U,0.0,true,res);
            gsInfo << "  [F4 d1] dim="<<res.right.dim<<" type="<<res.type<<" mult="<<res.multiplicity<<"\n";
            CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
            CHECK_EQUAL((index_t)BType::HigherOrder,(index_t)res.type);
            CHECK_EQUAL(3, res.multiplicity);
        }
        {
            // 6-arg, since F_mu = e1 is NOT in R(K0) = span(e4) here: without a tangent (4-arg) it
            // would be assumed in range, giving HigherOrder/3 instead of the /2 this row tests.
            gsVector<real_t> Fmu(4); Fmu << 1,0,0,0;
            AlmBranchProblem lp = linearBranchProblem(K0,Fmu);
            Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
            br.setOptions(opt);
            gsVector<real_t> U = gsVector<real_t>::Zero(4);
            gsVector<real_t> tangentU0(4); tangentU0 << 1,0,0,0;
            Branching::analysis res;
            const BStatus::type st = br.analyse(U,0.0,true,tangentU0,0.0,res);
            gsInfo << "  [F4 d2] dim="<<res.right.dim<<" type="<<res.type<<" mult="<<res.multiplicity
                   <<" rule="<<res.rule<<" rangeResidual="<<res.rangeResidual<<"\n";
            CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
            CHECK(res.rangeVerified);
            CHECK_EQUAL((index_t)BRule::Ratio,(index_t)res.rule);
            CHECK_EQUAL((index_t)BType::HigherOrder,(index_t)res.type);
            CHECK_EQUAL(2, res.multiplicity);
        }
    }
    // diag(0,0,0,1) with default MaxKernelDim 2 (d = p = 3 < n) -> Unresolved/-1
    {
        gsMatrix<real_t> K0 = gsMatrix<real_t>::Zero(4,4);
        K0(3,3)=1;
        gsVector<real_t> Fmu(4); Fmu << 0,0,0,1;
        AlmBranchProblem lp = linearBranchProblem(K0,Fmu);
        Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
        gsVector<real_t> U = gsVector<real_t>::Zero(4);
        Branching::analysis res;
        br.analyse(U,0.0,true,res);
        // outcome is printed, not asserted: for a saturated block (d == p < n) the classification
        // contract fixes only type (Unresolved) and multiplicity (-1), not the returned status.
        gsInfo << "  [F4 e] dim="<<res.right.dim<<" type="<<res.type<<" mult="<<res.multiplicity
               <<" outcome="<<res.outcome<<"\n";
        CHECK_EQUAL((index_t)BType::Unresolved,(index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
    // F1 run-A point with MaxKernelDim 1 (d = p = 2 < 3) -> Unresolved/-1, v0Computed false
    {
        AlmBranchProblem d4w = d4wBranchProblem();
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsOptionList opt = Branching::defaultOptions();
        opt.setInt("MaxKernelDim",1);
        br.setOptions(opt);
        gsVector<real_t> U(3); U << 0,0,0;
        Branching::analysis res;
        br.analyse(U,0.0,true,res);
        // outcome is printed, not asserted -- see the note above the previous block.
        gsInfo << "  [F1 MaxKernelDim1] dim="<<res.right.dim<<" type="<<res.type<<" mult="<<res.multiplicity
               <<" outcome="<<res.outcome<<"\n";
        CHECK_EQUAL((index_t)BType::Unresolved,(index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
        CHECK(!res.v0Computed);
    }
}

// ===========================================================================
// 16-17. FD step law (fixture F6)
// ===========================================================================
TEST(fd_step_law_first_differences)
{
    AlmBranchProblem er = expRidgeBranchProblem();
    Branching br(er.Jacobian, er.Forcing, "SimplicialLDLT");

    const gsVector<real_t> U = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
    const real_t L = 0.05;
    const gsVector<real_t> a  = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();
    const gsVector<real_t> bv = (gsVector<real_t>(3) << 0.5,-1.0,2.0).finished();

    const real_t eta = expRidgeEta(U,L,true);
    const real_t qa = expRidgeP().dot(a);
    const real_t qb = expRidgeP().dot(bv);

    const std::vector<real_t> steps = {1e-2, 2e-2};
    for (std::size_t i = 0; i != steps.size(); ++i)
    {
        const real_t eps = steps[i];
        gsOptionList opt = Branching::defaultOptions();
        opt.setReal("FDStep", eps);
        br.setOptions(opt);

        const real_t h = eps/a.norm();
        gsVector<real_t> fp, fm, fmm;
        br.Fpsipsi(U,L,a,bv,fp);
        br.FpsiMu(U,L,a,fm);
        br.Fmumu(U,L,fmm);

        const gsVector<real_t> fpClosed  = expRidgeFpsipsiFD(eta,qa,qb,h);
        const gsVector<real_t> fmClosed  = expRidgeFpsiMuFD(eta,qa,eps);
        const gsVector<real_t> fmmClosed = expRidgeFmumuFD(eta,eps);

        gsInfo << "  [F6 fd] eps="<<eps<<" Fpsipsi rel="<<(fp-fpClosed).norm()/fpClosed.norm()
               <<" FpsiMu rel="<<(fm-fmClosed).norm()/fmClosed.norm()
               <<" Fmumu rel="<<(fmm-fmmClosed).norm()/fmmClosed.norm()<<"\n";
        CHECK((fp-fpClosed).norm()/fpClosed.norm() <= 1e-10);
        CHECK((fm-fmClosed).norm()/fmClosed.norm() <= 1e-10);
        CHECK((fmm-fmmClosed).norm()/fmmClosed.norm() <= 1e-10);
    }

    // O(eps^2) truncation vs the EXACT (h->0) derivative
    {
        gsOptionList opt1 = Branching::defaultOptions(); opt1.setReal("FDStep", 1e-2);
        gsOptionList opt2 = Branching::defaultOptions(); opt2.setReal("FDStep", 2e-2);
        const gsVector<real_t> fpExact  = expRidgeFpsipsiExact(eta,qa,qb);
        const gsVector<real_t> fmExact  = expRidgeFpsiMuExact(eta,qa);
        const gsVector<real_t> fmmExact = expRidgeFmumuExact(eta);

        gsVector<real_t> fp1,fp2,fm1,fm2,fmm1,fmm2;
        br.setOptions(opt1); br.Fpsipsi(U,L,a,bv,fp1); br.FpsiMu(U,L,a,fm1); br.Fmumu(U,L,fmm1);
        br.setOptions(opt2); br.Fpsipsi(U,L,a,bv,fp2); br.FpsiMu(U,L,a,fm2); br.Fmumu(U,L,fmm2);

        const real_t rFp  = (fp2-fpExact).norm()/(fp1-fpExact).norm();
        const real_t rFm  = (fm2-fmExact).norm()/(fm1-fmExact).norm();
        const real_t rFmm = (fmm2-fmmExact).norm()/(fmm1-fmmExact).norm();
        gsInfo << "  [F6 fd] O(eps^2) ratios: Fpsipsi="<<rFp<<" FpsiMu="<<rFm<<" Fmumu="<<rFmm<<"\n";
        CHECK(rFp  >= 3.9); CHECK(rFp  <= 4.1);
        CHECK(rFm  >= 3.9); CHECK(rFm  <= 4.1);
        CHECK(rFmm >= 3.9); CHECK(rFmm <= 4.1);

        // default options: within 1e-8 relative of the exact derivative
        Branching brDef(er.Jacobian, er.Forcing, "SimplicialLDLT");
        gsVector<real_t> fpD, fmD, fmmD;
        brDef.Fpsipsi(U,L,a,bv,fpD); brDef.FpsiMu(U,L,a,fmD); brDef.Fmumu(U,L,fmmD);
        gsInfo << "  [F6 fd default] Fpsipsi rel err="<<(fpD-fpExact).norm()/fpExact.norm()<<"\n";
        CHECK((fpD-fpExact).norm()/fpExact.norm() <= 1e-8);
        CHECK((fmD-fmExact).norm()/fmExact.norm() <= 1e-8);
        CHECK((fmmD-fmmExact).norm()/fmmExact.norm() <= 1e-8);
    }

    // homogeneity: Fpsipsi(2a,b) == 2*Fpsipsi(a,b), bitwise, at FDStep = 1e-2
    {
        gsOptionList opt = Branching::defaultOptions();
        opt.setReal("FDStep", 1e-2);
        br.setOptions(opt);
        gsVector<real_t> f1, f2;
        br.Fpsipsi(U,L,a,bv,f1);
        br.Fpsipsi(U,L,2.0*a,bv,f2);
        const real_t diff = (f2 - 2.0*f1).cwiseAbs().maxCoeff();
        gsInfo << "  [F6 homog] 2*Fpsipsi(a,b)=("<<(2.0*f1).transpose()<<") Fpsipsi(2a,b)=("<<f2.transpose()
               <<") max|diff|="<<diff<<"\n";
        if (diff != 0.0)
            gsInfo << "  [F6 homog] NOTE: bitwise homogeneity does NOT hold exactly here -- "
                   << "the measured difference above is real, not rounding-tolerance noise\n";
        CHECK(diff == 0.0);
    }
}

TEST(fd_step_law_d3f)
{
    AlmBranchProblem er = expRidgeBranchProblem();
    Branching br(er.Jacobian, er.Forcing, "SimplicialLDLT");

    const gsVector<real_t> U = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
    const real_t L = 0.05;
    const gsVector<real_t> a  = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();
    const gsVector<real_t> bv = (gsVector<real_t>(3) << 0.5,-1.0,2.0).finished();
    const gsVector<real_t> d  = (gsVector<real_t>(3) << -1.0,0.5,1.0).finished();

    const real_t eta = expRidgeEta(U,L,true);
    const real_t qa = expRidgeP().dot(a);
    const real_t qb = expRidgeP().dot(bv);
    const real_t qd = expRidgeP().dot(d);

    const std::vector<real_t> steps = {2e-2, 4e-2};
    for (std::size_t i = 0; i != steps.size(); ++i)
    {
        const real_t eps3 = steps[i];
        gsOptionList opt = Branching::defaultOptions();
        opt.setReal("FDStep3", eps3);
        br.setOptions(opt);

        const real_t maxab = math::max(a.norm(), bv.norm());
        const real_t h = eps3/maxab;
        gsVector<real_t> dab, dba, daa;
        br.D3F(U,L,a,bv,d,dab);
        br.D3F(U,L,bv,a,d,dba);
        br.D3F(U,L,a,a,d,daa);

        const gsVector<real_t> dabClosed = expRidgeD3FD(eta,qa,qb,qd,h);
        const gsVector<real_t> dbaClosed = expRidgeD3FD(eta,qb,qa,qd,h);
        const real_t haa = eps3/a.norm();
        const gsVector<real_t> daaClosed = expRidgeD3FD(eta,qa,qa,qd,haa);

        gsInfo << "  [F6 D3F] eps3="<<eps3<<" dab rel="<<(dab-dabClosed).norm()/dabClosed.norm()
               <<" dba rel="<<(dba-dbaClosed).norm()/dbaClosed.norm()
               <<" daa rel="<<(daa-daaClosed).norm()/daaClosed.norm()<<"\n";
        CHECK((dab-dabClosed).norm()/dabClosed.norm() <= 1e-9);
        CHECK((dba-dbaClosed).norm()/dbaClosed.norm() <= 1e-9);
        CHECK((daa-daaClosed).norm()/daaClosed.norm() <= 1e-9);
    }

    // O(eps3^2): err(4e-2)/err(2e-2) in [3.9,4.1]
    {
        gsOptionList opt1 = Branching::defaultOptions(); opt1.setReal("FDStep3", 2e-2);
        gsOptionList opt2 = Branching::defaultOptions(); opt2.setReal("FDStep3", 4e-2);
        const gsVector<real_t> exact = expRidgeD3Exact(eta,qa,qb,qd);
        gsVector<real_t> d1, d2;
        br.setOptions(opt1); br.D3F(U,L,a,bv,d,d1);
        br.setOptions(opt2); br.D3F(U,L,a,bv,d,d2);
        const real_t ratio = (d2-exact).norm()/(d1-exact).norm();
        gsInfo << "  [F6 D3F] err(2e-2)="<<(d1-exact).norm()<<" err(4e-2)="<<(d2-exact).norm()<<" ratio="<<ratio<<"\n";
        CHECK(ratio >= 3.9);
        CHECK(ratio <= 4.1);
    }

    // default options: within 1e-6 relative of the exact D^3
    {
        Branching brDef(er.Jacobian, er.Forcing, "SimplicialLDLT");
        gsVector<real_t> dd;
        brDef.D3F(U,L,a,bv,d,dd);
        const gsVector<real_t> exact = expRidgeD3Exact(eta,qa,qb,qd);
        gsInfo << "  [F6 D3F default] rel err="<<(dd-exact).norm()/exact.norm()<<"\n";
        CHECK((dd-exact).norm()/exact.norm() <= 1e-6);
    }

    // D3F(2a,2b,d) == 4*D3F(a,b,d) to 1e-13 relative
    {
        gsOptionList opt = Branching::defaultOptions();
        opt.setReal("FDStep3", 2e-2);
        br.setOptions(opt);
        gsVector<real_t> d1, d2;
        br.D3F(U,L,a,bv,d,d1);
        br.D3F(U,L,2.0*a,2.0*bv,d,d2);
        gsInfo << "  [F6 D3F homog] rel diff="<<(d2-4.0*d1).norm()/(4.0*d1).norm()<<"\n";
        CHECK((d2-4.0*d1).norm()/(4.0*d1).norm() <= 1e-13);
    }
}

// ===========================================================================
// 18. honourL contract
// ===========================================================================
TEST(jacobian_must_honour_L)
{
    // F6: honouring vs ignoring L
    {
        AlmBranchProblem honour = expRidgeBranchProblem(true);
        AlmBranchProblem ignore = expRidgeBranchProblem(false);
        Branching brH(honour.Jacobian, honour.Forcing, "SimplicialLDLT");
        Branching brI(ignore.Jacobian, ignore.Forcing, "SimplicialLDLT");

        const gsVector<real_t> U = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
        const real_t L = 0.05;
        const gsVector<real_t> a = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();

        const real_t eta = expRidgeEta(U,L,true);
        const real_t qa = expRidgeP().dot(a);
        const gsVector<real_t> exact = expRidgeFpsiMuExact(eta,qa);

        gsVector<real_t> fh, fi;
        brH.FpsiMu(U,L,a,fh);
        brI.FpsiMu(U,L,a,fi);
        gsInfo << "  [honourL] honour=("<<fh.transpose()<<") ignore=("<<fi.transpose()<<")\n";
        CHECK((fh-exact).norm()/exact.norm() <= 1e-8);
        CHECK(fi.cwiseAbs().maxCoeff() == 0.0);
        CHECK((fh-fi).norm() >= 0.5*exact.norm());
    }
    // F1 contrast: Fpsipsi agrees between the two variants to 1e-12 relative at FDStep=1e-2
    {
        AlmBranchProblem honour = d4wBranchProblem(3.0,0.5,1.0,true);
        AlmBranchProblem ignore = d4wBranchProblem(3.0,0.5,1.0,false);
        Branching brH(honour.Jacobian, honour.Forcing, "SimplicialLDLT");
        Branching brI(ignore.Jacobian, ignore.Forcing, "SimplicialLDLT");
        gsOptionList opt = Branching::defaultOptions();
        opt.setReal("FDStep", 1e-2);
        brH.setOptions(opt);
        brI.setOptions(opt);

        const gsVector<real_t> U = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
        const real_t L = 0.05;
        const gsVector<real_t> a  = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();
        const gsVector<real_t> bv = (gsVector<real_t>(3) << 0.5,-1.0,2.0).finished();

        gsVector<real_t> fh, fi;
        brH.Fpsipsi(U,L,a,bv,fh);
        brI.Fpsipsi(U,L,a,bv,fi);
        gsInfo << "  [F1 honourL contrast] Fpsipsi honour=("<<fh.transpose()<<") ignore=("<<fi.transpose()
               <<") rel diff="<<(fh-fi).norm()/fh.norm()<<"\n";
        CHECK((fh-fi).norm()/fh.norm() <= 1e-12);
    }
}

// ===========================================================================
// 19. Callback counts and zero directions
// ===========================================================================
TEST(callback_counts_and_zero_directions)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    BranchCallProbe probe(d4w);
    Branching br(probe.jacobian(), probe.forcing(), "SimplicialLDLT");

    const gsVector<real_t> U  = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
    const real_t L = 0.05;
    const gsVector<real_t> a  = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();
    const gsVector<real_t> bv = (gsVector<real_t>(3) << 0.5,-1.0,2.0).finished();
    const gsVector<real_t> d  = (gsVector<real_t>(3) << -1.0,0.5,1.0).finished();

    gsVector<real_t> r;
    probe.reset(); br.Fmu(U,L,r);
    CHECK_EQUAL(1, probe.forcingCalls()); CHECK_EQUAL(0, probe.jacCalls());

    probe.reset(); br.Fmumu(U,L,r);
    CHECK_EQUAL(2, probe.forcingCalls());

    probe.reset(); br.FpsiMu(U,L,a,r);
    CHECK_EQUAL(2, probe.jacCalls());

    probe.reset(); br.Fpsipsi(U,L,a,bv,r);
    CHECK_EQUAL(2, probe.jacCalls());

    probe.reset(); br.D3F(U,L,a,bv,d,r);
    CHECK_EQUAL(4, probe.jacCalls());

    // Force-constructor path: Force = -F_mu(U,L) of F1, i.e. exactly the fixture's own forcing
    // value at the test point.
    gsVector<real_t> Force(3);
    d4w.Forcing(U,L,Force);
    BranchCallProbe probeJacOnly(d4w);
    Branching brForce(probeJacOnly.jacobian(), Force, "SimplicialLDLT");
    gsVector<real_t> FmuC, FmumuC;
    probeJacOnly.reset(); brForce.Fmu(U,L,FmuC);
    CHECK_EQUAL(0, probeJacOnly.jacCalls());
    CHECK((FmuC + Force).cwiseAbs().maxCoeff() == 0.0);
    probeJacOnly.reset(); brForce.Fmumu(U,L,FmumuC);
    CHECK_EQUAL(0, probeJacOnly.jacCalls());
    CHECK_EQUAL(0.0, FmumuC.norm());

    // a == 0 in Fpsipsi, FpsiMu, D3F; b == 0 in D3F: zero vector, 0 callbacks
    const gsVector<real_t> zero = gsVector<real_t>::Zero(3);
    probe.reset(); br.Fpsipsi(U,L,zero,bv,r);
    CHECK_EQUAL(0, probe.jacCalls());
    CHECK(r.cwiseAbs().maxCoeff() == 0.0);
    probe.reset(); br.FpsiMu(U,L,zero,r);
    CHECK_EQUAL(0, probe.jacCalls());
    CHECK(r.cwiseAbs().maxCoeff() == 0.0);
    probe.reset(); br.D3F(U,L,zero,bv,d,r);
    CHECK_EQUAL(0, probe.jacCalls());
    CHECK(r.cwiseAbs().maxCoeff() == 0.0);
    probe.reset(); br.D3F(U,L,a,zero,d,r);
    CHECK_EQUAL(0, probe.jacCalls());
    CHECK(r.cwiseAbs().maxCoeff() == 0.0);
}

// ===========================================================================
// 20. Invalid input / assembly failure
// ===========================================================================
TEST(invalid_input_and_assembly_failure)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    const gsVector<real_t> U = gsVector<real_t>::Zero(3);

    // Force-ctor with Force.size() 2 for n = 3 (analyse and Fmu)
    {
        gsVector<real_t> Force2(2); Force2 << 1.0, 2.0;
        Branching br(d4w.Jacobian, Force2, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,res);
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
        gsVector<real_t> r;
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fmu(U,0.0,r));
    }
    // empty jac (analyse, Fpsipsi)
    {
        Branching::BranchJacobian_t emptyJac;
        Branching br(emptyJac, d4w.Forcing, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,res);
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
        gsVector<real_t> a(3); a<<1,0,0;
        gsVector<real_t> r;
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fpsipsi(U,0.0,a,a,r));
    }
    // forcing-ctor with an empty forcing (Fmu)
    {
        Branching::ALForce_t emptyForcing;
        Branching br(d4w.Jacobian, emptyForcing, "SimplicialLDLT");
        gsVector<real_t> r;
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fmu(U,0.0,r));
    }
    // solver "NoSuchSolver" (analyse)
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "NoSuchSolver");
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,res);
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
    // MaxKernelDim 0
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsOptionList opt = Branching::defaultOptions();
        opt.setInt("MaxKernelDim", 0);
        br.setOptions(opt);
        gsSparseMatrix<real_t> K;
        d4w.Jacobian(U,0.0,K);
        Branching::kernelResult kr;
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.computeKernel(K,false,kr));
    }
    // a of size 2 (Fpsipsi)
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsVector<real_t> a2(2); a2<<1,0;
        gsVector<real_t> full(3); full<<1,0,0;
        gsVector<real_t> r;
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fpsipsi(U,0.0,a2,full,r));
    }
    // d of size 2 (D3F)
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsVector<real_t> full(3); full<<1,0,0;
        gsVector<real_t> d2(2); d2<<1,0;
        gsVector<real_t> r;
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.D3F(U,0.0,full,full,d2,r));
    }
    // U containing NaN (analyse)
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsVector<real_t> Unan(3); Unan << std::numeric_limits<real_t>::quiet_NaN(), 0.0, 0.0;
        Branching::analysis res;
        const BStatus::type st = br.analyse(Unan,0.0,true,res);
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
    // tangentU0 of size 2 in the 6-argument analyse at the run-A point
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsVector<real_t> tangent2(2); tangent2 << 1,0;
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,tangent2,1.0,res);
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
    // computeKernel on a 3x2 matrix
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsSparseMatrix<real_t> K32(3,2);
        Branching::kernelResult kr;
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.computeKernel(K32,false,kr));
    }

    // -- AssemblyFailed --
    // jac returning false
    {
        Branching::BranchJacobian_t jacFalse =
            [](const gsVector<real_t> &, const real_t, gsSparseMatrix<real_t> &) -> bool { return false; };
        Branching br(jacFalse, d4w.Forcing, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,res);
        gsInfo << "  [invalid] jac false -> outcome="<<res.outcome<<"\n";
        CHECK_EQUAL((index_t)BStatus::AssemblyFailed, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
    // jac throwing std::runtime_error
    {
        Branching::BranchJacobian_t jacThrow =
            [](const gsVector<real_t> &, const real_t, gsSparseMatrix<real_t> &) -> bool
            { throw std::runtime_error("boom"); };
        Branching br(jacThrow, d4w.Forcing, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,res);
        gsInfo << "  [invalid] jac throw -> outcome="<<res.outcome<<"\n";
        CHECK_EQUAL((index_t)BStatus::AssemblyFailed, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
    // jac returning a 2x2 for n = 3
    {
        Branching::BranchJacobian_t jacWrongSize =
            [](const gsVector<real_t> &, const real_t, gsSparseMatrix<real_t> & K) -> bool
            { K.resize(2,2); K.setZero(); K.makeCompressed(); return true; };
        Branching br(jacWrongSize, d4w.Forcing, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,res);
        CHECK_EQUAL((index_t)BStatus::AssemblyFailed, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
    // forcing returning false (Fmu)
    {
        Branching::ALForce_t forcingFalse =
            [](const gsVector<real_t> &, const real_t, gsVector<real_t> &) -> bool { return false; };
        Branching br(d4w.Jacobian, forcingFalse, "SimplicialLDLT");
        gsVector<real_t> r;
        CHECK_EQUAL((index_t)BStatus::AssemblyFailed, (index_t)br.Fmu(U,0.0,r));
    }
}

// ===========================================================================
// 21. No tangent, genuinely in range (F3): the 4-argument overload's own AssumedNoTangent rule
// ===========================================================================
TEST(runE_two_cylinder_no_tangent_assumed_double)
{
    // Without a tangent, F_mu in R(F_psi) is ASSUMED (pde2path's qswibra), so the two-cylinder
    // point -- which the 6-arg overload (runE_two_cylinder_multiplicity_one) correctly reads as
    // DoubleKernelMultiplicityOne --
    // is read as Double/2 here instead: the 4-arg overload never returns DoubleKernelMultiplicityOne.
    AlmBranchProblem tc = twoCylinderBranchProblem();
    Branching br(tc.Jacobian, tc.Forcing, "SimplicialLDLT");
    gsVector<real_t> U(2); U << 0,0;
    Branching::analysis res;
    const BStatus::type st = br.analyse(U, 1.0, true, res);
    gsInfo << "  [runE 4-arg] outcome="<<res.outcome<<" type="<<res.type<<" mult="<<res.multiplicity
           <<" rule="<<res.rule<<" tangentLoadShare="<<res.tangentLoadShare<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
    CHECK_EQUAL(2, res.multiplicity);
    CHECK_EQUAL((index_t)BRule::AssumedNoTangent, (index_t)res.rule);
    CHECK(res.FmuInRange);
    CHECK(!res.rangeVerified);
    CHECK_EQUAL(-1.0, res.tangentLoadShare);
    CHECK(res.v0Computed);
    CHECK(res.v0.norm() <= 1e-12);
    CHECK_CLOSE(2.0*math::sqrt(2.0), res.v0Multiplier.norm(), 1e-12);
    CHECK_CLOSE(2.0*math::sqrt(2.0), res.rangeResidualAbs, 1e-12);
}

// ===========================================================================
// 22. Fixture F7: the round-off F_mu case (CH reproduction)
// ===========================================================================
TEST(roundoff_Fmu_trivial_branch_double)
{
    const real_t noise = 1e-17;
    AlmBranchProblem f7 = roundoffFmuBranchProblem(3.0, noise);
    Branching br(f7.Jacobian, f7.Forcing, "SimplicialLDLT");
    gsVector<real_t> U = gsVector<real_t>::Zero(4);
    gsVector<real_t> tangentU0 = gsVector<real_t>::Zero(4);
    Branching::analysis res;
    const BStatus::type st = br.analyse(U, 0.0, true, tangentU0, 1.0, res);
    gsInfo << "  [F7 R] outcome="<<res.outcome<<" right.dim="<<res.right.dim
           <<" right.block.cols()="<<res.right.block.cols()<<" tangentLoadShare="<<res.tangentLoadShare
           <<" rule="<<res.rule<<" type="<<res.type<<" mult="<<res.multiplicity
           <<" v0=("<<res.v0.transpose()<<") rangeResidualNorm="<<res.rangeResidualNorm
           <<" rangeResidual="<<res.rangeResidual<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK_EQUAL(2, res.right.dim);
    CHECK_EQUAL(3, res.right.block.cols());
    CHECK_EQUAL(1.0, res.tangentLoadShare);
    CHECK_EQUAL((index_t)BRule::Tangent, (index_t)res.rule);
    CHECK(res.rangeVerified);
    CHECK(res.FmuInRange);
    CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
    CHECK_EQUAL(2, res.multiplicity);
    CHECK(res.v0Computed);
    gsVector<real_t> v0ref(4); v0ref << 0,0,-0.35,1.0/6.0; v0ref *= noise;
    const real_t v0MultRef = noise*math::sqrt(0.05);
    if (res.v0Computed)
    {
        gsInfo << "  [F7 R] v0ref=("<<v0ref.transpose()<<")\n";
        CHECK(res.v0.norm() <= 1e-15);
        CHECK((res.v0 - v0ref).norm() <= 1e-6*v0ref.norm());
        CHECK_CLOSE(v0MultRef, res.v0Multiplier.norm(), 1e-6*v0MultRef);
    }

    const real_t rangeResidualNormRef = math::sqrt(0.05/0.79);
    CHECK_CLOSE(rangeResidualNormRef, res.rangeResidualNorm, 1e-6*rangeResidualNormRef);

    const real_t rangeResidualAbsRef = noise*math::sqrt(0.05);
    CHECK_CLOSE(rangeResidualAbsRef, res.rangeResidualAbs, 1e-6*rangeResidualAbsRef);

    // Cross-check: Udot = 0 and Ldot = 1 give v = Udot/Ldot = 0, and projecting out the right
    // kernel leaves it 0, while v^(0) is the non-zero round-off vector above. The ratio is
    // ||0 - v^(0)|| / max(||v^(0)||,0) = ||v^(0)||/||v^(0)|| = 1 exactly (a number divided by
    // itself is bitwise 1 in IEEE754), not "small": a zero Udot carries no information about v^(0),
    // which is decided entirely by F_mu. Meaningful only once v^(0) itself was computed.
    if (res.v0Computed)
    {
        CHECK(res.v0FromTangentComputed);
        CHECK_EQUAL(1.0, res.v0TangentRelDiff);
    }

    // Witness that keeps the fixture discriminating: the ratio-alone rule would have read this as
    // "not in range" (rangeResidual well above RangeTol = 1e-4).
    CHECK(res.rangeResidual >= 1e-2);

    // 4-arg overload on the same point: no tangent, F_mu in R(F_psi) assumed -- v0 is unaffected
    // (it comes from the bordered solve of -F_mu, never from the tangent).
    Branching::analysis res4;
    const BStatus::type st4 = br.analyse(U, 0.0, true, res4);
    gsInfo << "  [F7 R 4-arg] type="<<res4.type<<" mult="<<res4.multiplicity<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st4);
    CHECK_EQUAL((index_t)BType::Double, (index_t)res4.type);
    CHECK_EQUAL(2, res4.multiplicity);
    CHECK(!res4.rangeVerified);
    CHECK_EQUAL(-1.0, res4.tangentLoadShare);
    CHECK(res4.v0Computed);
    if (res4.v0Computed)
        CHECK((res4.v0 - v0ref).norm() <= 1e-6*v0ref.norm());

    // Scale-freeness of the defect: the ratio between the kernel and non-kernel parts of the noise
    // does not shrink with the noise magnitude, so rangeResidualNorm is unchanged.
    AlmBranchProblem f7b = roundoffFmuBranchProblem(3.0, 1e-13);
    Branching brb(f7b.Jacobian, f7b.Forcing, "SimplicialLDLT");
    Branching::analysis resb;
    const BStatus::type stb = brb.analyse(U, 0.0, true, tangentU0, 1.0, resb);
    gsInfo << "  [F7 R noise=1e-13] type="<<resb.type<<" mult="<<resb.multiplicity
           <<" rangeResidualNorm="<<resb.rangeResidualNorm<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)stb);
    CHECK_EQUAL((index_t)BType::Double, (index_t)resb.type);
    CHECK_EQUAL(2, resb.multiplicity);
    CHECK_CLOSE(rangeResidualNormRef, resb.rangeResidualNorm, 1e-6*rangeResidualNormRef);
}

// ===========================================================================
// 23. Tilted incoming tangent: units/joint-scale invariance of the load share
// ===========================================================================
TEST(tilted_tangent_load_share_joint_scale_invariance)
{
    gsMatrix<real_t> K0 = gsMatrix<real_t>::Zero(4,4);
    K0(2,2)=1; K0(3,3)=2;
    gsVector<real_t> Fmu(4); Fmu << 0,0,1,1;
    AlmBranchProblem lp = linearBranchProblem(K0,Fmu);

    const gsVector<real_t> tangentBase = (gsVector<real_t>(4) << 0.3,-0.4,-1.0,-0.5).finished();
    // nrm = sqrt(0.09+0.16+1+0.25+1) = sqrt(2.5)
    const real_t shareRef = 1.0/math::sqrt(2.5);
    gsVector<real_t> v0c1;

    // share is invariant under a joint rescaling (c*Udot,c*Ldot), any c != 0, including a sign flip.
    const std::vector<real_t> cs = {1.0, 1e-3, 1e3, -1.0, -1e3};
    for (std::size_t i = 0; i != cs.size(); ++i)
    {
        const real_t c = cs[i];
        Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
        gsVector<real_t> U = gsVector<real_t>::Zero(4);
        gsVector<real_t> tU = c*tangentBase;
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,tU,c,res);
        gsInfo << "  [T c="<<c<<"] type="<<res.type<<" mult="<<res.multiplicity
               <<" tangentLoadShare="<<res.tangentLoadShare<<" rule="<<res.rule
               <<" v0TangentRelDiff="<<res.v0TangentRelDiff<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
        CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
        CHECK_EQUAL(2, res.multiplicity);
        CHECK(res.rangeVerified);
        CHECK_EQUAL((index_t)BRule::Tangent, (index_t)res.rule);
        CHECK_CLOSE(shareRef, res.tangentLoadShare, 1e-15*shareRef);
        CHECK(res.v0TangentRelDiff <= 1e-12);
        CHECK(res.v0Computed);
        if (i == 0)
        {
            gsVector<real_t> v0ref(4); v0ref << 0,0,-1,-0.5;
            CHECK(res.v0.size() == 4 && (res.v0 - v0ref).norm() <= 1e-10);
            v0c1 = res.v0;
        }
        else if (res.v0Computed)
            CHECK(res.v0 == v0c1); // v^(0) solves the bordered system for -F_mu: independent of the tangent

    }

    // Units caveat: scaling Udot alone (not Ldot) mixes the units of U and L and moves the share
    // far below LoadShareTol, but the fallback still classifies the point correctly.
    {
        Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
        gsVector<real_t> U = gsVector<real_t>::Zero(4);
        gsVector<real_t> tU = 1e3*tangentBase;
        Branching::analysis res;
        const BStatus::type st = br.analyse(U,0.0,true,tU,1.0,res);
        const real_t shareBig = 1.0/math::sqrt(1500001.0);
        gsInfo << "  [T Udot x1e3] tangentLoadShare="<<res.tangentLoadShare<<" (expect "<<shareBig
               <<") rule="<<res.rule<<" type="<<res.type<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
        CHECK_CLOSE(shareBig, res.tangentLoadShare, 1e-15*shareBig);
        CHECK(res.rangeVerified);
        CHECK_EQUAL((index_t)BRule::Ratio, (index_t)res.rule);
        CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
        CHECK_EQUAL(2, res.multiplicity);
    }
}

// ===========================================================================
// 24. Two-cylinder secant: the range decision is metric-free (no arclength weight zeta)
// ===========================================================================
TEST(two_cylinder_secant_not_in_range_metric_free)
{
    // Secant along x = y, arclength step Delta = 0.02, on the ellipse family (sin th, +-sin th, cos th)
    // through (0,0;1): Udot = (sin D, sin D), Ldot = 1-cos D = 2 sin^2(D/2) (cancellation-safe).
    AlmBranchProblem tc = twoCylinderBranchProblem();
    const real_t delta = 0.02;
    const real_t sinD = math::sin(delta);
    const real_t Ldot = 2.0*math::sin(delta/2.0)*math::sin(delta/2.0);
    const gsVector<real_t> tangentBase = (gsVector<real_t>(2) << sinD, sinD).finished();
    const real_t shareRef = Ldot/math::sqrt(2.0*sinD*sinD + Ldot*Ldot);
    gsInfo << "  [secant] Ldot="<<Ldot<<" shareRef="<<shareRef<<"\n";
    CHECK(shareRef < 1e-2);

    // Fixture witness: a zeta = 10 weighted share (an arclength metric weight, NOT what the helper
    // computes) would cross LoadShareTol and wrongly take the Tangent rule.
    const real_t zeta = 10.0;
    const real_t shareZeta = zeta*Ldot/math::sqrt(2.0*sinD*sinD + zeta*zeta*Ldot*Ldot);
    gsInfo << "  [secant] shareZeta(zeta=10)="<<shareZeta<<"\n";
    CHECK(shareZeta > 1e-2);

    const std::vector<real_t> cs = {1.0, 1e3, -1e-3};
    for (std::size_t i = 0; i != cs.size(); ++i)
    {
        const real_t c = cs[i];
        Branching br(tc.Jacobian, tc.Forcing, "SimplicialLDLT");
        gsVector<real_t> U(2); U << 0,0;
        gsVector<real_t> tU = c*tangentBase;
        Branching::analysis res;
        const BStatus::type st = br.analyse(U, 1.0, true, tU, c*Ldot, res);
        gsInfo << "  [secant c="<<c<<"] tangentLoadShare="<<res.tangentLoadShare<<" rule="<<res.rule
               <<" type="<<res.type<<" mult="<<res.multiplicity<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
        CHECK_CLOSE(shareRef, res.tangentLoadShare, 1e-12*shareRef);
        CHECK(res.rangeVerified);
        CHECK_EQUAL((index_t)BRule::Ratio, (index_t)res.rule);
        CHECK_EQUAL((index_t)BType::DoubleKernelMultiplicityOne, (index_t)res.type);
        CHECK_EQUAL(1, res.multiplicity);
        CHECK(!res.v0Computed);
    }
}

// ===========================================================================
// 25. Non-finite inputs rejected: analyse() and computeKernel()
// ===========================================================================
TEST(nonfinite_inputs_rejected_analyse)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    BranchCallProbe probe(d4w);
    Branching br(probe.jacobian(), probe.forcing(), "SimplicialLDLT");

    const gsVector<real_t> U = gsVector<real_t>::Zero(3);
    gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;
    const real_t nan = std::numeric_limits<real_t>::quiet_NaN();
    const real_t inf = std::numeric_limits<real_t>::infinity();

    // L = NaN (6-arg)
    {
        probe.reset();
        Branching::analysis res;
        const BStatus::type st = br.analyse(U, nan, true, tangentU0, 1.0, res);
        gsInfo << "  [nonfinite] L=NaN -> st="<<st<<" jac="<<probe.jacCalls()<<" forcing="<<probe.forcingCalls()<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
        CHECK_EQUAL(0, probe.jacCalls());
        CHECK_EQUAL(0, probe.forcingCalls());
    }
    // L = +Inf (4-arg)
    {
        probe.reset();
        Branching::analysis res;
        const BStatus::type st = br.analyse(U, inf, true, res);
        gsInfo << "  [nonfinite] L=+Inf (4-arg) -> st="<<st<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
        CHECK_EQUAL(0, probe.jacCalls());
        CHECK_EQUAL(0, probe.forcingCalls());
    }
    // tangentU0 = (NaN,0,0), tangentL0 = 1
    {
        probe.reset();
        gsVector<real_t> tU(3); tU << nan,0,0;
        Branching::analysis res;
        const BStatus::type st = br.analyse(U, 0.0, true, tU, 1.0, res);
        gsInfo << "  [nonfinite] tangentU0 NaN -> st="<<st<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
        CHECK_EQUAL(0, probe.jacCalls());
        CHECK_EQUAL(0, probe.forcingCalls());
    }
    // tangentL0 = NaN
    {
        probe.reset();
        Branching::analysis res;
        const BStatus::type st = br.analyse(U, 0.0, true, tangentU0, nan, res);
        gsInfo << "  [nonfinite] tangentL0 NaN -> st="<<st<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
        CHECK_EQUAL(0, probe.jacCalls());
        CHECK_EQUAL(0, probe.forcingCalls());
    }
    // tangentL0 = +Inf
    {
        probe.reset();
        Branching::analysis res;
        const BStatus::type st = br.analyse(U, 0.0, true, tangentU0, inf, res);
        gsInfo << "  [nonfinite] tangentL0 +Inf -> st="<<st<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
        CHECK_EQUAL(0, probe.jacCalls());
        CHECK_EQUAL(0, probe.forcingCalls());
    }
    // zero tangent
    {
        probe.reset();
        gsVector<real_t> tU(3); tU << 0,0,0;
        Branching::analysis res;
        const BStatus::type st = br.analyse(U, 0.0, true, tU, 0.0, res);
        gsInfo << "  [nonfinite] zero tangent -> st="<<st<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
        CHECK_EQUAL(0, probe.jacCalls());
        CHECK_EQUAL(0, probe.forcingCalls());
    }
    // overflowing tangent: (U-dot)^2 overflows the Euclidean norm
    {
        probe.reset();
        gsVector<real_t> tU(3); tU << 1e200,0,0;
        Branching::analysis res;
        const BStatus::type st = br.analyse(U, 0.0, true, tU, 1.0, res);
        gsInfo << "  [nonfinite] overflowing tangent -> st="<<st<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
        CHECK_EQUAL(0, probe.jacCalls());
        CHECK_EQUAL(0, probe.forcingCalls());
    }
    // LoadShareTol / ZeroForceTol / RangeTol, each NaN and each -1, one at a time, valid tangent
    {
        const char * names[3] = {"LoadShareTol","ZeroForceTol","RangeTol"};
        const std::vector<real_t> bad = {nan, real_t(-1)};
        for (index_t oi = 0; oi != 3; ++oi)
            for (std::size_t bi = 0; bi != bad.size(); ++bi)
            {
                probe.reset();
                gsOptionList opt = Branching::defaultOptions();
                opt.setReal(names[oi], bad[bi]);
                br.setOptions(opt);
                Branching::analysis res;
                const BStatus::type st = br.analyse(U, 0.0, true, tangentU0, 1.0, res);
                gsInfo << "  [nonfinite] "<<names[oi]<<"="<<bad[bi]<<" -> st="<<st<<"\n";
                CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
                CHECK_EQUAL((index_t)st, (index_t)res.outcome);
                CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
                CHECK_EQUAL(-1, res.multiplicity);
                CHECK_EQUAL(0, probe.jacCalls());
                CHECK_EQUAL(0, probe.forcingCalls());
            }
        br.setOptions(Branching::defaultOptions());
    }
    // Overflowed noise floor: J constant and finite (assembly and kernel are fine), but
    // U.norm() overflows (squaredNorm of 1e200 overflows a double), and so does the floor.
    {
        gsMatrix<real_t> K0 = gsMatrix<real_t>::Zero(4,4);
        K0(2,2)=1; K0(3,3)=2;
        gsVector<real_t> Fmu4(4); Fmu4 << 0,0,1,1;
        AlmBranchProblem lp = linearBranchProblem(K0,Fmu4);
        Branching brF(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
        gsVector<real_t> Ubig(4); Ubig << 1e200,0,0,0;
        gsVector<real_t> tU(4); tU << 1,0,0,0;
        Branching::analysis res;
        const BStatus::type st = brF.analyse(Ubig, 0.0, true, tU, 0.0, res);
        gsInfo << "  [nonfinite] overflowed noise floor -> st="<<st<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
    // Forcing callback returning (Inf,0,0) -> AssemblyFailed
    {
        Branching::ALForce_t forcingInf =
            [inf](const gsVector<real_t> &, const real_t, gsVector<real_t> & result) -> bool
            { result.resize(3); result << inf,0,0; return true; };
        Branching brInf(d4w.Jacobian, forcingInf, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = brInf.analyse(U, 0.0, true, res);
        gsInfo << "  [nonfinite] forcing (Inf,0,0) -> st="<<st<<"\n";
        CHECK_EQUAL((index_t)BStatus::AssemblyFailed, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
    // Jacobian one NaN entry, placed ON THE DIAGONAL (read by a self-adjoint-only solver
    // regardless of which triangle it trusts): the status contract deliberately does not pin
    // InvalidInput vs FactorizationFailed here -- see the `status` doxygen.
    {
        Branching::BranchJacobian_t jacDiagNaN =
            [nan](const gsVector<real_t> &, const real_t, gsSparseMatrix<real_t> & K) -> bool
            {
                gsMatrix<real_t> Kd = gsMatrix<real_t>::Identity(3,3);
                Kd(1,1) = nan;
                toSparseDense(Kd, K);
                return true;
            };
        Branching brNaN(jacDiagNaN, d4w.Forcing, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = brNaN.analyse(U, 0.0, true, res);
        gsInfo << "  [nonfinite] Jacobian one NaN entry (diagonal) -> st="<<st<<"\n";
        CHECK(st == BStatus::InvalidInput || st == BStatus::FactorizationFailed);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
    // A NaN confined to the STRICTLY UPPER triangle is invisible to SimplicialLDLT<...,Lower>
    // during factorisation (it reads only the lower triangle plus diagonal), so the shift ladder's
    // own finiteness test does not see it: the factorisation and its first-sweep solve of a
    // well-conditioned identity-like matrix both succeed. The finiteness guard on the dense
    // kernel-residual product Z = M*V (which multiplies the FULL matrix, both triangles) is what
    // reports InvalidInput at the kernel stage. Without that guard the call still fails later, as
    // FactorizationFailed rather than InvalidInput. Every other "one NaN entry" case above places its NaN
    // where the solver itself already reads it, so this is the only one that isolates this guard.
    {
        Branching::BranchJacobian_t jacTriangleNaN =
            [nan](const gsVector<real_t> &, const real_t, gsSparseMatrix<real_t> & K) -> bool
            {
                gsMatrix<real_t> Kd = gsMatrix<real_t>::Identity(3,3);
                Kd(0,1) = nan; // strictly upper, NOT mirrored to (1,0)
                toSparseDense(Kd, K);
                return true;
            };
        Branching brTri(jacTriangleNaN, d4w.Forcing, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = brTri.analyse(U, 0.0, true, res);
        gsInfo << "  [nonfinite] Jacobian one-triangle NaN (not mirrored) -> st="<<st<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }
}

// ===========================================================================
// 26. Non-finite inputs rejected: the finite-difference kit
// ===========================================================================
TEST(nonfinite_inputs_rejected_fd_kit)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    BranchCallProbe probe(d4w);
    Branching br(probe.jacobian(), probe.forcing(), "SimplicialLDLT");

    const gsVector<real_t> U = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
    const real_t L = 0.05;
    const gsVector<real_t> a  = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();
    const gsVector<real_t> bv = (gsVector<real_t>(3) << 0.5,-1.0,2.0).finished();
    const gsVector<real_t> cv = (gsVector<real_t>(3) << -1.0,0.5,1.0).finished();
    const real_t nan = std::numeric_limits<real_t>::quiet_NaN();
    const real_t inf = std::numeric_limits<real_t>::infinity();
    gsVector<real_t> Unan(3); Unan << nan,-0.2,0.1;

    gsVector<real_t> r;

    // U containing NaN, and L = NaN, for each of the five methods
    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fmu(Unan,L,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());
    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fmu(U,nan,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());

    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fmumu(Unan,L,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());
    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fmumu(U,nan,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());

    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.FpsiMu(Unan,L,a,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());
    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.FpsiMu(U,nan,a,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());

    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fpsipsi(Unan,L,a,bv,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());
    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fpsipsi(U,nan,a,bv,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());

    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.D3F(Unan,L,a,bv,cv,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());
    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.D3F(U,nan,a,bv,cv,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());

    // Direction cases: a = (NaN,0,0) in FpsiMu, Fpsipsi, D3F; b = (0,Inf,0) in Fpsipsi, D3F;
    // c = (NaN,0,0) in D3F. Must precede the a==0/b==0 short-circuit (a NaN direction fails
    // squaredNorm()==0 and would otherwise fall through uncaught).
    gsVector<real_t> aNan(3); aNan << nan,0,0;
    gsVector<real_t> bInf(3); bInf << 0,inf,0;

    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.FpsiMu(U,L,aNan,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());

    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fpsipsi(U,L,aNan,bv,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());
    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.Fpsipsi(U,L,a,bInf,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());

    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.D3F(U,L,aNan,bv,cv,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());
    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.D3F(U,L,a,bInf,cv,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());
    probe.reset(); CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)br.D3F(U,L,a,bv,aNan,r));
    CHECK_EQUAL(0, probe.jacCalls()); CHECK_EQUAL(0, probe.forcingCalls());

    // Overflow: ||a|| overflows, so the callbacks DO run (h computes to a finite value); only the
    // result guard (0/0 = NaN) catches it -- do not assert the callback count here.
    gsVector<real_t> aBig(3); aBig << 1e200,0,0;
    const BStatus::type stFpp = br.Fpsipsi(U,L,aBig,bv,r);
    gsInfo << "  [fd overflow] Fpsipsi(1e200,...) -> st="<<stFpp<<"\n";
    CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)stFpp);

    const BStatus::type stD3 = br.D3F(U,L,aBig,bv,bv,r);
    gsInfo << "  [fd overflow] D3F(1e200,...) -> st="<<stD3<<"\n";
    CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)stD3);

    // FDStep = 0: h = 0 makes both evaluation points coincide, so the difference is 0/0 = NaN.
    {
        gsOptionList opt = Branching::defaultOptions();
        opt.setReal("FDStep", 0.0);
        br.setOptions(opt);
        const BStatus::type stFp = br.Fpsipsi(U,L,a,bv,r);
        gsInfo << "  [fd FDStep=0] Fpsipsi -> st="<<stFp<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)stFp);
        const BStatus::type stFmm = br.Fmumu(U,L,r);
        gsInfo << "  [fd FDStep=0] Fmumu -> st="<<stFmm<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)stFmm);
        br.setOptions(Branching::defaultOptions());
    }

    // Constant-Force constructor: Force = (NaN,0,0)
    {
        gsVector<real_t> ForceNan(3); ForceNan << nan,0,0;
        Branching brForce(d4w.Jacobian, ForceNan, "SimplicialLDLT");
        gsVector<real_t> rr;
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)brForce.Fmu(U,L,rr));
    }
    // Forcing callback returning (Inf,0,0) -> AssemblyFailed
    {
        Branching::ALForce_t forcingInf =
            [inf](const gsVector<real_t> &, const real_t, gsVector<real_t> & result) -> bool
            { result.resize(3); result << inf,0,0; return true; };
        Branching brInf(d4w.Jacobian, forcingInf, "SimplicialLDLT");
        gsVector<real_t> rr;
        CHECK_EQUAL((index_t)BStatus::AssemblyFailed, (index_t)brInf.Fmu(U,L,rr));
    }
}

// ===========================================================================
// 27. Non-finite inputs rejected: kernel-iteration guards
// ===========================================================================
TEST(kernel_iteration_guards)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    gsVector<real_t> U(3); U << 0,0,0;
    gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;

    gsSparseMatrix<real_t> K;
    d4w.Jacobian(U, 0.0, K);

    const std::vector<index_t> badIts = {0, -1};
    for (std::size_t i = 0; i != badIts.size(); ++i)
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsOptionList opt = Branching::defaultOptions();
        opt.setInt("KernelMaxIt", badIts[i]);
        br.setOptions(opt);
        Branching::kernelResult kr;
        const BStatus::type stK = br.computeKernel(K, false, kr);
        gsInfo << "  [kernel guard] KernelMaxIt="<<badIts[i]<<" computeKernel -> st="<<stK<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)stK);
    }

    // KernelMaxIt = 0 through analyse, at the run-A point
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsOptionList opt = Branching::defaultOptions();
        opt.setInt("KernelMaxIt", 0);
        br.setOptions(opt);
        Branching::analysis res;
        const BStatus::type st = br.analyse(U, 0.0, true, tangentU0, 1.0, res);
        gsInfo << "  [kernel guard] KernelMaxIt=0 via analyse -> st="<<st<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)st);
        CHECK_EQUAL((index_t)st, (index_t)res.outcome);
        CHECK_EQUAL((index_t)BType::Unresolved, (index_t)res.type);
        CHECK_EQUAL(-1, res.multiplicity);
    }

    // normK overflow: K = [[1e308,1e308],[0,1e308]], row/col sum overflows -> normK = inf
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsSparseMatrix<real_t> Kbig(2,2);
        Kbig.reserve(gsVector<index_t>::Constant(2,2));
        Kbig.insert(0,0) = 1e308; Kbig.insert(0,1) = 1e308;
        Kbig.insert(1,1) = 1e308;
        Kbig.makeCompressed();
        Branching::kernelResult kr;
        const BStatus::type stK = br.computeKernel(Kbig, false, kr);
        gsInfo << "  [kernel guard] normK overflow -> st="<<stK<<" normK="<<kr.normK<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput, (index_t)stK);
    }
}

// ===========================================================================
// 28. Pitchfork-arm arrival: horizontal incoming tangent, round-off vs. genuine F_mu
// ===========================================================================
TEST(pitchfork_arm_arrival_horizontal_tangent)
{
    gsVector<real_t> U4 = gsVector<real_t>::Zero(4);
    gsVector<real_t> tangentHoriz(4); tangentHoriz << 1,0,0,0;
    gsVector<real_t> v0ref(4); v0ref << 0,0,-0.35,1.0/6.0;

    // F7's axis arm mu = x^2 is horizontal at the branch point: the curve argument is inconclusive,
    // and a round-off F_mu (noise 1e-17 or 1e-13) lies below the noise floor -- NoiseFloor decides
    // "in range" correctly, without ever forming the noise/noise ratio (witnessed below).
    const std::vector<real_t> noisesFloor = {1e-17, 1e-13};
    for (std::size_t i = 0; i != noisesFloor.size(); ++i)
    {
        const real_t noise = noisesFloor[i];
        AlmBranchProblem f7 = roundoffFmuBranchProblem(3.0, noise);
        Branching br(f7.Jacobian, f7.Forcing, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = br.analyse(U4, 0.0, true, tangentHoriz, 0.0, res);
        gsInfo << "  [pitchfork F7 noise="<<noise<<"] tangentLoadShare="<<res.tangentLoadShare
               <<" rule="<<res.rule<<" type="<<res.type<<" mult="<<res.multiplicity
               <<" rangeResidual="<<res.rangeResidual<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
        CHECK_EQUAL(0.0, res.tangentLoadShare);
        CHECK(res.rangeVerified);
        CHECK_EQUAL((index_t)BRule::NoiseFloor, (index_t)res.rule);
        CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
        CHECK_EQUAL(2, res.multiplicity);
        CHECK(res.v0Computed);
        if (res.v0Computed)
            CHECK((res.v0 - noise*v0ref).norm() <= 1e-6*(noise*v0ref).norm());
        CHECK(!res.v0FromTangentComputed);
        if (i == 0)
            CHECK(res.rangeResidual >= 1e-2);
    }

    // Negative control: a genuine (non-round-off) F_mu with a kernel component is correctly NOT in
    // range -- the floor is absolute, not relative to ||F_mu||.
    {
        AlmBranchProblem f7 = roundoffFmuBranchProblem(3.0, 1e-6);
        Branching br(f7.Jacobian, f7.Forcing, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = br.analyse(U4, 0.0, true, tangentHoriz, 0.0, res);
        gsInfo << "  [pitchfork F7 noise=1e-6] rule="<<res.rule<<" type="<<res.type
               <<" mult="<<res.multiplicity<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
        CHECK_EQUAL((index_t)BRule::Ratio, (index_t)res.rule);
        CHECK_EQUAL((index_t)BType::DoubleKernelMultiplicityOne, (index_t)res.type);
        CHECK_EQUAL(1, res.multiplicity);
    }

    // F1: axis-arm and diagonal-arm tangents are both horizontal at the branch point (Ldot = 0), so
    // the curve argument is inconclusive and F_mu -- clearly non-zero and in R(F_psi) here --
    // decides via the Ratio rule ("Ldot = 0, F_mu clearly non-zero and in range" case).
    AlmBranchProblem d4w = d4wBranchProblem();
    gsVector<real_t> U3 = gsVector<real_t>::Zero(3);
    gsVector<real_t> tangentAxis(3); tangentAxis << 1,0,0;
    const real_t s = 1.0/math::sqrt(2.0);
    gsVector<real_t> tangentDiag(3); tangentDiag << s,s,0;
    gsVector<real_t> v0refF1(3); v0refF1 << 0,0,1;

    const gsVector<real_t> * arms[2] = {&tangentAxis, &tangentDiag};
    for (index_t i = 0; i != 2; ++i)
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = br.analyse(U3, 0.0, true, *arms[i], 0.0, res);
        gsInfo << "  [pitchfork F1 arm="<<i<<"] rule="<<res.rule<<" rangeResidual="<<res.rangeResidual
               <<" type="<<res.type<<" mult="<<res.multiplicity<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
        CHECK_EQUAL((index_t)BRule::Ratio, (index_t)res.rule);
        CHECK(res.rangeResidual <= 1e-12);
        CHECK_EQUAL((index_t)BType::Double, (index_t)res.type);
        CHECK_EQUAL(2, res.multiplicity);
        CHECK(res.v0Computed);
        if (res.v0Computed)
            CHECK((res.v0 - v0refF1).norm() <= 1e-12);
        CHECK(!res.v0FromTangentComputed);
    }
}

} // SUITE(gsALMBranching_test)
