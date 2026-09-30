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
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMLoadControl.h>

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

/// Frame-invariant solution-direction mu-hat = -<B*alpha,A3(alpha)>/||B*alpha||^2 (Wouters (2019)
/// Sec. 7.6.1, the reduced system beta*B*alpha+A3(alpha) = 0 at rho = 1), with alpha = Phi^T*dir
/// the direction's coordinates in the RETURNED right kernel basis Phi and A3(alpha) built from
/// coefficients::a3's own index convention, A3(alpha) = sum_i a3.col(i)*alpha1^i*alpha2^(3-i) (i
/// = 0 the pure-alpha2 term, exactly mirroring gsALMBranching.hpp's _relationResiduals sampling
/// loop). Both mu-hat and the returned perpendicular-vanishing witness
/// |det[B*alpha,A3(alpha)]|/(||B*alpha||*||A3(alpha)||) are invariant under the arbitrary
/// (possibly reflected) orthonormal rotation of Phi, since Phi, B and a3 all rotate together.
real_t d4wDiagnoseBetaHat(const gsMatrix<real_t> & Phi, const gsMatrix<real_t> & B, const gsMatrix<real_t> & a3,
                          const gsVector<real_t> & dir, real_t & perp)
{
    const gsVector<real_t> alpha = Phi.transpose()*dir;
    gsVector<real_t> A3v = gsVector<real_t>::Zero(2);
    for (index_t i = 0; i != 4; ++i)
        A3v += a3.col(i) * (math::pow(alpha[0],i) * math::pow(alpha[1],3-i));
    const gsVector<real_t> Balpha = B*alpha;
    const real_t det = Balpha[0]*A3v[1] - Balpha[1]*A3v[0];
    perp = math::abs(det) / (Balpha.norm()*A3v.norm());
    return -(Balpha.dot(A3v)) / Balpha.squaredNorm();
}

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

// ===========================================================================
// 29. D4+w diagnose(): closed-form solution-direction mu, D4 identity, k=2 relations hold, muStar~0
// ===========================================================================
TEST(d4w_diagnose_closed_form_and_scaling)
{
    const real_t b = 3.0, c = 0.5;
    const std::vector<real_t> scales = {1.0, 2.0};
    for (std::size_t si = 0; si != scales.size(); ++si)
    {
        const real_t s = scales[si];
        AlmBranchProblem d4w = d4wBranchProblem(b,c,s);
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsVector<real_t> U(3); U << 0,0,0;
        gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;
        Branching::diagnostics diag;
        const BStatus::type st = br.diagnose(U, 0.0, true, tangentU0, 1.0, diag);
        gsInfo << "  [D4 diag s="<<s<<"] st="<<st<<" computed="<<diag.computed<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
        CHECK(diag.computed);
        CHECK_EQUAL((index_t)BType::Double, (index_t)diag.point.type);
        if (!diag.computed)
            continue;

        const Branching::coefficients & fine = diag.fine;
        // The kernel basis is read below (directly, and compared with fine.PhiLeft):
        // gate on it actually having 2 columns before any .col(0)/.col(1) read touches its storage.
        CHECK_EQUAL(2, diag.point.right.basis.cols());
        if (diag.point.right.basis.cols() != 2)
            continue;

        // THE FRAME TRAP: c = 0.5 gives sign(1+c) = +1, so the (7.20) rotation is the identity.
        CHECK((fine.PhiLeft - diag.point.right.basis).cwiseAbs().maxCoeff() <= 1e-10);

        const gsMatrix<real_t> & Phi = diag.point.right.basis;
        const real_t rt2 = 1.0/math::sqrt(2.0);
        gsVector<real_t> e1(3); e1<<1,0,0;
        gsVector<real_t> e2(3); e2<<0,1,0;
        gsVector<real_t> ep(3); ep<<rt2,rt2,0;
        gsVector<real_t> em(3); em<<rt2,-rt2,0;

        const real_t axisRef = d4wAxisMu(1.0,c);
        const real_t diagRef = d4wDiagonalMu(rt2,b,c);
        const gsVector<real_t> * dirs[4] = {&e1,&e2,&ep,&em};
        const real_t refs[4] = {axisRef,axisRef,diagRef,diagRef};
        // a3 is a degree-3 field: gate on cubicComputed AND its expected shape BEFORE indexing
        // a3.col(i), as every degree-3 read must (a degree-3 overflow leaves the block empty).
        // Both conditions are asserted explicitly, not just tested in the `if`, so a
        // regression that flips either one fails a CHECK instead of silently skipping the block.
        CHECK(fine.cubicComputed);
        CHECK_EQUAL(4, fine.a3.cols());
        if (fine.cubicComputed && fine.a3.cols() == 4)
        {
            for (index_t i = 0; i != 4; ++i)
            {
                real_t perp;
                const real_t betaHat = d4wDiagnoseBetaHat(Phi, fine.B, fine.a3, *dirs[i], perp);
                gsInfo << "  [D4 diag s="<<s<<" dir="<<i<<"] betaHat="<<betaHat<<" (expect "<<refs[i]
                       <<") perp="<<perp<<"\n";
                CHECK_CLOSE(refs[i], betaHat, 1e-6*math::abs(refs[i]));
                CHECK(perp <= 1e-6);
            }
        }

        gsInfo << "  [D4 diag s="<<s<<"] p3="<<fine.p3<<" d4Residual="<<fine.d4Residual
               <<" d4ResidualScaled="<<fine.d4ResidualScaled<<" normB="<<fine.normB<<"\n";
        CHECK_CLOSE((b-1.0)*s/4.0, fine.p3, 1e-5*(b-1.0)*s/4.0);
        CHECK_CLOSE((1.0+c)*(b-1.0)*s*s, fine.d4Residual, 1e-5*(1.0+c)*(b-1.0)*s*s);
        CHECK_CLOSE(4.0/3.0, fine.d4ResidualScaled, 1e-5*4.0/3.0);
        CHECK_CLOSE((1.0+c)*s, fine.normB, 1e-10*(1.0+c)*s);

        gsInfo << "  [D4 diag s="<<s<<"] maxRel2Scaled="<<fine.maxRel2Scaled<<" p2="<<fine.p2
               <<" kappa0="<<fine.kappa0<<" kappa1="<<fine.kappa1<<" t0Abs="<<fine.t0Abs<<"\n";
        CHECK(fine.maxRel2Scaled <= 1e-8);
        CHECK(fine.p2 <= 1e-8);
        CHECK(fine.a2.cwiseAbs().maxCoeff() <= 1e-8);
        CHECK(diag.coarse.a2.cwiseAbs().maxCoeff() <= 1e-8);
        CHECK(math::abs(fine.kappa0) <= 1e-8);
        CHECK(math::abs(fine.kappa1) <= 1e-8);
        if (fine.cubicComputed)
            CHECK(fine.v2Multiplier.cwiseAbs().maxCoeff() <= 1e-10);
        CHECK(fine.t0Abs <= 1e-10);

        CHECK(fine.muStarDefined);
        CHECK(fine.muStar <= 1e-12);
    }
}

// ===========================================================================
// 30. D3+w diagnose(): closed-form a2/kappa, D3 identity p2=1, relations do NOT hold; p3 is
//     round-off (printed, not asserted -- see d3w_cubic_diagnose_mustar_closed_form for muStar)
// ===========================================================================
TEST(d3w_diagnose_closed_form)
{
    const real_t c = 0.5;
    AlmBranchProblem d3w = d3wBranchProblem(c);
    Branching br(d3w.Jacobian, d3w.Forcing, "SimplicialLDLT");
    gsVector<real_t> U(3); U << 0,0,0;
    gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;
    Branching::diagnostics diag;
    const BStatus::type st = br.diagnose(U, 0.0, true, tangentU0, 1.0, diag);
    gsInfo << "  [D3 diag] st="<<st<<" computed="<<diag.computed<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK(diag.computed);
    CHECK_EQUAL((index_t)BType::Double, (index_t)diag.point.type);
    // `computed` is a result field: every field/matrix read below is gated on it (and on the
    // right-kernel basis actually having 2 columns), per the "computed"/"cubicComputed" trap.
    if (!diag.computed)
        return;
    CHECK_EQUAL(2, diag.point.right.basis.cols());
    if (diag.point.right.basis.cols() != 2)
        return;

    const Branching::coefficients & fine = diag.fine;
    CHECK((fine.PhiLeft - diag.point.right.basis).cwiseAbs().maxCoeff() <= 1e-10);

    const gsVector<real_t> phi1 = diag.point.right.basis.col(0);
    const gsVector<real_t> phi2 = diag.point.right.basis.col(1);
    const gsVector<real_t> y0 = 0.5*d3wFpsipsiClosed(phi2,phi2,c);
    const gsVector<real_t> y1 = d3wFpsipsiClosed(phi1,phi2,c);
    const gsVector<real_t> y2 = 0.5*d3wFpsipsiClosed(phi1,phi1,c);
    gsMatrix<real_t> a2Ref(2,3);
    a2Ref(0,0)=phi1.dot(y0); a2Ref(1,0)=phi2.dot(y0);
    a2Ref(0,1)=phi1.dot(y1); a2Ref(1,1)=phi2.dot(y1);
    a2Ref(0,2)=phi1.dot(y2); a2Ref(1,2)=phi2.dot(y2);
    gsInfo << "  [D3 diag] a2=("<<fine.a2.row(0)<<" ; "<<fine.a2.row(1)<<") a2Ref=("<<a2Ref.row(0)
           <<" ; "<<a2Ref.row(1)<<")\n";
    CHECK((fine.a2 - a2Ref).cwiseAbs().maxCoeff() <= 1e-6);
    CHECK((diag.coarse.a2 - fine.a2).cwiseAbs().maxCoeff() <= 1e-8);

    gsInfo << "  [D3 diag] b1="<<fine.b1<<" b2="<<fine.b2<<" b3="<<fine.b3<<" normB="<<fine.normB<<"\n";
    CHECK_CLOSE(1.0+c, fine.b1, 1e-10*(1.0+c));
    CHECK_CLOSE(1.0+c, fine.b2, 1e-10*(1.0+c));
    CHECK(math::abs(fine.b3) <= 1e-8);
    CHECK_CLOSE(1.0+c, fine.normB, 1e-10*(1.0+c));

    CHECK(fine.cubicComputed);
    const real_t kappa0Ref = -a2Ref(1,0)/fine.b2;
    const real_t kappa1Ref = -a2Ref(1,1)/fine.b2;
    gsInfo << "  [D3 diag] kappa0="<<fine.kappa0<<" (expect "<<kappa0Ref<<") kappa1="<<fine.kappa1
           <<" (expect "<<kappa1Ref<<")\n";
    CHECK_CLOSE(kappa0Ref, fine.kappa0, 1e-6*math::max(math::abs(kappa0Ref),1.0));
    CHECK_CLOSE(kappa1Ref, fine.kappa1, 1e-6*math::max(math::abs(kappa1Ref),1.0));

    gsInfo << "  [D3 diag] p2="<<fine.p2<<" maxRel2Scaled="<<fine.maxRel2Scaled<<"\n";
    CHECK_CLOSE(1.0, fine.p2, 1e-5);
    CHECK(fine.maxRel2Scaled >= 1.0);

    // p3 here is the max-over-angle amplitude of the CUBIC term of the D3 normal form's reduced
    // system; the only cubic invariant under this fixture's z -> omega*z symmetry is z*|z|^2, which
    // is RADIAL (det[B*e(theta),A3(e(theta))] === 0 in exact arithmetic). p3 (hence muStar) is
    // therefore round-off, not a genuine cubic amplitude -- it carries no information here and is
    // only printed, not asserted. The muStar closed form is pinned on fixture F2e in
    // d3w_cubic_diagnose_mustar_closed_form, which adds a non-radial cubic term.
    gsInfo << "  [D3 diag] p3="<<fine.p3<<" muStarDefined="<<fine.muStarDefined<<" muStar="<<fine.muStar<<"\n";
}

// ===========================================================================
// 30b. D3+w cubic diagnose(): closed-form p2, p3, muStar and a3 on fixture F2e, where the cubic
//      term e*x^3 is non-radial and gives det[Be(theta),A3(e(theta))] a genuine O(1) maximum.
//
// At U* = 0, L* = 0, tangent (0,0,1), Ldot = 1: every e-term and the g-scaling vanish from J and
// its mu-derivative, so F_psi = diag(0,0,1) exactly as on fixture F2, point.type == Double,
// v^(0) = e3, t_a = sigma*phi_a (sigma = 1+c), t0 = 0, B = sigma*I, normB = sigma.
//
// Degree 2: F_psipsi[a,b] = (2g(a0b0-a1b1)+c(a0b2+a2b0), -2g(a0b1+a1b0)+c(a1b2+a2b1),
// -2(a0b0+a1b1)); in the aligned frame A2(e(theta)) = g*(cos2theta,-sin2theta), so
// det[sigma*e(theta),A2(e(theta))] = -sigma*g*sin(3theta): p2 = g.
//
// Degree 3: the e3 components of y^(2) are g-independent (row 3 of F_psipsi), so
// v^(2) = (e3,0,e3), exactly as on fixture F2; F_psipsi[q,e3] = c*(in-plane part of q) = c*phi for
// any q, so y3FF is the same radial c*|u|^2*u as on fixture F2 (u = alpha1*phi1+alpha2*phi2).
// D^3R[a,b,d] = 6*e*a0*b0*d0*e1 (the mu-directions and F_mu are at most bilinear, so they
// contribute nothing), which gives, with x_j = (phi_j)_0,
//     y3D3 = (e*x2^3, 3e*x2^2*x1, 3e*x2*x1^2, e*x1^3) * e1   (the alpha2^3..alpha1^3 coefficients),
// so A3D3(u) = e*u0^3*e1, independent of kappa (kappa1 = 2g/sigma here, non-zero). Hence
// A3(u) = c*|u|^2*u + e*u0^3*e1 and det[sigma*e(theta),A3(e(theta))] =
// -sigma*e*cos^3(theta)*sin(theta), maximal at tan^2(theta) = 1/3 where
// |cos^3(theta)sin(theta)| = (sqrt(3)/2)^3 * 1/2 = 3*sqrt(3)/16, so p3 = |e|*3*sqrt(3)/16 and
//     muStar = p2^2/(p3*normB) = 16*g^2/(3*sqrt(3)*|e|*(1+c)).
//
// With (e,g,c) = (1,2,0.5): normB = 1.5, p2 = 2, p3 = 3*sqrt(3)/16 = 0.3247595264...,
// muStar = 128/(9*sqrt(3)) = 8.2112038...
//
// The theta grid (N = 3600 angles, Delta_theta/2 = pi/7200) is the binding error source for p2, p3,
// muStar -- not FD rounding, which is <= eps-relative here since the fixture is polynomial of
// degree <= 2 in J: p2 = max|sin3theta| has relative error <= (9/2)*(pi/7200)^2 ~= 8.6e-7, p3 =
// max|cos^3(theta)sin(theta)| (f'' = -3*sqrt(3)/2 at the maximum) has relative error ~= 7.6e-7, and
// muStar combines to ~= 2.5e-6 -- hence the 1e-5 relative tolerances below.
// ===========================================================================
TEST(d3w_cubic_diagnose_mustar_closed_form)
{
    const real_t e = 1.0, g = 2.0, c = 0.5;
    AlmBranchProblem f2e = d3wCubicBranchProblem(e, g, c);
    Branching br(f2e.Jacobian, f2e.Forcing, "SimplicialLDLT");
    gsVector<real_t> U(3); U << 0,0,0;
    gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;
    Branching::diagnostics diag;
    const BStatus::type st = br.diagnose(U, 0.0, true, tangentU0, 1.0, diag);
    gsInfo << "  [D3 cubic diag] st="<<st<<" computed="<<diag.computed<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)st);
    CHECK(diag.computed);
    CHECK_EQUAL((index_t)BType::Double, (index_t)diag.point.type);
    if (!diag.computed)
        return;
    CHECK_EQUAL(2, diag.point.right.basis.cols());
    if (diag.point.right.basis.cols() != 2)
        return;

    const Branching::coefficients & fine = diag.fine;
    const Branching::coefficients & coarse = diag.coarse;
    CHECK(fine.cubicComputed);
    CHECK(coarse.cubicComputed);
    CHECK_EQUAL(4, fine.a3.cols());
    CHECK_EQUAL(4, fine.a3FF.cols());
    CHECK_EQUAL(4, fine.a3D3.cols());
    CHECK_EQUAL(4, coarse.a3.cols());
    if (!fine.cubicComputed || !coarse.cubicComputed || fine.a3.cols() != 4
        || fine.a3FF.cols() != 4 || fine.a3D3.cols() != 4 || coarse.a3.cols() != 4)
        return;

    CHECK_EQUAL(2, fine.PhiLeft.cols());
    if (fine.PhiLeft.cols() != 2)
        return;
    CHECK((fine.PhiLeft - diag.point.right.basis).cwiseAbs().maxCoeff() <= 1e-10);

    const real_t sigma = 1.0 + c;
    gsInfo << "  [D3 cubic diag] b1="<<fine.b1<<" b2="<<fine.b2<<" b3="<<fine.b3<<" normB="<<fine.normB
           <<" (expect "<<sigma<<")\n";
    CHECK_CLOSE(sigma, fine.b1, 1e-10*sigma);
    CHECK_CLOSE(sigma, fine.b2, 1e-10*sigma);
    CHECK(math::abs(fine.b3) <= 1e-8);
    CHECK_CLOSE(sigma, fine.normB, 1e-10*sigma);

    gsInfo << "  [D3 cubic diag] p2="<<fine.p2<<" (expect "<<g<<")\n";
    CHECK_CLOSE(g, fine.p2, 1e-5*g);

    const real_t p3Ref = math::abs(e)*3.0*math::sqrt(3.0)/16.0;
    gsInfo << "  [D3 cubic diag] p3="<<fine.p3<<" (expect "<<p3Ref<<")\n";
    CHECK_CLOSE(p3Ref, fine.p3, 1e-5*p3Ref);

    CHECK(fine.muStarDefined);
    CHECK(math::isfinite(fine.muStar));
    const real_t muStarRef = 16.0*g*g/(3.0*math::sqrt(3.0)*math::abs(e)*sigma);
    gsInfo << "  [D3 cubic diag] muStarDefined="<<fine.muStarDefined<<" muStar="<<fine.muStar
           <<" (expect "<<muStarRef<<")\n";
    CHECK_CLOSE(muStarRef, fine.muStar, 1e-5*muStarRef);

    // a3 reference, built from the RETURNED frame (never e1/e2 directly): the kernel basis
    // diagnose() returns need not be aligned with e1/e2.
    const gsVector<real_t> phi1 = diag.point.right.basis.col(0);
    const gsVector<real_t> phi2 = diag.point.right.basis.col(1);
    const real_t x1 = phi1[0], x2 = phi2[0];
    gsMatrix<real_t> y3FFref(3,4), y3D3ref(3,4);
    y3FFref.col(0) = c*phi2; y3FFref.col(1) = c*phi1; y3FFref.col(2) = c*phi2; y3FFref.col(3) = c*phi1;
    gsVector<real_t> e1v(3); e1v << 1,0,0;
    y3D3ref.col(0) = e*x2*x2*x2     * e1v;
    y3D3ref.col(1) = 3.0*e*x2*x2*x1 * e1v;
    y3D3ref.col(2) = 3.0*e*x2*x1*x1 * e1v;
    y3D3ref.col(3) = e*x1*x1*x1     * e1v;

    gsMatrix<real_t> a3FFref(2,4), a3D3ref(2,4);
    for (index_t i = 0; i != 4; ++i)
    {
        a3FFref(0,i) = phi1.dot(y3FFref.col(i)); a3FFref(1,i) = phi2.dot(y3FFref.col(i));
        a3D3ref(0,i) = phi1.dot(y3D3ref.col(i)); a3D3ref(1,i) = phi2.dot(y3D3ref.col(i));
    }
    const gsMatrix<real_t> a3ref = a3FFref + a3D3ref;

    gsInfo << "  [D3 cubic diag] a3FF=("<<fine.a3FF.row(0)<<" ; "<<fine.a3FF.row(1)<<") ref=("
           <<a3FFref.row(0)<<" ; "<<a3FFref.row(1)<<")\n";
    CHECK((fine.a3FF - a3FFref).cwiseAbs().maxCoeff() <= 1e-6);
    gsInfo << "  [D3 cubic diag] a3D3=("<<fine.a3D3.row(0)<<" ; "<<fine.a3D3.row(1)<<") ref=("
           <<a3D3ref.row(0)<<" ; "<<a3D3ref.row(1)<<")\n";
    CHECK((fine.a3D3 - a3D3ref).cwiseAbs().maxCoeff() <= 1e-6);
    gsInfo << "  [D3 cubic diag] a3=("<<fine.a3.row(0)<<" ; "<<fine.a3.row(1)<<") ref=("
           <<a3ref.row(0)<<" ; "<<a3ref.row(1)<<")\n";
    CHECK((fine.a3 - a3ref).cwiseAbs().maxCoeff() <= 1e-6);

    gsInfo << "  [D3 cubic diag] coarse-fine a3 max|diff|="<<(coarse.a3 - fine.a3).cwiseAbs().maxCoeff()
           <<" muStar coarse="<<coarse.muStar<<" fine="<<fine.muStar<<"\n";
    CHECK((coarse.a3 - fine.a3).cwiseAbs().maxCoeff() <= 1e-8);
    CHECK(math::abs(coarse.muStar - fine.muStar) <= 1e-8*fine.muStar);
}

// ===========================================================================
// 31. muStar invariances on fixture F2e, where p2 = g and p3 = |e|*3*sqrt(3)/16 are genuine and
//     O(1) (unlike fixture F2, where p3 is round-off -- see d3w_diagnose_closed_form):
//     (i) F -> 2F drops ||B|| from muStar: normB, p2 and p3 all x2, muStar unchanged;
//     (ii) a U-unit rescaling Rtilde(Utilde,mu) = R(2*Utilde,mu) gives vtilde^(0) = v^(0)/2,
//     ttilde = 2t, Btilde = 2B, atilde^(2) = 4a^(2), kappatilde = 2kappa, qtilde = q,
//     vtilde^(2) = 2v^(2), ytilde^(3) = 8y^(3), so normB x2, p2 x4, p3 x8, muStar unchanged.
//     Both runs also CHECK the premise the ratios rely on: all three diagnose() calls must return
//     the same kernel basis, or the theta-grid sampling error would not cancel in the ratios.
// ===========================================================================
TEST(mustar_invariance_F_scale_and_phi_rescale)
{
    AlmBranchProblem base = d3wCubicBranchProblem(1.0, 2.0, 0.5);
    Branching br1(base.Jacobian, base.Forcing, "SimplicialLDLT");
    gsVector<real_t> U0(3); U0 << 0,0,0;
    gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;
    Branching::diagnostics diag1;
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)br1.diagnose(U0,0.0,true,tangentU0,1.0,diag1));
    CHECK(diag1.computed);
    CHECK(diag1.fine.cubicComputed);
    CHECK(diag1.fine.muStarDefined);
    CHECK_EQUAL(2, diag1.point.right.basis.cols());

    Branching::diagnostics diag2;
    // (i) F -> 2F: jac returns 2K, forcing returns 2f.
    {
        AlmBranchProblem scaled;
        scaled.n = base.n;
        scaled.Jacobian = [base](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
        { gsSparseMatrix<real_t> K0; if (!base.Jacobian(U,L,K0)) return false; K = 2.0*K0; return true; };
        scaled.Forcing = [base](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & f) -> bool
        { gsVector<real_t> f0; if (!base.Forcing(U,L,f0)) return false; f = 2.0*f0; return true; };
        scaled.Residual = [base](const gsVector<real_t> & U, real_t L) { return gsVector<real_t>(2.0*base.Residual(U,L)); };

        Branching br2(scaled.Jacobian, scaled.Forcing, "SimplicialLDLT");
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)br2.diagnose(U0,0.0,true,tangentU0,1.0,diag2));
        CHECK(diag2.computed);
        CHECK(diag2.fine.cubicComputed);
        CHECK(diag2.fine.muStarDefined);
        CHECK_EQUAL(2, diag2.point.right.basis.cols());
    }

    Branching::diagnostics diag3;
    // (ii) phi-rescaling via a U-unit change: Rtilde(Utilde,mu) = R(2*Utilde,mu).
    {
        AlmBranchProblem scaled;
        scaled.n = base.n;
        scaled.Jacobian = [base](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
        { gsSparseMatrix<real_t> K0; if (!base.Jacobian(2.0*U,L,K0)) return false; K = 2.0*K0; return true; };
        scaled.Forcing = [base](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & f) -> bool
        { return base.Forcing(2.0*U,L,f); };
        scaled.Residual = [base](const gsVector<real_t> & U, real_t L) { return base.Residual(2.0*U,L); };

        Branching br3(scaled.Jacobian, scaled.Forcing, "SimplicialLDLT");
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)br3.diagnose(U0,0.0,true,tangentU0,1.0,diag3));
        CHECK(diag3.computed);
        CHECK(diag3.fine.cubicComputed);
        CHECK(diag3.fine.muStarDefined);
        CHECK_EQUAL(2, diag3.point.right.basis.cols());
    }

    if (diag1.computed && diag2.computed && diag3.computed
        && diag1.fine.cubicComputed && diag2.fine.cubicComputed && diag3.fine.cubicComputed
        && diag1.point.right.basis.cols() == 2 && diag2.point.right.basis.cols() == 2
        && diag3.point.right.basis.cols() == 2)
    {
        const real_t basisDiff2 = (diag2.point.right.basis - diag1.point.right.basis).cwiseAbs().maxCoeff();
        const real_t basisDiff3 = (diag3.point.right.basis - diag1.point.right.basis).cwiseAbs().maxCoeff();
        gsInfo << "  [muStar basis premise] |basis2-basis1|="<<basisDiff2<<" |basis3-basis1|="<<basisDiff3<<"\n";
        CHECK(basisDiff2 <= 1e-12);
        CHECK(basisDiff3 <= 1e-12);

        const real_t rNormB = diag2.fine.normB / diag1.fine.normB;
        const real_t rP2    = diag2.fine.p2    / diag1.fine.p2;
        const real_t rP3    = diag2.fine.p3    / diag1.fine.p3;
        const real_t muRelDiff = math::abs(diag2.fine.muStar - diag1.fine.muStar)
                                / math::max(math::abs(diag1.fine.muStar), std::numeric_limits<real_t>::min());
        gsInfo << "  [muStar F->2F] normB ratio="<<rNormB<<" p2 ratio="<<rP2<<" p3 ratio="<<rP3
               <<" p3_1="<<diag1.fine.p3<<" p3_2="<<diag2.fine.p3
               <<" muStar1="<<diag1.fine.muStar<<" muStar2="<<diag2.fine.muStar
               <<" relDiff="<<muRelDiff<<" bitwise="<<(diag1.fine.muStar==diag2.fine.muStar)<<"\n";
        CHECK_CLOSE(2.0, rNormB, 1e-10*2.0);
        CHECK_CLOSE(2.0, rP2, 1e-10*2.0);
        CHECK_CLOSE(2.0, rP3, 1e-10*2.0);
        CHECK(muRelDiff <= 1e-10);

        const real_t rNormB3 = diag3.fine.normB / diag1.fine.normB;
        const real_t rP2_3   = diag3.fine.p2    / diag1.fine.p2;
        const real_t rP3_3   = diag3.fine.p3    / diag1.fine.p3;
        gsInfo << "  [muStar phi-rescale] normB ratio="<<rNormB3<<" p2 ratio="<<rP2_3<<" p3 ratio="<<rP3_3
               <<" p3_1="<<diag1.fine.p3<<" p3_3="<<diag3.fine.p3
               <<" muStar1="<<diag1.fine.muStar<<" muStar3="<<diag3.fine.muStar<<"\n";
        CHECK_CLOSE(2.0, rNormB3, 1e-6*2.0);
        CHECK_CLOSE(4.0, rP2_3, 1e-6*4.0);
        CHECK_CLOSE(8.0, rP3_3, 1e-6*8.0);
        CHECK_CLOSE(diag1.fine.muStar, diag3.fine.muStar, 1e-6*math::max(math::abs(diag1.fine.muStar),1.0));
    }
}

// ===========================================================================
// 32. D3FMixed: exact sinh closed form with the lambda branch of nu governing t, cL = 0, and
//     bitwise identity with D3F at aL = bL = cL = 0
// ===========================================================================
TEST(D3FMixed_closed_form)
{
    AlmBranchProblem er = expRidgeBranchProblem();
    Branching br(er.Jacobian, er.Forcing, "SimplicialLDLT");
    gsOptionList opt = Branching::defaultOptions();
    opt.setReal("FDStep3", 1e-2);
    br.setOptions(opt);

    const gsVector<real_t> U = (gsVector<real_t>(3) << 3.0,-2.0,1.0).finished();
    const real_t L = 0.05;
    const gsVector<real_t> a  = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();
    const real_t aL = 2.0;
    const gsVector<real_t> bv = (gsVector<real_t>(3) << 0.5,-1.0,2.0).finished();
    const real_t bL = -0.5;
    const gsVector<real_t> cv = (gsVector<real_t>(3) << -1.0,0.5,1.0).finished();
    const real_t cL = 1.5;
    const real_t floor = 1.0; // default FDScaleFloor
    const real_t sU = math::max(U.norm(), floor);
    const real_t sL = math::max(math::abs(L), floor);

    const real_t nuA = math::max(a.norm(), math::abs(aL)*sU/sL);
    const real_t nuB = math::max(bv.norm(), math::abs(bL)*sU/sL);
    const real_t t = (1e-2*sU) / math::max(nuA,nuB);
    gsInfo << "  [D3FMixed] sU="<<sU<<" sL="<<sL<<" nuA="<<nuA<<" nuB="<<nuB<<" t="<<t<<"\n";

    const real_t eta = expRidgeEta(U,L,true);
    const real_t pc  = expRidgeP().dot(cv);
    const real_t zetaA = expRidgeP().dot(a)  + expRidgeAlpha*aL;
    const real_t zetaB = expRidgeP().dot(bv) + expRidgeAlpha*bL;

    gsVector<real_t> res;
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)br.D3FMixed(U,L,a,aL,bv,bL,cv,cL,res));
    const gsVector<real_t> closed = math::exp(eta)*expRidgeW()*(pc + expRidgeAlpha*cL)
                                   * (math::sinh(t*zetaA)*math::sinh(t*zetaB)/(t*t));
    gsInfo << "  [D3FMixed] res=("<<res.transpose()<<") closed=("<<closed.transpose()<<")\n";
    CHECK((res-closed).norm()/closed.norm() <= 1e-9);

    // c_L = 0: removes the forcing half
    gsVector<real_t> res0;
    CHECK_EQUAL((index_t)BStatus::Success, (index_t)br.D3FMixed(U,L,a,aL,bv,bL,cv,0.0,res0));
    const gsVector<real_t> closed0 = math::exp(eta)*expRidgeW()*pc
                                    * (math::sinh(t*zetaA)*math::sinh(t*zetaB)/(t*t));
    gsInfo << "  [D3FMixed cL=0] res=("<<res0.transpose()<<") closed=("<<closed0.transpose()<<")\n";
    CHECK((res0-closed0).norm()/closed0.norm() <= 1e-9);

    // Bitwise identity with D3F at aL = bL = cL = 0
    std::vector<gsVector<real_t> > pts;
    pts.push_back((gsVector<real_t>(3) << 0.3,-0.2,0.1).finished());
    pts.push_back((gsVector<real_t>(3) << 3.0,-2.0,1.0).finished());
    for (std::size_t i = 0; i != pts.size(); ++i)
    {
        const gsVector<real_t> & Up = pts[i];
        const real_t Lp = 0.05;
        gsVector<real_t> dMixed, d3f;
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)br.D3FMixed(Up,Lp,a,0.0,bv,0.0,cv,0.0,dMixed));
        CHECK_EQUAL((index_t)BStatus::Success, (index_t)br.D3F(Up,Lp,a,bv,cv,d3f));
        const real_t maxDiff = (dMixed-d3f).cwiseAbs().maxCoeff();
        gsInfo << "  [D3FMixed vs D3F, pt="<<i<<"] max|diff|="<<maxDiff<<"\n";
        CHECK(maxDiff == 0.0);
    }
}

// ===========================================================================
// 33. State-scaled FD steps: FDStep/FDStep3 scale with s_U, s_L (s_U != 1, s_L != 1 at both floors)
// ===========================================================================
TEST(state_scaled_fd_steps)
{
    AlmBranchProblem er = expRidgeBranchProblem();
    const gsVector<real_t> U = (gsVector<real_t>(3) << 3.0,-2.0,1.0).finished();
    const real_t L = 2.5;
    const gsVector<real_t> a  = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();
    const gsVector<real_t> bv = (gsVector<real_t>(3) << 0.5,-1.0,2.0).finished();
    const gsVector<real_t> d  = (gsVector<real_t>(3) << -1.0,0.5,1.0).finished();

    const std::vector<real_t> floors = {1.0, 10.0}; // default, then FDScaleFloor governing
    for (std::size_t fi = 0; fi != floors.size(); ++fi)
    {
        const real_t floor = floors[fi];
        Branching br(er.Jacobian, er.Forcing, "SimplicialLDLT");
        gsOptionList opt = Branching::defaultOptions();
        opt.setReal("FDStep", 1e-2);
        opt.setReal("FDStep3", 2e-2);
        opt.setReal("FDScaleFloor", floor);
        br.setOptions(opt);

        const real_t sU = math::max(U.norm(), floor);
        const real_t sL = math::max(math::abs(L), floor);
        gsInfo << "  [state-scale floor="<<floor<<"] sU="<<sU<<" sL="<<sL<<"\n";

        const real_t eta = expRidgeEta(U,L,true);
        const real_t qa = expRidgeP().dot(a), qb = expRidgeP().dot(bv), qd = expRidgeP().dot(d);

        gsVector<real_t> fpp, fpm, fmm, dd;
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)br.Fpsipsi(U,L,a,bv,fpp));
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)br.FpsiMu(U,L,a,fpm));
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)br.Fmumu(U,L,fmm));
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)br.D3F(U,L,a,bv,d,dd));

        const real_t hPsi = 1e-2*sU/a.norm();
        const gsVector<real_t> fppClosed = expRidgeFpsipsiFD(eta,qa,qb,hPsi);
        const real_t epsMu = 1e-2*sL;
        const gsVector<real_t> fpmClosed = expRidgeFpsiMuFD(eta,qa,epsMu);
        const gsVector<real_t> fmmClosed = expRidgeFmumuFD(eta,epsMu);
        const real_t h3 = 2e-2*sU/math::max(a.norm(),bv.norm());
        const gsVector<real_t> d3Closed = expRidgeD3FD(eta,qa,qb,qd,h3);

        gsInfo << "  [state-scale floor="<<floor<<"] Fpsipsi rel="<<(fpp-fppClosed).norm()/fppClosed.norm()
               <<" FpsiMu rel="<<(fpm-fpmClosed).norm()/fpmClosed.norm()
               <<" Fmumu rel="<<(fmm-fmmClosed).norm()/fmmClosed.norm()
               <<" D3F rel="<<(dd-d3Closed).norm()/d3Closed.norm()<<"\n";
        CHECK((fpp-fppClosed).norm()/fppClosed.norm() <= 1e-10);
        CHECK((fpm-fpmClosed).norm()/fpmClosed.norm() <= 1e-10);
        CHECK((fmm-fmmClosed).norm()/fmmClosed.norm() <= 1e-10);
        CHECK((dd-d3Closed).norm()/d3Closed.norm() <= 1e-9);
    }
}

// ===========================================================================
// 34. FDScaleFloor guards: non-finite/non-positive floor, and an overflowing ||U||
// ===========================================================================
TEST(fdscale_floor_guards)
{
    AlmBranchProblem er = expRidgeBranchProblem();
    BranchCallProbe probe(er);
    Branching br(probe.jacobian(), probe.forcing(), "SimplicialLDLT");

    const gsVector<real_t> U = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
    const real_t L = 0.05;
    const gsVector<real_t> a  = (gsVector<real_t>(3) << 1.0,2.0,-1.0).finished();
    const gsVector<real_t> bv = (gsVector<real_t>(3) << 0.5,-1.0,2.0).finished();
    const gsVector<real_t> d  = (gsVector<real_t>(3) << -1.0,0.5,1.0).finished();
    const real_t nan = std::numeric_limits<real_t>::quiet_NaN();
    const real_t inf = std::numeric_limits<real_t>::infinity();

    const std::vector<real_t> badFloors = {0.0, -1.0, nan, inf};
    for (std::size_t i = 0; i != badFloors.size(); ++i)
    {
        gsOptionList opt = Branching::defaultOptions();
        opt.setReal("FDScaleFloor", badFloors[i]);
        br.setOptions(opt);

        gsVector<real_t> r;
        // Each call's counts are read immediately after it, since probe.reset() discards them:
        // every one of the five FD-kit methods is checked for both its status and its own call
        // count individually.
        probe.reset();
        const BStatus::type stMM = br.Fmumu(U,L,r);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)stMM);
        CHECK_EQUAL(0,probe.jacCalls()); CHECK_EQUAL(0,probe.forcingCalls());

        probe.reset();
        const BStatus::type stPM = br.FpsiMu(U,L,a,r);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)stPM);
        CHECK_EQUAL(0,probe.jacCalls()); CHECK_EQUAL(0,probe.forcingCalls());

        probe.reset();
        const BStatus::type stPP = br.Fpsipsi(U,L,a,bv,r);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)stPP);
        CHECK_EQUAL(0,probe.jacCalls()); CHECK_EQUAL(0,probe.forcingCalls());

        probe.reset();
        const BStatus::type stD3 = br.D3F(U,L,a,bv,d,r);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)stD3);
        CHECK_EQUAL(0,probe.jacCalls()); CHECK_EQUAL(0,probe.forcingCalls());

        probe.reset();
        const BStatus::type stDM = br.D3FMixed(U,L,a,0.5,bv,-0.5,d,1.0,r);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)stDM);
        CHECK_EQUAL(0,probe.jacCalls()); CHECK_EQUAL(0,probe.forcingCalls());

        gsInfo << "  [floor guard "<<badFloors[i]<<"] Fmumu="<<stMM<<" FpsiMu="<<stPM<<" Fpsipsi="<<stPP
               <<" D3F="<<stD3<<" D3FMixed="<<stDM<<"\n";
    }
    br.setOptions(Branching::defaultOptions());

    // default floor at an overflowing ||U||: all five methods, each with its own status AND call
    // count checked (the same discipline as the badFloors loop above).
    {
        gsVector<real_t> Ubig(3); Ubig << 1e200,1e200,1e200;
        gsVector<real_t> r;

        probe.reset();
        const BStatus::type stMM = br.Fmumu(Ubig,L,r);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)stMM);
        CHECK_EQUAL(0,probe.jacCalls()); CHECK_EQUAL(0,probe.forcingCalls());

        probe.reset();
        const BStatus::type stPM = br.FpsiMu(Ubig,L,a,r);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)stPM);
        CHECK_EQUAL(0,probe.jacCalls()); CHECK_EQUAL(0,probe.forcingCalls());

        probe.reset();
        const BStatus::type stPP = br.Fpsipsi(Ubig,L,a,bv,r);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)stPP);
        CHECK_EQUAL(0,probe.jacCalls()); CHECK_EQUAL(0,probe.forcingCalls());

        probe.reset();
        const BStatus::type stD3 = br.D3F(Ubig,L,a,bv,d,r);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)stD3);
        CHECK_EQUAL(0,probe.jacCalls()); CHECK_EQUAL(0,probe.forcingCalls());

        probe.reset();
        const BStatus::type stDM = br.D3FMixed(Ubig,L,a,0.5,bv,-0.5,d,1.0,r);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)stDM);
        CHECK_EQUAL(0,probe.jacCalls()); CHECK_EQUAL(0,probe.forcingCalls());

        gsInfo << "  [||U|| overflow] Fmumu="<<stMM<<" FpsiMu="<<stPM<<" Fpsipsi="<<stPP
               <<" D3F="<<stD3<<" D3FMixed="<<stDM<<"\n";
    }

    // diagnose on d4w at the branch point with FDScaleFloor = 0: analyse succeeds, the first FD
    // call inside _computeCoefficients fails.
    {
        AlmBranchProblem d4w = d4wBranchProblem();
        Branching brD(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsOptionList opt = Branching::defaultOptions();
        opt.setReal("FDScaleFloor", 0.0);
        brD.setOptions(opt);
        gsVector<real_t> U0(3); U0 << 0,0,0;
        gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;
        Branching::diagnostics diag;
        const BStatus::type st = brD.diagnose(U0, 0.0, true, tangentU0, 1.0, diag);
        gsInfo << "  [diagnose FDScaleFloor=0] st="<<st<<" outcome="<<diag.outcome
               <<" computed="<<diag.computed<<" point.outcome="<<diag.point.outcome<<"\n";
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)st);
        CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)diag.outcome);
        CHECK(!diag.computed);
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)diag.point.outcome);
    }
}

// ===========================================================================
// 35. Kernel stop clause 2: a near-degenerate trailing +-lambda pair, plus first-sweep values
// ===========================================================================
TEST(kernel_stop_clause2_and_first_sweep)
{
    AlmBranchProblem d4w = d4wBranchProblem();

    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsMatrix<real_t> K0 = gsMatrix<real_t>::Zero(5,5);
        K0(0,0)=0; K0(1,1)=0; K0(2,2)=0.5; K0(3,3)=-0.5; K0(4,4)=5.0;
        gsSparseMatrix<real_t> K; toSparseDense(K0,K);
        Branching::kernelResult kr;
        const BStatus::type st = br.computeKernel(K,false,kr);
        gsInfo << "  [clause2] st="<<st<<" dim="<<kr.dim<<" sv2="<<kr.singularValues[2]
               <<" converged="<<kr.converged<<" iterations="<<kr.iterations
               <<" certifiedChange="<<kr.certifiedChange<<" trailingSigmaChange="<<kr.trailingSigmaChange
               <<" subspaceChange="<<kr.subspaceChange<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
        CHECK_EQUAL(2, kr.dim);
        CHECK_CLOSE(0.5, kr.singularValues[2], 1e-6);
        CHECK(kr.converged);
        CHECK(kr.iterations <= 20);
        CHECK(kr.certifiedChange <= 1e-8);
        CHECK(kr.trailingSigmaChange <= 1e-8);
        CHECK(kr.subspaceChange > 1e-7);
    }

    // First-sweep values, KernelMaxIt = 1
    {
        gsOptionList opt = Branching::defaultOptions();
        opt.setInt("KernelMaxIt", 1);
        Branching br1(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        br1.setOptions(opt);

        gsMatrix<real_t> Kf4c = gsMatrix<real_t>::Zero(5,5);
        Kf4c(0,0)=0; Kf4c(1,1)=0; Kf4c(2,2)=1; Kf4c(3,3)=3; Kf4c(4,4)=5;
        gsSparseMatrix<real_t> Ksp4c; toSparseDense(Kf4c,Ksp4c);
        Branching::kernelResult kr4c;
        br1.computeKernel(Ksp4c,false,kr4c);
        gsInfo << "  [clause2 1st sweep F4c] certifiedChange="<<kr4c.certifiedChange
               <<" trailingSigmaChange="<<kr4c.trailingSigmaChange<<"\n";
        CHECK_EQUAL(std::numeric_limits<real_t>::max(), kr4c.certifiedChange);
        CHECK_EQUAL(std::numeric_limits<real_t>::max(), kr4c.trailingSigmaChange);

        gsMatrix<real_t> Kreg = gsMatrix<real_t>::Zero(3,3);
        Kreg(0,0)=1; Kreg(1,1)=2; Kreg(2,2)=3;
        gsSparseMatrix<real_t> Ksp3; toSparseDense(Kreg,Ksp3);
        Branching::kernelResult krReg;
        br1.computeKernel(Ksp3,false,krReg);
        gsInfo << "  [clause2 1st sweep d=0] dim="<<krReg.dim<<" certifiedChange="<<krReg.certifiedChange
               <<" trailingSigmaChange="<<krReg.trailingSigmaChange<<"\n";
        CHECK_EQUAL(0, krReg.dim);
        CHECK_EQUAL(0.0, krReg.certifiedChange);
        CHECK_EQUAL(std::numeric_limits<real_t>::max(), krReg.trailingSigmaChange);
    }
}

// ===========================================================================
// 36. rangeRule::NotApplicable (d = 0), the final guard failing BEFORE the d = 0 override must not
//     leave NotApplicable behind, and the muStar edges on a non-Double point
// ===========================================================================
TEST(not_applicable_rule_and_final_guard_ordering)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    gsVector<real_t> Ureg(3); Ureg << 0,0,0.1;

    // runD's regular point: d = 0, K non-singular.
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        Branching::analysis res;
        const BStatus::type st = br.analyse(Ureg,0.1,true,res);
        gsInfo << "  [NotApplicable 4-arg] st="<<st<<" rule="<<res.rule<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
        CHECK_EQUAL((index_t)BRule::NotApplicable,(index_t)res.rule);
        CHECK(res.FmuInRange);
        CHECK(!res.rangeVerified);
    }
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;
        Branching::analysis res;
        const BStatus::type st = br.analyse(Ureg,0.1,true,tangentU0,1.0,res);
        gsInfo << "  [NotApplicable 6-arg] st="<<st<<" rule="<<res.rule<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
        CHECK_EQUAL((index_t)BRule::NotApplicable,(index_t)res.rule);
        CHECK(res.FmuInRange);
        CHECK(res.rangeVerified);
    }

    // ||F_mu|| overflows, so the final guard fails at a d = 0 (NotApplicable-eligible) point --
    // the rule the final guard leaves behind must be the ORIGINAL hybrid-rule verdict, not
    // NotApplicable.
    {
        gsMatrix<real_t> K0 = gsMatrix<real_t>::Zero(3,3);
        K0(0,0)=1; K0(1,1)=2; K0(2,2)=3;
        gsVector<real_t> Fmu(3); Fmu << 1e200,1e200,1e200;
        AlmBranchProblem lp = linearBranchProblem(K0,Fmu);
        gsVector<real_t> U0 = gsVector<real_t>::Zero(3);
        {
            Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
            Branching::analysis res;
            const BStatus::type st = br.analyse(U0,0.0,true,res);
            gsInfo << "  [overflow guard, 4-arg] st="<<st<<" rule="<<res.rule<<"\n";
            CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)st);
            CHECK_EQUAL((index_t)st,(index_t)res.outcome);
            CHECK_EQUAL((index_t)BRule::AssumedNoTangent,(index_t)res.rule);
        }
        {
            Branching br(lp.Jacobian, lp.Forcing, "SimplicialLDLT");
            gsVector<real_t> tangentU0 = gsVector<real_t>::Zero(3);
            Branching::analysis res;
            const BStatus::type st = br.analyse(U0,0.0,true,tangentU0,1.0,res);
            gsInfo << "  [overflow guard, 6-arg] st="<<st<<" rule="<<res.rule<<"\n";
            CHECK_EQUAL((index_t)BStatus::InvalidInput,(index_t)st);
            CHECK_EQUAL((index_t)st,(index_t)res.outcome);
            CHECK_EQUAL((index_t)BRule::Tangent,(index_t)res.rule);
        }
    }

    // muStar edges: a non-Double point gives diagnose() Success with computed == false, and
    // fine/coarse stay at their coefficients() default (muStarDefined false, muStar 0, FDStep 0).
    {
        Branching br(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
        Branching::diagnostics diag;
        const BStatus::type st = br.diagnose(Ureg, 0.1, true, diag);
        gsInfo << "  [muStar edge, regular] st="<<st<<" computed="<<diag.computed<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
        CHECK(!diag.computed);
        CHECK(!diag.fine.muStarDefined);
        CHECK_EQUAL(0.0, diag.fine.muStar);
        CHECK_EQUAL(0.0, diag.fine.FDStep);
        CHECK(!diag.coarse.muStarDefined);
        CHECK_EQUAL(0.0, diag.coarse.muStar);
        CHECK_EQUAL(0.0, diag.coarse.FDStep);
    }
    {
        AlmBranchProblem tc = twoCylinderBranchProblem();
        Branching br(tc.Jacobian, tc.Forcing, "SimplicialLDLT");
        const real_t s = 1.0/math::sqrt(2.0);
        gsVector<real_t> U(2); U << 0,0;
        gsVector<real_t> tangentU0(2); tangentU0 << s, s;
        Branching::diagnostics diag;
        const BStatus::type st = br.diagnose(U, 1.0, true, tangentU0, 0.0, diag);
        gsInfo << "  [muStar edge, F3 multOne] st="<<st<<" computed="<<diag.computed
               <<" point.type="<<diag.point.type<<"\n";
        CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
        CHECK_EQUAL((index_t)BType::DoubleKernelMultiplicityOne,(index_t)diag.point.type);
        CHECK(!diag.computed);
        CHECK(!diag.fine.muStarDefined);
        CHECK_EQUAL(0.0, diag.fine.muStar);
        CHECK_EQUAL(0.0, diag.fine.FDStep);
        CHECK(!diag.coarse.muStarDefined);
        CHECK_EQUAL(0.0, diag.coarse.muStar);
        CHECK_EQUAL(0.0, diag.coarse.FDStep);
    }
}

// ===========================================================================
// 37. computed stays false on AssemblyFailed: a degree-3 FD point beyond the caller's valid range
// ===========================================================================
TEST(computed_false_on_assembly_failure)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    gsVector<real_t> U0(3); U0<<0,0,0;
    gsVector<real_t> tangentU0(3); tangentU0<<0,0,1;

    // (a) forcing fails for |L| > 1e-5: the fine Fmumu step (~6.06e-6) passes, the coarse step
    // (~2.42e-5) fails.
    {
        AlmBranchProblem wrapped = d4w;
        wrapped.Forcing = [d4w](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & r) -> bool
        {
            if (math::abs(L) > 1e-5) return false;
            return d4w.Forcing(U,L,r);
        };
        Branching br(wrapped.Jacobian, wrapped.Forcing, "SimplicialLDLT");
        Branching::diagnostics diag;
        const BStatus::type st = br.diagnose(U0,0.0,true,tangentU0,1.0,diag);
        gsInfo << "  [forcing fails, |L|>1e-5] st="<<st<<" outcome="<<diag.outcome<<" computed="<<diag.computed
               <<" point.type="<<diag.point.type<<"\n";
        CHECK_EQUAL((index_t)BStatus::AssemblyFailed,(index_t)st);
        CHECK_EQUAL((index_t)st,(index_t)diag.outcome);
        CHECK(!diag.computed);
        CHECK_EQUAL((index_t)BType::Double,(index_t)diag.point.type);
    }
    // (b) forcing fails for L != 0
    {
        AlmBranchProblem wrapped = d4w;
        wrapped.Forcing = [d4w](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & r) -> bool
        {
            if (L != 0.0) return false;
            return d4w.Forcing(U,L,r);
        };
        Branching br(wrapped.Jacobian, wrapped.Forcing, "SimplicialLDLT");
        Branching::diagnostics diag;
        const BStatus::type st = br.diagnose(U0,0.0,true,tangentU0,1.0,diag);
        gsInfo << "  [forcing fails, L!=0] st="<<st<<" outcome="<<diag.outcome<<" computed="<<diag.computed<<"\n";
        CHECK_EQUAL((index_t)BStatus::AssemblyFailed,(index_t)st);
        CHECK_EQUAL((index_t)st,(index_t)diag.outcome);
        CHECK(!diag.computed);
    }
}

// ===========================================================================
// 38. Fixture F2s self-consistency (mu-coupling scaled, sMu = 1 reproduces F2 exactly)
// ===========================================================================
TEST(f2s_fixture_self_consistency)
{
    const gsVector<real_t> U3 = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
    const real_t L = 0.05;
    checkFixtureSelfConsistency(d3wScaledMuBranchProblem(1.0,0.5), U3, L);
    checkFixtureSelfConsistency(d3wScaledMuBranchProblem(0.25,0.5), U3, L);
}

// ===========================================================================
// 38b. Fixture F2e self-consistency (cubic amplitude e, quadratic amplitude g); (e,g) = (0,1)
//      reproduces fixture F2's VALUES (a reduction guard, not a claim of bitwise identity: the
//      expression trees differ)
// ===========================================================================
TEST(f2e_fixture_self_consistency)
{
    const gsVector<real_t> U3 = (gsVector<real_t>(3) << 0.3,-0.2,0.1).finished();
    const real_t L = 0.05;
    checkFixtureSelfConsistency(d3wCubicBranchProblem(1.0,2.0,0.5), U3, L);
    checkFixtureSelfConsistency(d3wCubicBranchProblem(-0.7,1.3,0.5), U3, L);

    const AlmBranchProblem f2e0 = d3wCubicBranchProblem(0.0,1.0,0.5);
    const AlmBranchProblem f2   = d3wBranchProblem(0.5);

    const gsVector<real_t> Rdiff = f2e0.Residual(U3,L) - f2.Residual(U3,L);
    gsInfo << "  [F2e reduction] |R_F2e - R_F2|="<<Rdiff.cwiseAbs().maxCoeff()<<"\n";
    CHECK(Rdiff.cwiseAbs().maxCoeff() <= 1e-14);

    gsSparseMatrix<real_t> Ke0sp, Kf2sp;
    CHECK(f2e0.Jacobian(U3,L,Ke0sp));
    CHECK(f2.Jacobian(U3,L,Kf2sp));
    const gsMatrix<real_t> Kdiff = gsMatrix<real_t>(Ke0sp) - gsMatrix<real_t>(Kf2sp);
    gsInfo << "  [F2e reduction] |J_F2e - J_F2|="<<Kdiff.cwiseAbs().maxCoeff()<<"\n";
    CHECK(Kdiff.cwiseAbs().maxCoeff() <= 1e-14);

    gsVector<real_t> fe0, ff2;
    CHECK(f2e0.Forcing(U3,L,fe0));
    CHECK(f2.Forcing(U3,L,ff2));
    const gsVector<real_t> Fdiff = fe0 - ff2;
    gsInfo << "  [F2e reduction] |Forcing_F2e - Forcing_F2|="<<Fdiff.cwiseAbs().maxCoeff()<<"\n";
    CHECK(Fdiff.cwiseAbs().maxCoeff() <= 1e-14);
}

// ===========================================================================
// 39. Huge but finite kappa keeps the degree-2 block: fixture F2s at sMu = 1e-200, c = 0
// ===========================================================================
TEST(huge_kappa_keeps_degree2_block)
{
    AlmBranchProblem f2s = d3wScaledMuBranchProblem(1e-200, 0.0);
    Branching br(f2s.Jacobian, f2s.Forcing, "SimplicialLDLT");
    gsVector<real_t> U0(3); U0<<0,0,0;
    gsVector<real_t> tangentU0(3); tangentU0<<0,0,1;
    Branching::diagnostics diag;
    const BStatus::type st = br.diagnose(U0,0.0,true,tangentU0,1.0,diag);
    gsInfo << "  [huge kappa] st="<<st<<" computed="<<diag.computed<<" fine.cubicComputed="
           <<diag.fine.cubicComputed<<" coarse.cubicComputed="<<diag.coarse.cubicComputed<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
    CHECK(diag.computed);
    CHECK(!diag.fine.cubicComputed);
    CHECK(!diag.coarse.cubicComputed);

    const Branching::coefficients & fine = diag.fine;
    gsInfo << "  [huge kappa] b2="<<fine.b2<<" kappa0="<<fine.kappa0<<" kappa1="<<fine.kappa1
           <<" a3.size()="<<fine.a3.size()<<" y3.size()="<<fine.y3.size()
           <<" muStarDefined="<<fine.muStarDefined<<" muStar="<<fine.muStar
           <<" t0Effect="<<fine.t0Effect<<" p2="<<fine.p2<<" maxRel2Scaled="<<fine.maxRel2Scaled<<"\n";
    CHECK(fine.b2 != 0.0);
    CHECK_EQUAL(0.0, fine.kappa0);
    CHECK_EQUAL(0.0, fine.kappa1);
    CHECK_EQUAL(0, fine.a3.size());
    CHECK_EQUAL(0, fine.y3.size());
    CHECK(!fine.muStarDefined);
    CHECK_EQUAL(0.0, fine.muStar);
    CHECK_EQUAL(0.0, fine.t0Effect);
    CHECK(fine.a2.allFinite());
    CHECK(math::abs(fine.p2 - 1.0) <= 1e-5);
    CHECK(fine.maxRel2Scaled >= 1.0);
}

// ===========================================================================
// 40. Overloads and step sets: fine/coarse FDStep bitwise x4, stepScale = 1 at U=0,L=0, 4-arg vs
//     6-arg diagnose agree bitwise on fine.a2/B/a3
// ===========================================================================
TEST(overloads_and_step_sets)
{
    AlmBranchProblem d4w = d4wBranchProblem();
    gsVector<real_t> U0(3); U0<<0,0,0;
    gsVector<real_t> tangentU0(3); tangentU0<<0,0,1;

    Branching br4(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
    Branching::diagnostics diag4;
    const BStatus::type st4 = br4.diagnose(U0,0.0,true,diag4);
    CHECK_EQUAL((index_t)BStatus::Success,(index_t)st4);
    CHECK(diag4.computed);

    Branching br6(d4w.Jacobian, d4w.Forcing, "SimplicialLDLT");
    Branching::diagnostics diag6;
    const BStatus::type st6 = br6.diagnose(U0,0.0,true,tangentU0,1.0,diag6);
    CHECK_EQUAL((index_t)BStatus::Success,(index_t)st6);
    CHECK(diag6.computed);

    // FDStep/stepScale are scalars (safe to read even if !computed), but only meaningful once
    // diagnose() actually computed a step set.
    if (diag4.computed)
    {
        const real_t fdStepOpt = Branching::defaultOptions().getReal("FDStep");
        gsInfo << "  [step sets] fine.FDStep="<<diag4.fine.FDStep<<" (expect "<<fdStepOpt<<") coarse.FDStep="
               <<diag4.coarse.FDStep<<" (expect "<<4.0*diag4.fine.FDStep<<")\n";
        CHECK_EQUAL(fdStepOpt, diag4.fine.FDStep);
        CHECK_EQUAL(4.0*diag4.fine.FDStep,  diag4.coarse.FDStep);
        CHECK_EQUAL(4.0*diag4.fine.FDStep3, diag4.coarse.FDStep3);
        CHECK_EQUAL(1.0, diag4.fine.stepScaleU);
        CHECK_EQUAL(1.0, diag4.fine.stepScaleL);
    }

    gsInfo << "  [step sets] 4-arg rule="<<diag4.point.rule<<" 6-arg rule="<<diag6.point.rule<<"\n";
    CHECK_EQUAL((index_t)BRule::AssumedNoTangent,(index_t)diag4.point.rule);
    CHECK_EQUAL((index_t)BRule::Tangent,(index_t)diag6.point.rule);

    // a2/B are degree-2 (safe once computed); a3 is degree-3 and additionally needs cubicComputed
    // on BOTH sides before the Eigen == comparison touches its storage.
    if (diag4.computed && diag6.computed)
    {
        gsInfo << "  [step sets] fine.a2 (4-arg)=("<<diag4.fine.a2.row(0)<<" ; "<<diag4.fine.a2.row(1)
               <<") (6-arg)=("<<diag6.fine.a2.row(0)<<" ; "<<diag6.fine.a2.row(1)<<")\n";
        CHECK(diag4.fine.a2 == diag6.fine.a2);
        CHECK(diag4.fine.B  == diag6.fine.B);

        CHECK(diag4.fine.cubicComputed);
        CHECK(diag6.fine.cubicComputed);
        if (diag4.fine.cubicComputed && diag6.fine.cubicComputed)
        {
            gsInfo << "  [step sets] fine.a3 (4-arg) vs (6-arg): max|diff|="
                   <<(diag4.fine.a3 - diag6.fine.a3).cwiseAbs().maxCoeff()<<"\n";
            CHECK(diag4.fine.a3 == diag6.fine.a3);
        }
    }
}

// ===========================================================================
// 41. Purity of gsALMBase::branchPointDiagnostics on a real gsALMBase subclass (both with and
//     without a state-dependent forcing function bound)
// ===========================================================================

/// gsALMBase::branchPointDiagnostics's purity contract exercised on a real subclass: a counting
/// sentinel Jacobian_t that always returns false (so it cannot, by itself, assemble anything),
/// plus an override of the F9 hook the diagnostics helper actually binds. If the helper's factored
/// solver, kernel or FD kit ever fell through to the ALM's own m_solver/m_jacMat/m_V, EITHER this
/// sentinel would be called, or the recorded before/after state below would disagree.
class DiagPurityALM : public gsALMLoadControl<real_t>
{
    typedef gsALMLoadControl<real_t> Base;
public:
    DiagPurityALM(gsStructuralAnalysisOps<real_t>::Jacobian_t & J, gsStructuralAnalysisOps<real_t>::ALResidual_t & R,
                  gsVector<real_t> & F, const AlmBranchProblem & prob)
    : Base(J,R,F), m_prob(prob), m_hookCalls(0) {}

    /// Installs a known state directly into the protected members the diagnostics helper must
    /// leave untouched, and factorises \a K on the solver it must also leave untouched.
    void installState(const gsVector<real_t> & V, const gsVector<real_t> & Vleft, real_t err,
                      const gsSparseMatrix<real_t> & K)
    { this->m_V = V; this->m_Vleft = Vleft; this->m_SPModeError = err; this->m_jacMat = K; this->factorizeMatrix(K); }

    gsMatrix<real_t> jacMatDense() const { return gsMatrix<real_t>(this->m_jacMat); }
    gsVector<real_t> baseSolve(const gsVector<real_t> & rhs) { return this->solveSystem(rhs); }
    index_t hookCalls() const { return m_hookCalls; }

protected:
    bool _assembleBranchJacobian(const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) override
    { ++m_hookCalls; return m_prob.Jacobian(U, L, K); }

private:
    AlmBranchProblem m_prob;
    index_t          m_hookCalls;
};

TEST(branch_point_diagnostics_purity)
{
    AlmBranchProblem prob = d4wBranchProblem();

    index_t sentinelCalls = 0;
    gsStructuralAnalysisOps<real_t>::Jacobian_t sentinelJac =
        [&sentinelCalls](gsVector<real_t> const &, gsSparseMatrix<real_t> &) -> bool
        { ++sentinelCalls; return false; };
    gsStructuralAnalysisOps<real_t>::ALResidual_t R =
        [](gsVector<real_t> const & u, real_t lambda, gsVector<real_t> & result) -> bool
        { result = d4wResidual(u,lambda,3.0,0.5,1.0); return true; };
    gsVector<real_t> F(3); F << 0,0,1;

    DiagPurityALM alm(sentinelJac, R, F, prob);
    alm.setForcingFunction(prob.Forcing);
    alm.applyOptions();
    gsVector<real_t> Uref(3); Uref << 0.3,-0.2,0.1;
    const real_t Lref = 0.05;
    alm.setSolution(Uref, Lref);

    gsVector<real_t> Vin(3); Vin << 1.0,2.0,3.0; Vin /= math::sqrt(14.0);
    gsVector<real_t> Vleftin(3); Vleftin << 3.0,-1.0,2.0; Vleftin /= math::sqrt(14.0);
    const real_t errIn = 0.125;
    gsMatrix<real_t> Kfac(3,3);
    Kfac << 4,1,0, 1,3,1, 0,1,2;
    gsSparseMatrix<real_t> KfacSp; toSparseDense(Kfac,KfacSp);
    alm.installState(Vin, Vleftin, errIn, KfacSp);

    const gsVector<real_t> Vbefore      = alm.solutionV();
    const gsVector<real_t> VleftBefore  = alm.solutionVLeft();
    const real_t errBefore              = alm.criticalModeError();
    const gsVector<real_t> Ubefore      = alm.solutionU();
    const real_t Lbefore                = alm.solutionL();
    const gsMatrix<real_t> jacBefore    = alm.jacMatDense();
    gsVector<real_t> rhs(3); rhs << 1,-1,2;
    const gsVector<real_t> solveBefore  = alm.baseSolve(rhs);

    gsVector<real_t> tangentU0(3); tangentU0 << 0,0,1;
    gsALMBranching<real_t>::diagnostics diag;
    const BStatus::type st = alm.branchPointDiagnostics(gsVector<real_t>::Zero(3), 0.0, tangentU0, 1.0, diag);
    gsInfo << "  [purity] st="<<st<<" computed="<<diag.computed<<" hookCalls="<<alm.hookCalls()
           <<" sentinelCalls="<<sentinelCalls<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success,(index_t)st);
    CHECK(diag.computed);

    CHECK(alm.solutionV()     == Vbefore);
    CHECK(alm.solutionVLeft() == VleftBefore);
    CHECK_EQUAL(errBefore, alm.criticalModeError());
    CHECK(alm.solutionU()     == Ubefore);
    CHECK_EQUAL(Lbefore, alm.solutionL());
    CHECK(alm.jacMatDense()   == jacBefore);
    CHECK(alm.baseSolve(rhs)  == solveBefore);

    CHECK_EQUAL(0, sentinelCalls);
    CHECK(alm.hookCalls() > 0);

    Branching direct(prob.Jacobian, prob.Forcing, "SimplicialLDLT");
    Branching::diagnostics diagDirect;
    const BStatus::type stDirect =
        direct.diagnose(gsVector<real_t>::Zero(3), 0.0, true, tangentU0, 1.0, diagDirect);
    gsInfo << "  [purity, direct] st="<<stDirect<<" computed="<<diagDirect.computed<<"\n";
    CHECK_EQUAL((index_t)BStatus::Success,(index_t)stDirect);
    CHECK(diagDirect.computed);
    if (diag.computed && diagDirect.computed)
    {
        CHECK(diag.point.right.basis == diagDirect.point.right.basis);
        CHECK(diag.fine.a2 == diagDirect.fine.a2);
        CHECK(diag.fine.B  == diagDirect.fine.B);
        CHECK(diag.fine.cubicComputed);
        CHECK(diagDirect.fine.cubicComputed);
        if (diag.fine.cubicComputed && diagDirect.fine.cubicComputed)
            CHECK(diag.fine.a3 == diagDirect.fine.a3);
    }

    // Second probe WITHOUT setForcingFunction: the constant m_forcing = (0,0,1) path. At D4's
    // branch point a2 is exactly 0 (the kernel-plane directions kill every F_psipsi term, see
    // d4wFpsipsiClosed at x = y = 0), so kappa0 = kappa1 = -0 exactly, not FD noise: D3FMixed's
    // cL argument is then exactly 0 on every degree-3 call, and its forcing half never runs on
    // EITHER path (the `if (cL != T(0))` guard is false for a signed zero). F_mu = (0,0,-1) at U*
    // on both paths too, so this fixture cannot separate the two forcing-binding paths at all --
    // fine.a3/B come out BITWISE identical, and the 1e-12 tolerance below is not being exercised.
    index_t sentinelCalls2 = 0;
    gsStructuralAnalysisOps<real_t>::Jacobian_t sentinelJac2 =
        [&sentinelCalls2](gsVector<real_t> const &, gsSparseMatrix<real_t> &) -> bool
        { ++sentinelCalls2; return false; };
    DiagPurityALM alm2(sentinelJac2, R, F, prob);
    alm2.applyOptions();
    alm2.setSolution(Uref, Lref);
    alm2.installState(Vin, Vleftin, errIn, KfacSp);
    gsALMBranching<real_t>::diagnostics diag2;
    const BStatus::type st2 = alm2.branchPointDiagnostics(gsVector<real_t>::Zero(3), 0.0, tangentU0, 1.0, diag2);
    CHECK_EQUAL((index_t)BStatus::Success,(index_t)st2);
    CHECK(diag2.computed);

    // a3/B are subtracted across two independent diagnostics() calls: gate on both being computed,
    // both having a cubic block, and matching shapes, before the Eigen subtraction touches storage.
    const bool a3Comparable = diag.computed && diag2.computed
                            && diag.fine.cubicComputed && diag2.fine.cubicComputed
                            && diag.fine.a3.rows() == diag2.fine.a3.rows()
                            && diag.fine.a3.cols() == diag2.fine.a3.cols()
                            && diag.fine.B.rows()  == diag2.fine.B.rows()
                            && diag.fine.B.cols()  == diag2.fine.B.cols();
    if (a3Comparable)
    {
        const real_t maxDiffA3 = (diag.fine.a3 - diag2.fine.a3).cwiseAbs().maxCoeff();
        const real_t maxDiffB  = (diag.fine.B  - diag2.fine.B ).cwiseAbs().maxCoeff();
        gsInfo << "  [purity, no forcingFun] max|diff a3|="<<maxDiffA3<<" max|diff B|="<<maxDiffB<<"\n";
        CHECK(maxDiffA3 <= 1e-12);
        CHECK(maxDiffB  <= 1e-12);
    }
    else
    {
        gsInfo << "  [purity, no forcingFun] NOT comparable: computed="<<diag.computed<<"/"<<diag2.computed
               <<" cubicComputed="<<diag.fine.cubicComputed<<"/"<<diag2.fine.cubicComputed<<"\n";
        CHECK(a3Comparable);
    }
}

} // SUITE(gsALMBranching_test)
