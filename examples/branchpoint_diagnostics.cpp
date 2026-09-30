/** @file branchpoint_diagnostics.cpp

    @brief Phase-A branch-point diagnostics table: prints what gsALMBranching::diagnose() (and
    gsALMBase::branchPointDiagnostics(), the entry point a consumer calls) return at a double
    branch point, at two finite-difference step sets, for three closed-form m = 2 toy problems.

    Toys (Wouters (2019) Sec. 7.6.1 normal forms; U = (x,y,w) unless noted, L = the load factor):
      * D4+w:  R = s*(L*x - x^3 - b*x*y^2 + c*x*w,  L*y - y^3 - b*y*x^2 + c*y*w,  w - L - x^2 - y^2).
               At U* = 0, L* = 0 the Jacobian is s*diag(0,0,1): a D4-equivariant point (invariant
               under x<->y and x->-x) whose degree-2 coefficients vanish identically (the quadratic
               terms of R kill every kernel-plane F_psipsi contraction at U* = 0), so the point is
               discriminated by its degree-3 block alone. Its closed forms
               p3 = (b-1)s/4, d4Residual = (1+c)(b-1)s^2, normB = (1+c)s calibrate that block.
      * D3+w:  R = (L*x + x^2 - y^2 + c*x*w,  L*y - 2*x*y + c*y*w,  w - L - x^2 - y^2), the
               quadratic normal form zdot = L*z + zbar^2 (z = x+iy) plus an eliminable w. Its
               degree-2 block does NOT vanish (p2 = 1 in closed form), the opposite of D4+w, so the
               pair of toys discriminates the degree-2 machinery from the degree-3 one.
      * two-cylinder: R = (x^2+L^2-1, y^2+L^2-1). At (0,0;1) the Jacobian is exactly 0 (a 2-D
               kernel of F_psi) while F_mu = (-2,-2) is not in its range: Wouters (2019) Def. 7.2
               gives multiplicity 1, so diagnose() must classify the point
               DoubleKernelMultiplicityOne rather than Double -- the m = 2 reduced-system machinery
               does not apply here, and this driver's exit code demands the classification says so.

    Runs 1-2 (D4+w) demonstrate the two equivalent entry points a caller may use: the
    gsALMBranching helper directly (run 1), and gsALMBase::branchPointDiagnostics through an
    L-honouring gsALMBase::_assembleBranchJacobian override (run 2) -- the entry the CH
    (Cahn-Hilliard, OpInf) consumer calls. The CH diagnostics themselves are computed on the OpInf
    side and are out of scope here: gsStructuralAnalysis carries no OpInf dependency.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst
*/

#include <gismo.h>

#include <gsStructuralAnalysis/src/gsStructuralAnalysisTools/gsStructuralAnalysisTypes.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMBranching.h>
#include <gsStructuralAnalysis/src/gsALMSolvers/gsALMLoadControl.h>

using namespace gismo;

typedef gsALMBranching<real_t> Branching;
typedef Branching::status      BStatus;
typedef Branching::pointType   BPointType;
typedef Branching::rangeRule   BRangeRule;

namespace {

// ---------------------------------------------------------------------------------------------
// Dense -> sparse with the FULL pattern: every entry is inserted, column by column, zeros
// included. A missing diagonal structural zero would silently change the pattern the shift
// ladder's sigma*I sees -- this matters for the two-cylinder toy, whose Jacobian is exactly 0 at
// its branch point.
// ---------------------------------------------------------------------------------------------
void toSparseDense(const gsMatrix<real_t> & K, gsSparseMatrix<real_t> & m)
{
    const index_t rows = K.rows(), cols = K.cols();
    m.resize(rows, cols);
    m.reserve(gsVector<index_t>::Constant(cols, rows));
    for (index_t j = 0; j != cols; ++j)
        for (index_t i = 0; i != rows; ++i)
            m.insert(i,j) = K(i,j);
    m.makeCompressed();
}

// ---------------------------------------------------------------------------------------------
// D4+w: R = s*(L*x - x^3 - b*x*y^2 + c*x*w, L*y - y^3 - b*y*x^2 + c*y*w, w - L - x^2 - y^2).
// ---------------------------------------------------------------------------------------------
gsMatrix<real_t> d4wJacobianDense(const gsVector<real_t> & U, real_t L, real_t b, real_t c, real_t s)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsMatrix<real_t> K(3,3);
    K(0,0) = s*(L - 3.0*x*x - b*y*y + c*w);   K(0,1) = s*(-2.0*b*x*y);                  K(0,2) = s*(c*x);
    K(1,0) = s*(-2.0*b*x*y);                  K(1,1) = s*(L - 3.0*y*y - b*x*x + c*w);   K(1,2) = s*(c*y);
    K(2,0) = s*(-2.0*x);                      K(2,1) = s*(-2.0*y);                      K(2,2) = s*(1.0);
    return K;
}

gsVector<real_t> d4wResidual(const gsVector<real_t> & U, real_t L, real_t b, real_t c, real_t s)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsVector<real_t> R(3);
    R[0] = s*(L*x - x*x*x - b*x*y*y + c*x*w);
    R[1] = s*(L*y - y*y*y - b*y*x*x + c*y*w);
    R[2] = s*(w - L - x*x - y*y);
    return R;
}

// ---------------------------------------------------------------------------------------------
// D3+w: R = (L*x + x^2 - y^2 + c*x*w, L*y - 2*x*y + c*y*w, w - L - x^2 - y^2).
// ---------------------------------------------------------------------------------------------
gsMatrix<real_t> d3wJacobianDense(const gsVector<real_t> & U, real_t L, real_t c)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsMatrix<real_t> K(3,3);
    K(0,0) = L + 2.0*x + c*w;   K(0,1) = -2.0*y;            K(0,2) = c*x;
    K(1,0) = -2.0*y;            K(1,1) = L - 2.0*x + c*w;   K(1,2) = c*y;
    K(2,0) = -2.0*x;            K(2,1) = -2.0*y;            K(2,2) = 1.0;
    return K;
}

// ---------------------------------------------------------------------------------------------
// two-cylinder: R = (x^2 + L^2 - 1, y^2 + L^2 - 1).
// ---------------------------------------------------------------------------------------------
gsMatrix<real_t> twoCylinderJacobianDense(const gsVector<real_t> & U)
{
    gsMatrix<real_t> K(2,2);
    K.setZero();
    K(0,0) = 2.0*U[0];
    K(1,1) = 2.0*U[1];
    return K;
}

// ---------------------------------------------------------------------------------------------
// A gsALMLoadControl subclass whose _assembleBranchJacobian override honours L with the D4+w
// Jacobian above -- the shape of override a shell (or the CH consumer's continuation solver)
// whose stiffness depends on L must provide, per gsALMBase::branchPointDiagnostics's @warning
// that the default hook ignores L.
// ---------------------------------------------------------------------------------------------
class D4LoadControl : public gsALMLoadControl<real_t>
{
    typedef gsALMLoadControl<real_t> Base;
public:
    D4LoadControl(gsStructuralAnalysisOps<real_t>::Jacobian_t & J,
                 gsStructuralAnalysisOps<real_t>::ALResidual_t & R,
                 gsVector<real_t> & F, real_t b, real_t c, real_t s)
    : Base(J,R,F), m_b(b), m_c(c), m_s(s) {}

protected:
    bool _assembleBranchJacobian(const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) override
    {
        toSparseDense(d4wJacobianDense(U, L, m_b, m_c, m_s), K);
        return true;
    }

private:
    real_t m_b, m_c, m_s;
};

std::string statusName(BStatus::type st)
{
    switch (st)
    {
        case BStatus::Success:             return "Success";
        case BStatus::AssemblyFailed:      return "AssemblyFailed";
        case BStatus::FactorizationFailed: return "FactorizationFailed";
        case BStatus::InvalidInput:        return "InvalidInput";
        default:                           return "Unknown";
    }
}

std::string pointTypeName(BPointType::type t)
{
    switch (t)
    {
        case BPointType::Regular:                    return "Regular";
        case BPointType::TurningPoint:                return "TurningPoint";
        case BPointType::Simple:                      return "Simple";
        case BPointType::Double:                      return "Double";
        case BPointType::DoubleKernelMultiplicityOne: return "DoubleKernelMultiplicityOne";
        case BPointType::HigherOrder:                 return "HigherOrder";
        case BPointType::Unresolved:                  return "Unresolved";
        default:                                      return "Unknown";
    }
}

std::string rangeRuleName(BRangeRule::type r)
{
    switch (r)
    {
        case BRangeRule::AssumedNoTangent: return "AssumedNoTangent";
        case BRangeRule::Tangent:          return "Tangent";
        case BRangeRule::NoiseFloor:       return "NoiseFloor";
        case BRangeRule::Ratio:            return "Ratio";
        case BRangeRule::NotApplicable:    return "NotApplicable";
        default:                           return "Unknown";
    }
}

void printCell(real_t val)  { gsInfo << std::setw(20) << std::left << val; }
void printCell(bool val)    { gsInfo << std::setw(20) << std::left << (val ? "true" : "false"); }
void printCellNA(real_t val, bool ok)
{
    if (ok) gsInfo << std::setw(20) << std::left << val;
    else    gsInfo << std::setw(20) << std::left << "n/a";
}

// ---------------------------------------------------------------------------------------------
// Prints the header line, and -- only when d.computed -- the fine (h) / coarse (4h) rows (FD
// steps, degree-2 block, degree-3 block, muStar, t0Effect, cancellation, p2/p3/normB/d4Residual),
// followed by both step sets' full 2x4 a3Cancellation (Koiter cancellation ratio) matrices. Every
// degree-3 field is printed "n/a" for a step set whose cubicComputed is false -- fine and coarse
// can disagree on it even though diagnose() returns Success (gsALMBranching.h coefficients::
// cubicComputed).
// ---------------------------------------------------------------------------------------------
void printTable(const std::string & name, const Branching::diagnostics & d)
{
    gsInfo << "\n=== " << name << " ===\n";
    gsInfo << "outcome=" << statusName(d.outcome)
           << "  point.type=" << pointTypeName(d.point.type)
           << "  point.rule=" << rangeRuleName(d.point.rule)
           << "  point.right.dim=" << d.point.right.dim
           << "  computed=" << (d.computed ? "true" : "false") << "\n";

    if (!d.computed)
        return;

    const Branching::coefficients & f = d.fine;
    const Branching::coefficients & c = d.coarse;

    gsInfo << std::setw(20) << std::left << "quantity" << std::setw(20) << std::left << "fine (h)" << "coarse (4h)\n";

    gsInfo << std::setw(20) << std::left << "FDStep";          printCell(f.FDStep);          printCell(c.FDStep);          gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "FDStep3";         printCell(f.FDStep3);         printCell(c.FDStep3);         gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "|a2|_F";          printCell(f.a2.norm());       printCell(c.a2.norm());       gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "cubicComputed";   printCell(f.cubicComputed);   printCell(c.cubicComputed);   gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "|a3|_F";
        printCellNA(f.a3.norm(), f.cubicComputed); printCellNA(c.a3.norm(), c.cubicComputed); gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "maxRel2Scaled";   printCell(f.maxRel2Scaled);   printCell(c.maxRel2Scaled);   gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "maxRel3Scaled";
        printCellNA(f.maxRel3Scaled, f.cubicComputed); printCellNA(c.maxRel3Scaled, c.cubicComputed); gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "muStarDefined";   printCell(f.muStarDefined);   printCell(c.muStarDefined);   gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "muStar";
        printCellNA(f.muStar, f.muStarDefined); printCellNA(c.muStar, c.muStarDefined); gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "t0Effect";
        printCellNA(f.t0Effect, f.cubicComputed); printCellNA(c.t0Effect, c.cubicComputed); gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "min a3Cancel.";
        printCellNA(f.cubicComputed ? f.a3Cancellation.minCoeff() : real_t(0), f.cubicComputed);
        printCellNA(c.cubicComputed ? c.a3Cancellation.minCoeff() : real_t(0), c.cubicComputed);
        gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "p2";              printCell(f.p2);              printCell(c.p2);              gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "p3";
        printCellNA(f.p3, f.cubicComputed); printCellNA(c.p3, c.cubicComputed); gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "normB";           printCell(f.normB);           printCell(c.normB);           gsInfo << "\n";
    gsInfo << std::setw(20) << std::left << "d4Residual";
        printCellNA(f.d4Residual, f.cubicComputed); printCellNA(c.d4Residual, c.cubicComputed); gsInfo << "\n";

    if (f.cubicComputed) gsInfo << "a3Cancellation (fine):\n"   << f.a3Cancellation << "\n";
    else                 gsInfo << "a3Cancellation (fine): n/a\n";
    if (c.cubicComputed) gsInfo << "a3Cancellation (coarse):\n" << c.a3Cancellation << "\n";
    else                 gsInfo << "a3Cancellation (coarse): n/a\n";
}

} // anonymous namespace

int main(int argc, char *argv[])
{
    real_t b     = 3.0;
    real_t c     = 0.5;
    real_t s     = 1.0;
    real_t c3    = 0.5;
    real_t floor = 1.0;

    gsCmdLine cmd("Phase-A branch-point diagnostics: the gsALMBranching::diagnose() / "
                  "gsALMBase::branchPointDiagnostics() table for the D4+w, D3+w and "
                  "two-cylinder toys, at the fine (h) and coarse (4h) FD step sets.");
    cmd.addReal("b","bCoef",  "D4+w cubic self-coupling b", b);
    cmd.addReal("c","cCoef",  "D4+w w-coupling c", c);
    cmd.addReal("s","sScale", "D4+w overall residual scale s", s);
    cmd.addReal("","c3",      "D3+w w-coupling c", c3);
    cmd.addReal("","floor",   "FDScaleFloor: the FD kit's state-scale floor, applied to every "
                              "diagnose()/branchPointDiagnostics() call below", floor);
    try { cmd.getValues(argc,argv); } catch (int rv) { return rv; }

    gsInfo << std::scientific << std::setprecision(6);

    bool allSuccess = true;
    std::string failReason;

    gsOptionList branchOpts;
    branchOpts.addReal("FDScaleFloor", "state-scale floor override", floor);

    // ============================================================= D4+w, run 1: the helper =====
    gsVector<real_t> UstarD4 = gsVector<real_t>::Zero(3);
    const real_t LstarD4 = 0.0;
    gsVector<real_t> tangentU0D4 = gsVector<real_t>::Zero(3); tangentU0D4[2] = 1.0;
    const real_t tangentL0D4 = 1.0;

    Branching::BranchJacobian_t jacD4 =
        [b,c,s](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
        { toSparseDense(d4wJacobianDense(U,L,b,c,s), K); return true; };
    Branching::ALForce_t forcingD4 =
        [s](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
        { GISMO_UNUSED(L); result.resize(3); result << -s*U[0], -s*U[1], s*1.0; return true; };

    Branching brD4(jacD4, forcingD4, "SimplicialLDLT");
    brD4.setOptions(branchOpts);

    Branching::diagnostics diagD4;
    const BStatus::type stD4 = brD4.diagnose(UstarD4, LstarD4, true, tangentU0D4, tangentL0D4, diagD4);
    printTable("D4+w (helper)", diagD4);
    if (stD4 != BStatus::Success) { allSuccess = false; failReason = "D4+w helper: outcome != Success"; }
    else if (!diagD4.computed)    { allSuccess = false; failReason = "D4+w helper: computed == false"; }

    // ===================================================== D4+w, run 2: the gsALMBase entry =====
    gsStructuralAnalysisOps<real_t>::Jacobian_t jacBaseD4 =
        [b,c,s](const gsVector<real_t> & U, gsSparseMatrix<real_t> & K) -> bool
        { toSparseDense(d4wJacobianDense(U,0.0,b,c,s), K); return true; };
    gsStructuralAnalysisOps<real_t>::ALResidual_t resD4 =
        [b,c,s](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
        { result = d4wResidual(U,L,b,c,s); return true; };
    gsVector<real_t> ForceD4(3); ForceD4 << 0.0, 0.0, s;

    D4LoadControl almD4(jacBaseD4, resD4, ForceD4, b, c, s);
    almD4.setForcingFunction(forcingD4);
    almD4.applyOptions();

    Branching::diagnostics diagD4Base;
    const BStatus::type stD4Base =
        almD4.branchPointDiagnostics(UstarD4, LstarD4, tangentU0D4, tangentL0D4, diagD4Base, branchOpts);
    printTable("D4+w (gsALMBase entry)", diagD4Base);
    if (stD4Base != BStatus::Success) { allSuccess = false; failReason = "D4+w gsALMBase entry: outcome != Success"; }
    else if (!diagD4Base.computed)    { allSuccess = false; failReason = "D4+w gsALMBase entry: computed == false"; }

    const bool bothComputed = diagD4.computed && diagD4Base.computed;
    const bool bothCubic    = bothComputed && diagD4.fine.cubicComputed && diagD4Base.fine.cubicComputed;
    std::string a3MatchStr = "n/a", bMatchStr = "n/a";
    if (bothCubic)    a3MatchStr = (diagD4.fine.a3 == diagD4Base.fine.a3) ? "true" : "false";
    if (bothComputed) bMatchStr  = (diagD4.fine.B  == diagD4Base.fine.B)  ? "true" : "false";
    gsInfo << "\nD4+w helper vs gsALMBase entry: fine.a3 equal=" << a3MatchStr
           << "  fine.B equal=" << bMatchStr << "\n";

    gsInfo << "\nD4+w closed forms (b=" << b << ", c=" << c << ", s=" << s << "):"
              " p3=" << (b-1.0)*s/4.0
           << "  d4Residual=" << (1.0+c)*(b-1.0)*s*s
           << "  normB=" << (1.0+c)*s << "\n";

    // ==================================================================== D3+w, run 3 ===========
    gsVector<real_t> UstarD3 = gsVector<real_t>::Zero(3);
    const real_t LstarD3 = 0.0;
    gsVector<real_t> tangentU0D3 = gsVector<real_t>::Zero(3); tangentU0D3[2] = 1.0;
    const real_t tangentL0D3 = 1.0;

    Branching::BranchJacobian_t jacD3 =
        [c3](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
        { toSparseDense(d3wJacobianDense(U,L,c3), K); return true; };
    Branching::ALForce_t forcingD3 =
        [](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
        { GISMO_UNUSED(L); result.resize(3); result << -U[0], -U[1], 1.0; return true; };

    Branching brD3(jacD3, forcingD3, "SimplicialLDLT");
    brD3.setOptions(branchOpts);

    Branching::diagnostics diagD3;
    const BStatus::type stD3 = brD3.diagnose(UstarD3, LstarD3, true, tangentU0D3, tangentL0D3, diagD3);
    printTable("D3+w (helper)", diagD3);
    if (stD3 != BStatus::Success) { allSuccess = false; failReason = "D3+w helper: outcome != Success"; }
    else if (!diagD3.computed)    { allSuccess = false; failReason = "D3+w helper: computed == false"; }

    gsInfo << "\nD3+w closed form (c=" << c3 << "): p2=1.0\n";

    // ============================================================= two-cylinder, run 4 ==========
    gsVector<real_t> UstarTC(2); UstarTC << 0.0, 0.0;
    const real_t LstarTC = 1.0;
    gsVector<real_t> tangentU0TC(2); tangentU0TC << 1.0/math::sqrt(2.0), 1.0/math::sqrt(2.0);
    const real_t tangentL0TC = 0.0;

    Branching::BranchJacobian_t jacTC =
        [](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
        { GISMO_UNUSED(L); toSparseDense(twoCylinderJacobianDense(U), K); return true; };
    Branching::ALForce_t forcingTC =
        [](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
        { GISMO_UNUSED(U); result.resize(2); result << -2.0*L, -2.0*L; return true; };

    Branching brTC(jacTC, forcingTC, "SimplicialLDLT");
    brTC.setOptions(branchOpts);

    Branching::diagnostics diagTC;
    const BStatus::type stTC = brTC.diagnose(UstarTC, LstarTC, true, tangentU0TC, tangentL0TC, diagTC);
    printTable("two-cylinder (helper)", diagTC);
    if (stTC != BStatus::Success) { allSuccess = false; failReason = "two-cylinder helper: outcome != Success"; }
    else if (diagTC.computed)     { allSuccess = false; failReason = "two-cylinder helper: computed == true (expected false)"; }
    else if (diagTC.point.type != BPointType::DoubleKernelMultiplicityOne)
    { allSuccess = false; failReason = "two-cylinder helper: point.type != DoubleKernelMultiplicityOne"; }

    if (!allSuccess)
    {
        gsInfo << "\n[FAIL] " << failReason << "\n";
        return EXIT_FAILURE;
    }

    gsInfo << "\n[OK] every run behaved as expected.\n";
    return EXIT_SUCCESS;
}
