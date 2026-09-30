/** @file gsALMTestProblems.h

    @brief Shared closed-form 2-DOF test problems for the gsALMSolvers unit tests.

    Three fixtures, all pure algebra (no shell / KLShell / assembler), hence
    exactly reproducible run-to-run and safe with tight tolerances:

    == Fixture P (pitchfork) ==
    Potential  Pi(u,lambda) = 1/2 u1^2 + 1/2 u2^2 - 1/2 u1 u2^2 + 1/4 u2^4 - lambda u1.
    Residual   R = grad_u Pi = F_int(u) - lambda*Force, Force = (1,0)^T:
        R1 = u1 - 0.5*u2^2 - lambda
        R2 = u2 - u1*u2 + u2^3
    Symmetric tangent K = dR/du:
        K = [ 1      -u2              ]
            [ -u2    1 - u1 + 3*u2^2  ]
    Closed form:
      * fundamental branch  u2 = 0, u1 = lambda, K = diag(1, 1-lambda):
        stable for lambda<1, unstable for lambda>1;
      * pitchfork at lambda* = 1, u* = (1,0); critical mode V ~ (0,1)^T with
        V.Force = 0 EXACTLY  => BRANCH point;
      * bifurcated branch (supercritical, lambda>1):
        u1 = 2*lambda-1, u2 = +/- sqrt(2(lambda-1)), stable (det K = 2(lambda-1)>0).

    == Fixture F (fold) ==
    Same residual convention, a single limit point instead of a pitchfork:
        F_int(u) = ( 2*u1 - u1^2, u2 ),  Force = (1,0)^T
        R1 = 2*u1 - u1^2 - lambda
        R2 = u2
        K  = diag( 2 - 2*u1, 1 )
    Equilibria: u2 = 0, lambda = 2*u1 - u1^2 -- one parabola with a fold at
    u* = (1,0), lambda* = 1. Stable for u1<1, unstable for u1>1. The critical
    mode at the fold is V = (1,0)^T, so |V.Force|/|Force| = 1 >> tol => LIMIT
    point (contrast fixture P). The path crosses lambda = 0 a second time at
    u1 = 2, which is the M6 (phi = |U|/(|L| |f|)) lever.

    == Fixture F-n (padded fold) ==
    Fixture F with n-2 extra DECOUPLED unit DOFs:
        F_int(u) = ( 2*u0 - u0^2,  u1, u2, ..., u_{n-1} ),  Force = s*e0
        R0 = s*(2*u0 - u0^2 - lambda),   Ri = s*ui  (i >= 1)
        K  = s*diag( 2 - 2*u0, 1, 1, ..., 1 )
    The equilibrium manifold (the u0-parabola with ui = 0), the fold at
    (1,0,...,0) with lambda* = 1, the critical mode V = e0 and the tangent
    a^Q = K^-1 f = e0/(2-2*u0) are ALL IDENTICAL to fixture F for every n. The
    only thing n changes is m_numDof, hence gsALMRiks's phi = 1/n and its
    effective load scaling psi^2 = (1-phi)/phi = n-1 (the `m_convexWeight = 1./m_numDof;`
    assignment in gsALMRiks::predictor()).
    n is therefore a pure PSI^2 DIAL on an otherwise invariant problem -- the
    same kind of lever fixture S is for the load scale s. At n = 2 the fixture
    reduces to fixture F itself (psi^2 = 1), at n = 128 psi^2 = 127 and the
    constraint carries ~85% of its arc length in the lambda term even AT the
    fold, i.e. Riks is there very nearly load control.

    == Fixture S (scaled) ==
    NOT a separate problem: both fixtures above take a scale s. The residual is
    scaled to  R_s = s*R  and the force to  f_s = s*f, so that
        K_s = s*K,  equilibria (u,lambda) UNCHANGED,  null vector V UNCHANGED,
        delta_u_t = K_s^{-1} f_s = K^{-1} f  UNCHANGED,
        |V.f_s|/|f_s| = |V.f|/|f|            UNCHANGED.
    Every quantity a scale-invariant arc-length method may depend on is therefore
    invariant under s, which makes s the lever that exposes every scale-dependence
    bug (C1, M3, ...). s = 1 reproduces the historic fixtures BIT-EXACTLY
    (multiplication by 1.0 is exact in IEEE754 and the expression trees are
    unchanged).

    == Fixture A (asymmetric fold) ==
    The only fixture whose LEFT and RIGHT null vectors
    give OPPOSITE limit-vs-branch verdicts. A non-gradient system -- K is NOT
    symmetric, on purpose:
        R1 = s*( u1 - lambda )
        R2 = s*( -u1 + 2*u2 - u2*u2 )
        K  = s*[ [ 1,  0 ],
                 [ -1, 2 - 2*u2 ] ]                 (K12 = 0, K21 = -1: NON-symmetric)
        F_int(u) = R(u,0) = s*( u1, -u1 + 2*u2 - u2*u2 ),  Force = s*(1,0)^T.
    Equilibrium manifold: u1 = lambda, lambda = 2*u2 - u2^2 -- the same parabola as
    fixture F, now in u2. Fold at u2* = 1, u1* = 1, lambda* = 1; det K = s^2*(2-2*u2)
    changes sign there exactly as in fixture F. At the fold K* = [[1,0],[-1,0]]:
      * RIGHT null vector phi = (0,1)  =>  |phi.f|/|f| = 0 EXACTLY
        => a classification test built on the RIGHT null vector misclassifies
        this fold as a BRANCH point at every tolerance;
      * LEFT null vector psi = (1,1)/sqrt(2)  =>  |psi.f|/|f| = 1/sqrt(2) = 0.70710678...
        => the LEFT-null-vector test that gsALMBase implements classifies it
        correctly as a LIMIT point
        (Fredholm: the branch has dlambda/ds = 0 iff psi.Force = -psi.R_lambda != 0).
    A non-symmetric tangent needs a non-symmetric solver ("LU"); BifurcationMethod
    must be "Nothing" (-1) since neither Determinant (needs SimplicialLDLT) nor
    Eigenvalue (symmetric eigensolver) applies -- see gsALMTestProblems_test usage
    notes at the call site.

    == Fixture PF (subcritical pitchfork with a fold on the emanating branch) ==
    A gradient system (symmetric K, so the ordinary
    SimplicialLDLT/Determinant regime applies), obtained from fixture P by making
    the pitchfork SUBcritical and adding a u2^6 term that turns the emanating
    branch around:
        Pi = 1/2 u1^2 - lambda u1 + 1/2 u2^2 - 1/2 u1 u2^2 - 1/8 u2^4 + 1/6 u2^6
        R1 = s*( u1 - 0.5*u2^2 - lambda )
        R2 = s*( u2 - u1*u2 - 0.5*u2^3 + u2^5 )
        K  = s*[ [ 1,     -u2                        ],
                 [ -u2,   1 - u1 - 1.5*u2^2 + 5*u2^4  ] ],   Force = s*(1,0)^T.
    Fundamental branch u2=0, u1=lambda, K=diag(1,1-lambda): IDENTICAL to fixture P
    -- pitchfork at lambda*=1, u*=(1,0), critical mode (0,1), V.Force=0 => BRANCH.
    Emanating branch, with t = u2^2 > 0:
        lambda(t) = 1 - t + t^2,   u1(t) = lambda(t) + t/2 = 1 - t/2 + t^2,   u2 = +/- sqrt(t).
    SUBcritical (dlambda/dt = -1 < 0 at t=0). det K = 2t(2t-1) on that branch =>
    negatives = 1 for 0 < t < 1/2 (born unstable), negatives = 0 for t > 1/2 (the
    branch RE-STABILISES at a fold). Fold on the emanating branch at t = 1/2:
        u2* = +/- 1/sqrt(2) = +/-0.70710678118654752,  u1* = 1.0,  lambda* = 0.75.
    There K = [[1,-u2],[-u2,u2^2]], null vector V ~ (u2,1) = (0.7071,1),
    |V.f|/|f| = 0.57735... => classifies as a LIMIT point on the child curve, so
    the deferred stability-flip detection in gsALMExploration<T>::traceCurve()
    takes the markBifurcation path with no extended solve involved.

    == Fixture T (transcritical, state-dependent forcing) ==
    A gradient system with a state-dependent load (F_uLambda != 0), used to exercise
    the forcing-callback path of gsALMBase::computeBranchTangent (the Glamd term),
    which the fixtures above never touch (all their loads are dead loads, Force
    a constant vector):
        R      = ( lambda*u1 - (1+lambda)*u1^2,  u2 )
        K      = dR/du = diag( lambda - 2*(1+lambda)*u1,  1 )
        f      = -dR/dlambda = ( -(u1-u1^2), 0 )                (forcing callback)
    Trivial branch u=0 for all lambda; branch point at (u,lambda)=(0,0), K* =
    diag(0,1), null vector phi1 = e1. Emanating branch u1 = lambda/(1+lambda), u2=0,
    tangent (1,0,1)/sqrt(2) at the branch point.
        F_uLambda = d^2R/du1/dlambda = 1 - 2*u1 != 0 at u=0, and dK00/du1 =
        -2*(1+lambda) depends on lambda, so this fixture also exercises the second
        Jacobian evaluation K(U*+del*phi1) that computeBranchTangent takes.

    Captured-lambda contract: gsStructuralAnalysisOps<T>::Jacobian_t has no lambda
    argument, and computeBranchTangent assembles K_T through it alone -- it never
    calls the residual callback. AlmForcingProblem::Jacobian therefore reads a
    lambda captured in a shared_ptr<real_t> that the caller must set (*lambda = L)
    to the state's load factor before any direct Jacobian use. The captured value
    starts at quiet_NaN, so a Jacobian call that forgot to synchronise it returns
    a NaN K_T rather than a plausible but stale one; computeBranchTangent then
    fails its TrivialBranch comparison open and reports TrivialBranch with
    tau1 = [phi1;0] -- never Success with a stale lambda's direction.

    == Fixture F1 (d4w, D4 toy with an eliminable unknown) ==
    U = (x,y,w), L = mu:
        R = s*( mu*x - x^3 - b*x*y^2 + c*x*w,  mu*y - y^3 - b*y*x^2 + c*y*w,  w - mu - x^2 - y^2 )
        J = s*[ [ mu-3x^2-by^2+cw,  -2bxy,            cx ],
                [ -2bxy,            mu-3y^2-bx^2+cw,  cy ],
                [ -2x,              -2y,              1  ] ]
        F_mu = s*(x, y, -1),  forcing = s*(-x, -y, 1).
    Trivial branch (0,0,mu; mu): J = diag((1+c)mu, (1+c)mu, 1)*s, branch point at mu = 0 with
    J = s*diag(0,0,1), critical directions e1, e2. Eliminating w = mu + x^2 + y^2 gives
    R1/s = x*[(1+c)mu + (c-1)x^2 + (c-b)y^2], and its mirror with x <-> y:
      * axis branch (y = 0):        (1+c)mu = (1-c)x^2;
      * diagonal branches (y = +-x): (1+c)mu = (1+b-2c)x^2.
    Admissible for 1+c != 0, 1-c != 0, 1+b-2c != 0 and b != 1 (b = 1 makes the cubic
    O(2)-equivariant); b = 3, c = 0.5 give 1.5, 0.5, 3. On both branches w = mu + x^2 + y^2.

    == Fixture F2 (d3w, D3 normal form) ==
    zdot = mu*z + zbar^2 plus w, z = x+iy, U = (x,y,w), L = mu:
        R = ( mu*x + x^2 - y^2 + c*x*w,  mu*y - 2*x*y + c*y*w,  w - mu - x^2 - y^2 )
    the Re/Im parts of mu*z + zbar^2 + c*z*w, plus the w row -- equivariant under
    z -> e^{2 pi i/3} z and z -> zbar, with w invariant.
        J = [ [ mu+2x+cw,  -2y,        cx ],
              [ -2y,       mu-2x+cw,   cy ],
              [ -2x,       -2y,        1  ] ]
        F_mu = (x,y,-1), forcing = (-x,-y,1).
    Branch point (0,0,0;0), J = diag(0,0,1), exactly as fixture F1 -- but here the quadratic
    terms of R do NOT vanish (D^3 R === 0 since R is exactly quadratic in U, so the second
    U-derivative of R is point-independent). Three transcritical lines: with omega = e^{2 pi i/3}
    (a primitive cube root of unity, omega^3 = 1) and z = t*omega^k (k=0,1,2, t real), the complex
    nullcline mu*z + zbar^2 + c*z*w = 0 becomes mu*t*omega^k + t^2*omega^{-2k} + c*t*w*omega^k = 0;
    dividing through by omega^k and using omega^{-3k} = (omega^3)^{-k} = 1 leaves
    t*(mu + t + c*w) = 0, independent of k. For t != 0 this gives (1+c)*mu = -t - c*t^2 and
    w = mu + t^2.

    == Fixture F2s (d3w, mu-coupling scaled) ==
    Fixture F2 with the mu-coupling scaled by sMu, used to drive kappa = -a^(2,2)/b^(2) arbitrarily
    large at a fixed, well-conditioned degree-2 block:
        R = (sMu*mu*x + x^2 - y^2 + c*x*w,  sMu*mu*y - 2*x*y + c*y*w,  w - mu - x^2 - y^2)
        J = [ [ sMu*mu+2x+cw, -2y,          cx ],
              [ -2y,          sMu*mu-2x+cw, cy ],
              [ -2x,          -2y,          1  ] ]
        F_mu = (sMu*x, sMu*y, -1),  forcing = (-sMu*x, -sMu*y, 1).
    sMu = 1 reproduces fixture F2 exactly (same expression trees, same coefficient order). Branch
    point (0,0,0;0), J = diag(0,0,1) for EVERY sMu (the mu-coupling vanishes with U = 0), the same
    critical directions e1,e2 as F2. The degree-2 F_psipsi block only ever contracts kernel-plane
    directions (zero w-component), and d3wFpsipsiClosed's c-terms vanish there, so the degree-2
    block (a2, hence p2 and the relation residuals) is EXACTLY the F2 closed form, independent of
    BOTH c and sMu: only F_psi,mu -- hence t1, t2, kappa -- depends on sMu.
    At U = 0, F_psi,mu a = sMu*(a1,a2,0) (the mu-derivative of J is sMu*diag(1,1,0)), so
    t_a = F_psipsi[phi_a,v0] + sMu*phi_a = (c+sMu)*phi_a (F_psipsi[phi_a,e3] = c*phi_a, the same
    identity fixture F2 uses with sMu = 1). Hence b1 = b2 = c+sMu: as sMu -> 0 at a fixed a2, kappa
    = -a2^(2,2)/b2 blows up like sMu^-1 while the degree-2 block itself stays exactly the F2 one --
    the "huge but finite kappa" scenario the degree-3 z/q finiteness guard drops rather than fails.
    F_psipsi[v0,v0] = 0, F_psi,mu(v0)
    = sMu*diag(1,1,0)*e3 = 0 and F_mu,mu = 0 identically (the forcing does not depend on L), for
    EVERY c and sMu, so t0 = 0 exactly: kappa^2*t0 is an exact inf*0 = NaN once kappa^2 overflows
    (kappa itself, at sMu = 1e-200, is a finite but huge ~1e200), which is what makes the degree-3
    z/q finiteness gate trigger rather than an ordinary large-but-finite result.

    == Fixture F2e (d3w cubic, non-radial degree-3 term) ==
    Fixture F2 with the quadratic amplitude scaled by g and a Z3-breaking cubic e*x^3 added to R[0]:
        R = ( mu*x + g*(x^2-y^2) + c*x*w + e*x^3,   mu*y - 2*g*x*y + c*y*w,   w - mu - x^2 - y^2 )
        J = [ [ mu+2*g*x+c*w+3*e*x^2,  -2*g*y,             c*x ],
              [ -2*g*y,                 mu-2*g*x+c*w,       c*y ],
              [ -2*x,                   -2*y,               1  ] ]
        F_mu = (x,y,-1),  forcing = (-x,-y,1) (independent of L), same as fixture F2.
    (e,g) = (0,1) gives fixture F2's VALUES, not its expression trees.

    Used because fixture F2's own p3 (hence muStar) is round-off, not a genuine cubic amplitude, and
    no Z3-equivariant fix exists: at U* = 0 (tangent (0,0,1)) F2 has F_psi = diag(0,0,1), v^(0) = e3,
    B = sigma*I (sigma = 1+c), and the degree-2 back-solves give v^(2)_0 = v^(2)_2 = e3, v^(2)_1 = 0 --
    the e3 parts of -z^(2) (the w-row -x^2-y^2). F_psipsi[q,e3] = c*(in-plane part of q) for every q
    and F_psipsi[e3,e3] = F_psi,mu e3 = 0, so y3FF = (c*phi2,c*phi1,c*phi2,c*phi1); R is exactly
    quadratic in U so D^3R === 0 and y3D3 = 0. Hence A3(u) = c*|u|^2*u, u = alpha1*phi1+alpha2*phi2:
    RADIAL, so det[B*e(theta),A3(e(theta))] === 0 identically and p3 is pure round-off. The only cubic
    invariant under F2's z -> omega*z symmetry is a multiple of |z|^2*z, ALSO radial with B = sigma*I,
    so adding one would not fix this -- only a non-radial cubic does. e*x^3 in R[0] is that term: it
    keeps the reflection y -> -y equivariance of R (R[0] and R[2] stay even in y, R[1] stays odd in
    y, exactly as on fixture F2) but breaks Z3.
    The closed forms for p2, p3, muStar and a3 on this fixture are pinned in
    gsALMBranching_test.cpp, d3w_cubic_diagnose_mustar_closed_form.

    == Fixture F3 (two-cylinder, the thesis multiplicity-1 point) ==
        R = (x^2 + L^2 - 1,  y^2 + L^2 - 1),  J = diag(2x,2y),  F_mu = (2L,2L).
    At (0,0;1): J = 0 (explicit zero diagonal, kept structural through toSparseDense) and
    F_mu = (2,2) not in R(J) = {0} -- the psi-kernel is 2-D but the multiplicity is 1
    (Wouters (2019) Def. 7.2, p. 205): DoubleKernelMultiplicityOne.

    == Fixture F4 (affine control problem) ==
        R = K0*U + L*Fmu,  J = K0 (constant),  F_mu = Fmu,  forcing = -Fmu.
    The trivial solution is U = 0 at every L; at any branch point U = L*v^(0) + kernel. Used
    directly for the classification table and as the building block of fixture F5.

    == Fixture F5 (non-normal 2-D kernel, left kernel != right kernel) ==
    linearBranchProblem(K0,Fmu), n = 4, block form K0 = [[0,B],[0,C]] with
    B = [[1,1],[-1,2]], C = diag(1,4):
        K0 = [ 0 0  1 1 ]      Fmu = K0.e3 = (1,-1,1,0)
             [ 0 0 -1 2 ]
             [ 0 0  1 0 ]
             [ 0 0  0 4 ]
      * RIGHT kernel = span(e1,e2): the first two columns of K0 are zero.
      * LEFT kernel: y^T K0 = 0 iff y2 = -C^{-T} B^T y1 (partitioning y = (y1,y2)): gives
        y^(1) = (1,0,-1,-1/4) and y^(2) = (0,1,1,-1/2), a DIFFERENT span from the right kernel.
      * K0 is block upper triangular with an invertible C, so its eigenvalues are 0,0,1,4 and the
        zero eigenvalue is SEMISIMPLE (N intersect R(K0) = {0}): block inverse iteration converges
        onto the kernel rather than a generalised eigenspace.
      * Non-normality witness: the eigenvector for eigenvalue 1 is u3 = (1,-1,1,0) (K0 u3 = u3),
        which is NOT orthogonal to the kernel -- so a converged non-kernel Ritz direction has a
        component g = Phi^T K0 W != 0 back into the right-kernel plane.
      * normK = max(||K0||_1,||K0||_inf) = max(7,4) = 7.
      * F_mu is EXACTLY in R(K0) (K0*v^(0) = -Fmu solves for v^(0) = (0,0,-1,0), right-kernel
        orthogonal), yet Phi^T F_mu = (1,-1) != 0 for the RIGHT-kernel basis Phi = [e1,e2]: a
        range test built on the right kernel instead of the left one sees a residual of 1/sqrt(3)
        and misclassifies the point (this is why the range test in gsALMBranching uses the LEFT
        kernel).
      * |det(Phi_left^T Phi_right)| = 1/sqrt(det(Y^T Y)) = 1/sqrt(3.875) ~= 0.508 with
        Y^T Y = [[2.0625,-0.875],[-0.875,2.25]]: the correct bordered matrix is non-singular, and
        so is the one built with the right kernel in the multiplier column instead of the left --
        the latter is solvable but returns a WRONG v^(0), not a factorisation failure, so a solver
        that swaps the two kernels cannot be caught by a "did it fail to solve" check alone.

    == Fixture F6 (exponential ridge, non-polynomial Jacobian) ==
    U in R^3, L = the load factor:
        R = e^eta * w + U - L*f0,   eta = p.U + alpha*L,
        p = (0.5,-0.25,1),  w = (1,2,-1),  alpha = 0.8,  f0 = (1,0,0).
        J = e^eta * w * p^T + I,   F_mu = alpha*e^eta*w - f0,   forcing = f0 - alpha*e^eta*w.
    Exact higher derivatives, with q_a = p.a:
        D^2R[a,b] = e^eta * q_a * q_b * w,   D^3R[a,b,d] = e^eta * q_a * q_b * q_d * w,
        F_psi,mu a = alpha*e^eta*q_a*w,      F_mu,mu = alpha^2*e^eta*w.
    Every central difference of an exponential reduces to a sinh, so the FD kit's OWN formulas
    (not just their h -> 0 limit) are known in closed form as functions of the step:
        Fpsipsi(a,b), h = eps/||a||:      e^eta * q_b * w * sinh(h*q_a)/h
        FpsiMu(a), step eps:              e^eta * q_a * w * sinh(alpha*eps)/eps
        Fmumu, step eps:                  alpha*e^eta*w * sinh(alpha*eps)/eps
        D3F(a,b,d), h = eps3/max(||a||,||b||):
            e^eta * q_d * w * sinh(h*q_a)*sinh(h*q_b)/h^2
    (from e^{x+y}-e^{x-y}-e^{-x+y}+e^{-x-y} = 4*sinh(x)*sinh(y); the constant "+I" part of J
    cancels exactly in every one of these differences). sinh(z)/z = 1 + z^2/6 + O(z^4), so each
    formula's relative error against the exact derivative above is z^2/6 with z the argument of
    its sinh (or the sum of the two z^2/6 terms for D3F) -- O(eps^2), never zero.

    == Fixture F7 (round-off F_mu, the CH defect reproduction) ==
    U = (x,y,z1,z2), L = mu: the D4 pair (x,y) of fixture F1's axis/diagonal algebra, WITHOUT its w
    coupling, padded with two decoupled regular unknowns z1,z2 so that p = min(MaxKernelDim+1,n) =
    3 < n = 4, exactly as at the CH points (n = 255):
        R = ( mu*x - x^3 - b*x*y^2,  mu*y - y^3 - b*y*x^2,  2*z1,  3*z2 )
        J = [ [ mu-3x^2-by^2, -2bxy,        0, 0 ],
              [ -2bxy,        mu-3y^2-bx^2, 0, 0 ],
              [ 0,            0,            2, 0 ],
              [ 0,            0,            0, 3 ] ],   built through toSparseDense, honouring L.
    The exact F_mu = dR/dmu = (x,y,0,0), which is IDENTICALLY ZERO, structurally, on the trivial
    branch U = 0: at (0,0,0,0;mu), J = diag(0,0,2,3), critical directions e1,e2.
        Forcing(U,L) = -(x,y,0,0) - noise*eta_hat,   eta_hat = (0.1,-0.2,0.7,-0.5)  (roundoffFmuNoise()),
    so the COMPUTED F_mu = -Forcing = (x,y,0,0) + noise*eta_hat is exactly noise*eta_hat at U = 0: a
    round-off-sized force, the kind the Tangent rule classifies correctly where a ratio-only rule
    reads noise divided by noise (see below). Residual is the EXACT R, without
    the noise term, so J and Residual agree by finite difference to the fixture-self-consistency
    tolerance, while Forcing and -dR/dL agree only to O(noise) ~ 1e-17 -- that deliberate
    round-off-sized inconsistency between the two closed forms IS the round-off F_mu under test.

    At (U,L) = (0,0,0,0;0): J = diag(0,0,2,3), normK = 3, right kernel Phi = span(e1,e2) (d = 2,
    p = 3 < n = 4). eta_hat splits as eta_hat = P*eta_hat + (I-P)*eta_hat with P = Phi*Phi^T the
    kernel projector: P*eta_hat = (0.1,-0.2,0,0), so ||P*eta_hat||^2 = 0.05 and ||eta_hat||^2 = 0.79.
    The ratio test of Wouters (2019) Alg. 7.2, applied to the round-off F_mu = noise*eta_hat, sees
        rangeResidual = max_j|<phi_j,eta_hat>|/||eta_hat||
                       in [ ||P*eta_hat||/(sqrt(2)*||eta_hat||), ||P*eta_hat||/||eta_hat|| ]
                       = [ sqrt(0.05/2/0.79), sqrt(0.05/0.79) ] ~= [0.1779, 0.2516],
    INDEPENDENT of noise (the CH early check measured 0.06-0.23 on the same kind of point): this is
    exactly why the ratio-alone rule misclassifies a structurally-zero F_mu as out of range. The
    curve argument decides it correctly instead, from the trivial-branch tangent (Udot=0,Ldot=1):
    F_mu = -F_psi(Udot/Ldot) = 0 in R(F_psi) EXACTLY, whatever noise's magnitude.

    The axis arm of R1 = x*(mu - x^2 - b*y^2) (fixture F1's axis-branch algebra, unaffected by
    dropping the w coupling) is mu = x^2, HORIZONTAL (Ldot = 0) at the branch point x = 0, tangent
    ((1,0,0,0),0). Along it the tangent is inconclusive, and ||F_mu|| = noise*sqrt(0.79) lies below
    the noise floor ZeroForceTol*normK*max(||U||,1) = 1e-12*3*1 = 3e-12 for noise small enough
    (noise = 1e-17 or 1e-13): the NoiseFloor rule then decides "in range" correctly, without ever
    forming the noise/noise ratio above.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst
**/

#pragma once

#include <functional>
#include <memory>
#include <limits>

#include <gsCore/gsLinearAlgebra.h>
#include <gsStructuralAnalysis/src/gsStructuralAnalysisTools/gsStructuralAnalysisTypes.h>

// ---------------------------------------------------------------------------
// Marker for a test that pins a defect which is KNOWN-UNFIXED today.
//
// The assertions below the marker are still COMPILED (so they cannot bit-rot)
// but are not EXECUTED, which keeps the committed suite green. Every use is
// accompanied by a
//      // DISABLED(task NN, <finding>): <one-line reason>
// comment above the TEST, so
//      grep -rn "DISABLED(task" optional/gsStructuralAnalysis/unittests
// lists everything that is waiting on a fix, with the task that will enable it.
//
// Build with -DGSALM_RUN_DISABLED_TESTS to run them all and see which fixes have
// landed.
// ---------------------------------------------------------------------------
#ifdef GSALM_RUN_DISABLED_TESTS
#  define GSALM_DISABLED(task, finding, reason) ((void)0)
#else
#  define GSALM_DISABLED(task, finding, reason)                                 \
    do {                                                                        \
        gsInfo << "  [DISABLED(" << task << ", " << finding << ")] "             \
               << reason                                                        \
               << " -- assertions below are compiled, not executed.\n";         \
        return;                                                                 \
    } while (false)
#endif

namespace gsALMTest
{

using namespace gismo;

typedef gsStructuralAnalysisOps<real_t>::Jacobian_t   ALMJacobian_t;
typedef gsStructuralAnalysisOps<real_t>::ALResidual_t ALMResidual_t;
typedef gsStructuralAnalysisOps<real_t>::ALForce_t    ALMForce_t;

// ---------------------------------------------------------------------------
// Dense 2x2 -> sparse, in the exact order the historic fixtures used.
// ---------------------------------------------------------------------------
inline void toSparse2(const gsMatrix<real_t> & K, gsSparseMatrix<real_t> & m)
{
    m.resize(2,2);
    m.setZero();
    m.coeffRef(0,0) = K(0,0);
    m.coeffRef(0,1) = K(0,1);
    m.coeffRef(1,0) = K(1,0);
    m.coeffRef(1,1) = K(1,1);
    m.makeCompressed();
}

// ---------------------------------------------------------------------------
// Dense -> sparse with the FULL pattern, and the branch-fixture bundle. See the file header for
// the six fixtures built on top of these.
// ---------------------------------------------------------------------------

/// Dense r x c -> sparse with the FULL pattern: every entry is inserted, zeros included, column by
/// column. Structural zeros would change what a sparse factorisation sees; explicit zeros keep the
/// pattern shift-safe (gsALMBranching's shift ladder adds sigma*I on top of whatever pattern K
/// already has -- a missing diagonal structural zero would silently change that pattern, which
/// matters for fixture F3's exactly-zero Jacobian).
inline void toSparseDense(const gsMatrix<real_t> & K, gsSparseMatrix<real_t> & m)
{
    const index_t rows = K.rows(), cols = K.cols();
    m.resize(rows, cols);
    m.reserve(gsVector<index_t>::Constant(cols, rows));
    for (index_t j = 0; j != cols; ++j)
        for (index_t i = 0; i != rows; ++i)
            m.insert(i,j) = K(i,j);
    m.makeCompressed();
}

/// Jacobian callback that receives the load factor: same signature as
/// gsALMBranching<real_t>::BranchJacobian_t.
typedef std::function<bool(const gsVector<real_t> &, const real_t, gsSparseMatrix<real_t> &)> ALMBranchJacobian_t;

/// A branch-point fixture: a lambda-aware Jacobian, a forcing callback (always honouring lambda,
/// regardless of the Jacobian's own honourL switch -- see the six factories below), and a residual
/// oracle used only to cross-check the Jacobian/forcing pair by finite difference (never as the
/// source of a reference value).
struct AlmBranchProblem
{
    index_t             n;          ///< number of unknowns
    ALMBranchJacobian_t Jacobian;   ///< K = dR/dU at (U,L); evaluates at L = 0 when built with honourL = false
    ALMForce_t          Forcing;    ///< f = -dR/dL (always honours L)
    std::function<gsVector<real_t>(const gsVector<real_t> &, real_t)> Residual;  ///< R(U,L); oracle only
};

// ---------------------------------------------------------------------------
// Fixture F1 (d4w): D4 toy with an eliminable unknown. See the file header.
// ---------------------------------------------------------------------------
inline gsMatrix<real_t> d4wJacobianDense(const gsVector<real_t> & U, real_t mu, real_t b, real_t c, real_t s)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsMatrix<real_t> K(3,3);
    K(0,0) = s*(mu - 3.0*x*x - b*y*y + c*w);   K(0,1) = s*(-2.0*b*x*y);                  K(0,2) = s*(c*x);
    K(1,0) = s*(-2.0*b*x*y);                   K(1,1) = s*(mu - 3.0*y*y - b*x*x + c*w);  K(1,2) = s*(c*y);
    K(2,0) = s*(-2.0*x);                       K(2,1) = s*(-2.0*y);                      K(2,2) = s*(1.0);
    return K;
}

/// R = s*(mu*x - x^3 - b*x*y^2 + c*x*w,  mu*y - y^3 - b*y*x^2 + c*y*w,  w - mu - x^2 - y^2).
inline gsVector<real_t> d4wResidual(const gsVector<real_t> & U, real_t L, real_t b, real_t c, real_t s)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsVector<real_t> R(3);
    R[0] = s*(L*x - x*x*x - b*x*y*y + c*x*w);
    R[1] = s*(L*y - y*y*y - b*y*x*x + c*y*w);
    R[2] = s*(w - L - x*x - y*y);
    return R;
}

/// Axis-branch oracle (y = 0): eliminating w = mu + x^2 gives R1/s = x*[(1+c)mu + (c-1)x^2], so
/// (1+c)*mu = (1-c)*x^2.
inline real_t d4wAxisMu(real_t x, real_t c) { return (1.0-c)*x*x/(1.0+c); }
/// Diagonal-branch oracle (y = +-x): R1/s = x*[(1+c)mu + (c-b)x^2] at y^2 = x^2, so
/// (1+c)*mu = (1+b-2c)*x^2.
inline real_t d4wDiagonalMu(real_t x, real_t b, real_t c) { return (1.0+b-2.0*c)*x*x/(1.0+c); }

/// F1: D4+w toy with an eliminable unknown w, n = 3, U = (x,y,w), L = mu. With honourL == false,
/// only the JACOBIAN is assembled at mu = 0 -- Forcing and Residual always use the real L.
inline AlmBranchProblem d4wBranchProblem(real_t b = 3.0, real_t c = 0.5, real_t s = 1.0, bool honourL = true)
{
    AlmBranchProblem p;
    p.n = 3;
    p.Jacobian = [b,c,s,honourL](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
    {
        toSparseDense(d4wJacobianDense(U, honourL ? L : 0.0, b, c, s), K);
        return true;
    };
    p.Forcing = [s](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
    {
        GISMO_UNUSED(L);
        result.resize(3);
        result << -s*U[0], -s*U[1], s*1.0;
        return true;
    };
    p.Residual = [b,c,s](const gsVector<real_t> & U, real_t L) { return d4wResidual(U,L,b,c,s); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture F2 (d3w): D3 normal form. See the file header.
// ---------------------------------------------------------------------------
inline gsMatrix<real_t> d3wJacobianDense(const gsVector<real_t> & U, real_t mu, real_t c)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsMatrix<real_t> K(3,3);
    K(0,0) = mu + 2.0*x + c*w;   K(0,1) = -2.0*y;            K(0,2) = c*x;
    K(1,0) = -2.0*y;             K(1,1) = mu - 2.0*x + c*w;  K(1,2) = c*y;
    K(2,0) = -2.0*x;             K(2,1) = -2.0*y;            K(2,2) = 1.0;
    return K;
}

/// R = (mu*x + x^2 - y^2 + c*x*w,  mu*y - 2*x*y + c*y*w,  w - mu - x^2 - y^2).
inline gsVector<real_t> d3wResidual(const gsVector<real_t> & U, real_t L, real_t c)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsVector<real_t> R(3);
    R[0] = L*x + x*x - y*y + c*x*w;
    R[1] = L*y - 2.0*x*y + c*y*w;
    R[2] = w - L - x*x - y*y;
    return R;
}

/// Transcritical-line oracle: along z = t*e^{2 pi i k/3} the z-equation reduces (the phase
/// cancels) to (1+c)*mu = -t - c*t^2, independent of k.
inline real_t d3wLineMu(real_t t, real_t c) { return -(t + c*t*t)/(1.0+c); }

/// F2: D3 normal form zdot = mu*z + zbar^2, plus w, n = 3. With honourL == false, only the
/// JACOBIAN is assembled at mu = 0.
inline AlmBranchProblem d3wBranchProblem(real_t c = 0.5, bool honourL = true)
{
    AlmBranchProblem p;
    p.n = 3;
    p.Jacobian = [c,honourL](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
    {
        toSparseDense(d3wJacobianDense(U, honourL ? L : 0.0, c), K);
        return true;
    };
    p.Forcing = [](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
    {
        GISMO_UNUSED(L);
        result.resize(3);
        result << -U[0], -U[1], 1.0;
        return true;
    };
    p.Residual = [c](const gsVector<real_t> & U, real_t L) { return d3wResidual(U,L,c); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture F2s (d3w, mu-coupling scaled): fixture F2 with F_mu scaled by sMu. See the file header.
// ---------------------------------------------------------------------------
inline gsMatrix<real_t> d3wScaledMuJacobianDense(const gsVector<real_t> & U, real_t mu, real_t sMu, real_t c)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsMatrix<real_t> K(3,3);
    K(0,0) = sMu*mu + 2.0*x + c*w;   K(0,1) = -2.0*y;                  K(0,2) = c*x;
    K(1,0) = -2.0*y;                 K(1,1) = sMu*mu - 2.0*x + c*w;    K(1,2) = c*y;
    K(2,0) = -2.0*x;                 K(2,1) = -2.0*y;                  K(2,2) = 1.0;
    return K;
}

/// R = (sMu*mu*x + x^2 - y^2 + c*x*w,  sMu*mu*y - 2*x*y + c*y*w,  w - mu - x^2 - y^2).
inline gsVector<real_t> d3wScaledMuResidual(const gsVector<real_t> & U, real_t L, real_t sMu, real_t c)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsVector<real_t> R(3);
    R[0] = sMu*L*x + x*x - y*y + c*x*w;
    R[1] = sMu*L*y - 2.0*x*y + c*y*w;
    R[2] = w - L - x*x - y*y;
    return R;
}

/// F2s: fixture F2 with the mu-coupling scaled by sMu, n = 3. sMu = 1 reproduces
/// d3wBranchProblem(c) exactly. With honourL == false, only the JACOBIAN is assembled at mu = 0.
inline AlmBranchProblem d3wScaledMuBranchProblem(real_t sMu, real_t c = 0.5, bool honourL = true)
{
    AlmBranchProblem p;
    p.n = 3;
    p.Jacobian = [sMu,c,honourL](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
    {
        toSparseDense(d3wScaledMuJacobianDense(U, honourL ? L : 0.0, sMu, c), K);
        return true;
    };
    p.Forcing = [sMu](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
    {
        GISMO_UNUSED(L);
        result.resize(3);
        result << -sMu*U[0], -sMu*U[1], 1.0;
        return true;
    };
    p.Residual = [sMu,c](const gsVector<real_t> & U, real_t L) { return d3wScaledMuResidual(U,L,sMu,c); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture F2e (d3w cubic): fixture F2 with the quadratic amplitude scaled by g and a Z3-breaking
// cubic e*x^3 added to R[0]. See the file header.
// ---------------------------------------------------------------------------
inline gsMatrix<real_t> d3wCubicJacobianDense(const gsVector<real_t> & U, real_t mu, real_t e, real_t g, real_t c)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsMatrix<real_t> K(3,3);
    K(0,0) = mu + 2.0*g*x + c*w + 3.0*e*x*x;   K(0,1) = -2.0*g*y;              K(0,2) = c*x;
    K(1,0) = -2.0*g*y;                         K(1,1) = mu - 2.0*g*x + c*w;    K(1,2) = c*y;
    K(2,0) = -2.0*x;                           K(2,1) = -2.0*y;               K(2,2) = 1.0;
    return K;
}

/// R = (mu*x + g*(x^2-y^2) + c*x*w + e*x^3,  mu*y - 2*g*x*y + c*y*w,  w - mu - x^2 - y^2).
inline gsVector<real_t> d3wCubicResidual(const gsVector<real_t> & U, real_t L, real_t e, real_t g, real_t c)
{
    const real_t x = U[0], y = U[1], w = U[2];
    gsVector<real_t> R(3);
    R[0] = L*x + g*(x*x - y*y) + c*x*w + e*x*x*x;
    R[1] = L*y - 2.0*g*x*y + c*y*w;
    R[2] = w - L - x*x - y*y;
    return R;
}

/// F2e: fixture F2 with the quadratic amplitude g and a Z3-breaking cubic e*x^3, n = 3. (e,g) =
/// (0,1) reproduces d3wBranchProblem(c)'s VALUES (not its expression trees). With honourL == false,
/// only the JACOBIAN is assembled at mu = 0.
inline AlmBranchProblem d3wCubicBranchProblem(real_t e, real_t g, real_t c = 0.5, bool honourL = true)
{
    AlmBranchProblem p;
    p.n = 3;
    p.Jacobian = [e,g,c,honourL](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
    {
        toSparseDense(d3wCubicJacobianDense(U, honourL ? L : 0.0, e, g, c), K);
        return true;
    };
    p.Forcing = [](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
    {
        GISMO_UNUSED(L);
        result.resize(3);
        result << -U[0], -U[1], 1.0;
        return true;
    };
    p.Residual = [e,g,c](const gsVector<real_t> & U, real_t L) { return d3wCubicResidual(U,L,e,g,c); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture F3: two-cylinder thesis point. See the file header.
// ---------------------------------------------------------------------------
inline gsMatrix<real_t> twoCylinderJacobianDense(const gsVector<real_t> & U)
{
    gsMatrix<real_t> K(2,2);
    K.setZero();
    K(0,0) = 2.0*U[0];
    K(1,1) = 2.0*U[1];
    return K;
}

/// R = (x^2 + L^2 - 1,  y^2 + L^2 - 1).
inline gsVector<real_t> twoCylinderResidual(const gsVector<real_t> & U, real_t L)
{
    gsVector<real_t> R(2);
    R[0] = U[0]*U[0] + L*L - 1.0;
    R[1] = U[1]*U[1] + L*L - 1.0;
    return R;
}

/// F3: n = 2, the thesis two-cylinder point. At (0,0;1) K = 0 exactly (explicit zero diagonal via
/// toSparseDense) while F_mu = (2,2) != 0: F_psi has a 2-D kernel but F_mu not in its range, so
/// the multiplicity is 1 (Wouters (2019) Def. 7.2, p. 205) -- DoubleKernelMultiplicityOne.
inline AlmBranchProblem twoCylinderBranchProblem()
{
    AlmBranchProblem p;
    p.n = 2;
    p.Jacobian = [](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
    {
        GISMO_UNUSED(L);
        toSparseDense(twoCylinderJacobianDense(U), K);
        return true;
    };
    p.Forcing = [](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
    {
        GISMO_UNUSED(U);
        result.resize(2);
        result << -2.0*L, -2.0*L;
        return true;
    };
    p.Residual = [](const gsVector<real_t> & U, real_t L) { return twoCylinderResidual(U,L); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture F4: affine problem R = K0*U + L*Fmu. See the file header.
// ---------------------------------------------------------------------------
/// F4: J = K0 (constant), F_mu = Fmu, forcing = -Fmu. The trivial solution is U = 0 at every L.
inline AlmBranchProblem linearBranchProblem(const gsMatrix<real_t> & K0, const gsVector<real_t> & Fmu)
{
    AlmBranchProblem p;
    p.n = K0.rows();
    p.Jacobian = [K0](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
    {
        GISMO_UNUSED(U); GISMO_UNUSED(L);
        toSparseDense(K0, K);
        return true;
    };
    p.Forcing = [Fmu](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
    {
        GISMO_UNUSED(U); GISMO_UNUSED(L);
        result = -Fmu;
        return true;
    };
    p.Residual = [K0,Fmu](const gsVector<real_t> & U, real_t L) { return gsVector<real_t>(K0*U + L*Fmu); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture F5: non-normal 2-D kernel, left kernel != right kernel. See the file header for the
// full derivation (right/left kernel bases, eigenvalues, non-normality witness, normK, v^(0)).
// ---------------------------------------------------------------------------
inline gsMatrix<real_t> nonNormalK0()
{
    gsMatrix<real_t> K0(4,4);
    K0.setZero();
    K0(0,2) = 1.0;  K0(0,3) = 1.0;
    K0(1,2) = -1.0; K0(1,3) = 2.0;
    K0(2,2) = 1.0;  K0(2,3) = 0.0;
    K0(3,2) = 0.0;  K0(3,3) = 4.0;
    return K0;
}

/// F_mu = K0*e3 (0-based column 2) = (1,-1,1,0): the same column whose LEFT-kernel projection
/// disagrees with its RIGHT-kernel projection -- see the file header.
inline gsVector<real_t> nonNormalFmu() { return nonNormalK0().col(2); }

/// F5: linearBranchProblem(K0,Fmu) with the non-normal 4x4 block K0 above.
inline AlmBranchProblem nonNormalBranchProblem() { return linearBranchProblem(nonNormalK0(), nonNormalFmu()); }

// ---------------------------------------------------------------------------
// Fixture F6: exponential ridge, non-polynomial Jacobian. See the file header.
// ---------------------------------------------------------------------------
inline const gsVector<real_t> & expRidgeP()
{
    static const gsVector<real_t> p = (gsVector<real_t>(3) << 0.5, -0.25, 1.0).finished();
    return p;
}
inline const gsVector<real_t> & expRidgeW()
{
    static const gsVector<real_t> w = (gsVector<real_t>(3) << 1.0, 2.0, -1.0).finished();
    return w;
}
/// Load-factor coupling in eta = p.U + alpha*L. See the file header.
static const real_t expRidgeAlpha = 0.8;

/// eta = p.U + alpha*L (or p.U alone when honourL == false, the Jacobian-only convention shared
/// by every honourL fixture in this file).
inline real_t expRidgeEta(const gsVector<real_t> & U, real_t L, bool honourL)
{
    return expRidgeP().dot(U) + (honourL ? expRidgeAlpha*L : 0.0);
}

/// J = e^eta * w * p^T + I.
inline gsMatrix<real_t> expRidgeJacobianDense(const gsVector<real_t> & U, real_t L, bool honourL)
{
    const real_t e = math::exp(expRidgeEta(U,L,honourL));
    gsMatrix<real_t> K = e * expRidgeW() * expRidgeP().transpose();
    K += gsMatrix<real_t>::Identity(3,3);
    return K;
}

/// R = e^eta*w + U - L*f0, eta = p.U + alpha*L (ALWAYS honouring L: the residual and forcing are
/// closed forms of the true problem, independent of the Jacobian's own honourL switch).
inline gsVector<real_t> expRidgeResidual(const gsVector<real_t> & U, real_t L)
{
    const real_t e = math::exp(expRidgeEta(U,L,true));
    gsVector<real_t> f0(3); f0 << 1.0, 0.0, 0.0;
    return e*expRidgeW() + U - L*f0;
}

/// F6: an exponential ridge with non-polynomial J, n = 3. F_mu = alpha*e^eta*w - f0, forcing =
/// f0 - alpha*e^eta*w. With honourL == false, only the JACOBIAN uses eta = p.U.
inline AlmBranchProblem expRidgeBranchProblem(bool honourL = true)
{
    AlmBranchProblem p;
    p.n = 3;
    p.Jacobian = [honourL](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
    {
        toSparseDense(expRidgeJacobianDense(U,L,honourL), K);
        return true;
    };
    p.Forcing = [](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
    {
        const real_t e = math::exp(expRidgeEta(U,L,true));
        gsVector<real_t> f0(3); f0 << 1.0, 0.0, 0.0;
        result = f0 - expRidgeAlpha*e*expRidgeW();
        return true;
    };
    p.Residual = [](const gsVector<real_t> & U, real_t L) { return expRidgeResidual(U,L); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture F7 (round-off F_mu, the CH defect reproduction). See the file header.
// ---------------------------------------------------------------------------
inline gsMatrix<real_t> roundoffFmuJacobianDense(const gsVector<real_t> & U, real_t mu, real_t b)
{
    const real_t x = U[0], y = U[1];
    gsMatrix<real_t> K = gsMatrix<real_t>::Zero(4,4);
    K(0,0) = mu - 3.0*x*x - b*y*y;   K(0,1) = -2.0*b*x*y;
    K(1,0) = -2.0*b*x*y;             K(1,1) = mu - 3.0*y*y - b*x*x;
    K(2,2) = 2.0;
    K(3,3) = 3.0;
    return K;
}

/// R = (mu*x - x^3 - b*x*y^2,  mu*y - y^3 - b*y*x^2,  2*z1,  3*z2), the exact residual (no noise).
inline gsVector<real_t> roundoffFmuResidual(const gsVector<real_t> & U, real_t L, real_t b)
{
    const real_t x = U[0], y = U[1], z1 = U[2], z2 = U[3];
    gsVector<real_t> R(4);
    R[0] = L*x - x*x*x - b*x*y*y;
    R[1] = L*y - y*y*y - b*y*x*x;
    R[2] = 2.0*z1;
    R[3] = 3.0*z2;
    return R;
}

/// The deterministic noise direction eta-hat added to Forcing -- see the file header.
inline gsVector<real_t> roundoffFmuNoise()
{
    gsVector<real_t> eta(4); eta << 0.1, -0.2, 0.7, -0.5;
    return eta;
}

/// F7: the D4 pair (x,y) of fixture F1's axis/diagonal algebra without its w coupling, padded with
/// two regular unknowns z1,z2 so that p = 3 < n = 4, as at the CH points. F_mu = (x,y,0,0) is
/// EXACTLY zero, structurally, on the trivial branch U = 0 -- see the file header.
inline AlmBranchProblem roundoffFmuBranchProblem(real_t b = 3.0, real_t noise = 1e-17)
{
    AlmBranchProblem p;
    p.n = 4;
    p.Jacobian = [b](const gsVector<real_t> & U, const real_t L, gsSparseMatrix<real_t> & K) -> bool
    {
        toSparseDense(roundoffFmuJacobianDense(U, L, b), K);
        return true;
    };
    p.Forcing = [noise](const gsVector<real_t> & U, const real_t L, gsVector<real_t> & result) -> bool
    {
        GISMO_UNUSED(L);
        const gsVector<real_t> eta = roundoffFmuNoise();
        result.resize(4);
        result << -U[0] - noise*eta[0], -U[1] - noise*eta[1], -noise*eta[2], -noise*eta[3];
        return true;
    };
    p.Residual = [b](const gsVector<real_t> & U, real_t L) { return roundoffFmuResidual(U,L,b); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture P: pitchfork. See the file header.
// ---------------------------------------------------------------------------
inline gsVector<real_t> pitchforkResidual(const gsVector<real_t> & u, real_t lambda,
                                          real_t s = 1.0)
{
    gsVector<real_t> R(2);
    const real_t u1 = u[0], u2 = u[1];
    R[0] = s*(u1 - 0.5*u2*u2 - lambda);
    R[1] = s*(u2 - u1*u2 + u2*u2*u2);
    return R;
}

inline gsMatrix<real_t> pitchforkTangent(const gsVector<real_t> & u, real_t s = 1.0)
{
    gsMatrix<real_t> K(2,2);
    const real_t u1 = u[0], u2 = u[1];
    K(0,0) = s*(1.0);          K(0,1) = s*(-u2);
    K(1,0) = s*(-u2);          K(1,1) = s*(1.0 - u1 + 3.0*u2*u2);
    return K;
}

// ---------------------------------------------------------------------------
// Fixture F: fold. See the file header.
// ---------------------------------------------------------------------------
inline gsVector<real_t> foldResidual(const gsVector<real_t> & u, real_t lambda,
                                     real_t s = 1.0)
{
    gsVector<real_t> R(2);
    const real_t u1 = u[0], u2 = u[1];
    R[0] = s*(2.0*u1 - u1*u1 - lambda);
    R[1] = s*(u2);
    return R;
}

inline gsMatrix<real_t> foldTangent(const gsVector<real_t> & u, real_t s = 1.0)
{
    gsMatrix<real_t> K(2,2);
    const real_t u1 = u[0];
    K(0,0) = s*(2.0 - 2.0*u1);   K(0,1) = s*(0.0);
    K(1,0) = s*(0.0);            K(1,1) = s*(1.0);
    return K;
}

// ---------------------------------------------------------------------------
// Closed-form oracles (independent of any solver output -- never re-paste a
// computed value as "truth").
// ---------------------------------------------------------------------------

/// Fixture P, bifurcated branch: u1(lambda)
inline real_t pitchforkBranchU1  (real_t lambda) { return 2.0*lambda - 1.0; }
/// Fixture P, bifurcated branch: u2(lambda)^2
inline real_t pitchforkBranchU2sq(real_t lambda) { return 2.0*(lambda - 1.0); }
/// Fixture F, equilibrium manifold: lambda(u1) (with u2 = 0)
inline real_t foldLambda(real_t u1) { return 2.0*u1 - u1*u1; }

// ---------------------------------------------------------------------------
// Bundled operators. gsALMBase copies the callbacks and the Force vector, so an
// AlmProblem may die before the solver it configured.
// ---------------------------------------------------------------------------
struct AlmProblem
{
    /// Load scale s (see the file header). All members below are consistent with it.
    real_t           scale;
    /// f = -dR/dLambda = s * (1,0)^T
    gsVector<real_t> Force;
    ALMJacobian_t    Jacobian;
    ALMResidual_t    ALResidual;
    /// Closed-form internal force F_int(u) = R(u,0); used as an oracle only.
    std::function<gsVector<real_t>(const gsVector<real_t> &)> Fint;
};

inline AlmProblem pitchforkProblem(real_t s = 1.0)
{
    AlmProblem p;
    p.scale = s;
    p.Force.resize(2);
    p.Force << s*(1.0), s*(0.0);
    p.Jacobian =
        [s](gsVector<real_t> const & u, gsSparseMatrix<real_t> & m) -> bool
        { toSparse2(pitchforkTangent(u,s), m); return true; };
    p.ALResidual =
        [s](gsVector<real_t> const & u, const real_t lambda, gsVector<real_t> & result) -> bool
        { result = pitchforkResidual(u,lambda,s); return true; };
    p.Fint =
        [s](const gsVector<real_t> & u) { return pitchforkResidual(u,0.0,s); };
    return p;
}

inline AlmProblem foldProblem(real_t s = 1.0)
{
    AlmProblem p;
    p.scale = s;
    p.Force.resize(2);
    p.Force << s*(1.0), s*(0.0);
    p.Jacobian =
        [s](gsVector<real_t> const & u, gsSparseMatrix<real_t> & m) -> bool
        { toSparse2(foldTangent(u,s), m); return true; };
    p.ALResidual =
        [s](gsVector<real_t> const & u, const real_t lambda, gsVector<real_t> & result) -> bool
        { result = foldResidual(u,lambda,s); return true; };
    p.Fint =
        [s](const gsVector<real_t> & u) { return foldResidual(u,0.0,s); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture F-n: the fold, padded with n-2 decoupled unit DOFs. See the file
// header -- n is a pure psi^2 dial for gsALMRiks (psi^2 = n-1).
// ---------------------------------------------------------------------------

/// Diagonal n x n -> sparse.
inline void toSparseDiag(const gsVector<real_t> & d, gsSparseMatrix<real_t> & m)
{
    const index_t n = d.size();
    m.resize(n,n);
    m.setZero();
    m.reserve(gsVector<index_t>::Constant(n,1));
    for (index_t i = 0; i != n; ++i)
        m.coeffRef(i,i) = d[i];
    m.makeCompressed();
}

/// Fixture F padded to \a n DOFs at load scale \a s. n = 2 reproduces
/// foldProblem(s) exactly (same expression trees, same coefficient order).
inline AlmProblem foldProblemPadded(index_t n, real_t s = 1.0)
{
    GISMO_ASSERT(n >= 2, "foldProblemPadded: need at least the 2 DOFs of fixture F");
    AlmProblem p;
    p.scale = s;
    p.Force = gsVector<real_t>::Zero(n);
    p.Force[0] = s*(1.0);
    p.Jacobian =
        [n,s](gsVector<real_t> const & u, gsSparseMatrix<real_t> & m) -> bool
        {
            gsVector<real_t> d = gsVector<real_t>::Constant(n, s*(1.0));
            d[0] = s*(2.0 - 2.0*u[0]);
            toSparseDiag(d,m);
            return true;
        };
    p.ALResidual =
        [s](gsVector<real_t> const & u, const real_t lambda, gsVector<real_t> & result) -> bool
        {
            result = s*u;
            result[0] = s*(2.0*u[0] - u[0]*u[0] - lambda);
            return true;
        };
    p.Fint =
        [s](const gsVector<real_t> & u)
        {
            gsVector<real_t> F = s*u;
            F[0] = s*(2.0*u[0] - u[0]*u[0]);
            return F;
        };
    return p;
}

/// A LINEAR 2-DOF control problem: F_int(u) = diag(2,1)*u, Force = s*(1,0)^T.
/// No fold, no bifurcation; every quantity that is exact only for a linear
/// internal force (e.g. gsALMCrisfield's complex-root fallback, see M4) must be
/// correct here both before and after a fix.
inline AlmProblem linearProblem(real_t s = 1.0)
{
    AlmProblem p;
    p.scale = s;
    p.Force.resize(2);
    p.Force << s*(1.0), s*(0.0);
    p.Jacobian =
        [s](gsVector<real_t> const & /*u*/, gsSparseMatrix<real_t> & m) -> bool
        {
            gsMatrix<real_t> K(2,2);
            K(0,0) = s*(2.0); K(0,1) = 0.0;
            K(1,0) = 0.0;     K(1,1) = s*(1.0);
            toSparse2(K,m);
            return true;
        };
    p.ALResidual =
        [s](gsVector<real_t> const & u, const real_t lambda, gsVector<real_t> & result) -> bool
        {
            result.resize(2);
            result[0] = s*(2.0*u[0] - lambda);
            result[1] = s*(u[1]);
            return true;
        };
    p.Fint =
        [s](const gsVector<real_t> & u)
        {
            gsVector<real_t> F(2);
            F[0] = s*(2.0*u[0]);
            F[1] = s*(u[1]);
            return F;
        };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture A: asymmetric fold. See the file header. NOT a gradient system: K is
// NOT symmetric (K12=0, K21=-1) -- this is the whole point.
// ---------------------------------------------------------------------------
inline gsVector<real_t> asymFoldResidual(const gsVector<real_t> & u, real_t lambda,
                                         real_t s = 1.0)
{
    gsVector<real_t> R(2);
    const real_t u1 = u[0], u2 = u[1];
    R[0] = s*(u1 - lambda);
    R[1] = s*(-u1 + 2.0*u2 - u2*u2);
    return R;
}

inline gsMatrix<real_t> asymFoldTangent(const gsVector<real_t> & u, real_t s = 1.0)
{
    gsMatrix<real_t> K(2,2);
    const real_t u2 = u[1];
    K(0,0) = s*(1.0);   K(0,1) = s*(0.0);
    K(1,0) = s*(-1.0);  K(1,1) = s*(2.0 - 2.0*u2);
    return K;
}

/// Fixture A, equilibrium manifold: lambda(u2) (with u1 = lambda)
inline real_t asymFoldLambda(real_t u2) { return 2.0*u2 - u2*u2; }

inline AlmProblem asymFoldProblem(real_t s = 1.0)
{
    AlmProblem p;
    p.scale = s;
    p.Force.resize(2);
    p.Force << s*(1.0), s*(0.0);
    p.Jacobian =
        [s](gsVector<real_t> const & u, gsSparseMatrix<real_t> & m) -> bool
        { toSparse2(asymFoldTangent(u,s), m); return true; };
    p.ALResidual =
        [s](gsVector<real_t> const & u, const real_t lambda, gsVector<real_t> & result) -> bool
        { result = asymFoldResidual(u,lambda,s); return true; };
    p.Fint =
        [s](const gsVector<real_t> & u) { return asymFoldResidual(u,0.0,s); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture PF: subcritical pitchfork with a fold on the emanating branch. See the
// file header. A gradient system (symmetric K).
// ---------------------------------------------------------------------------
inline gsVector<real_t> subPitchforkResidual(const gsVector<real_t> & u, real_t lambda,
                                             real_t s = 1.0)
{
    gsVector<real_t> R(2);
    const real_t u1 = u[0], u2 = u[1];
    R[0] = s*(u1 - 0.5*u2*u2 - lambda);
    R[1] = s*(u2 - u1*u2 - 0.5*u2*u2*u2 + u2*u2*u2*u2*u2);
    return R;
}

inline gsMatrix<real_t> subPitchforkTangent(const gsVector<real_t> & u, real_t s = 1.0)
{
    gsMatrix<real_t> K(2,2);
    const real_t u1 = u[0], u2 = u[1];
    K(0,0) = s*(1.0);   K(0,1) = s*(-u2);
    K(1,0) = s*(-u2);   K(1,1) = s*(1.0 - u1 - 1.5*u2*u2 + 5.0*u2*u2*u2*u2);
    return K;
}

/// Fixture PF, emanating branch parametrised by t = u2^2 > 0: lambda(t)
inline real_t subPitchforkBranchLambda(real_t t) { return 1.0 - t + t*t; }
/// Fixture PF, emanating branch: u1(t)
inline real_t subPitchforkBranchU1(real_t t) { return subPitchforkBranchLambda(t) + 0.5*t; }
/// Fixture PF, fold on the emanating branch: t* = 1/2
static const real_t subPitchforkFoldT      = 0.5;
static const real_t subPitchforkFoldU2     = 0.70710678118654752;  // 1/sqrt(2)
static const real_t subPitchforkFoldU1     = 1.0;
static const real_t subPitchforkFoldLambda = 0.75;

inline AlmProblem subPitchforkProblem(real_t s = 1.0)
{
    AlmProblem p;
    p.scale = s;
    p.Force.resize(2);
    p.Force << s*(1.0), s*(0.0);
    p.Jacobian =
        [s](gsVector<real_t> const & u, gsSparseMatrix<real_t> & m) -> bool
        { toSparse2(subPitchforkTangent(u,s), m); return true; };
    p.ALResidual =
        [s](gsVector<real_t> const & u, const real_t lambda, gsVector<real_t> & result) -> bool
        { result = subPitchforkResidual(u,lambda,s); return true; };
    p.Fint =
        [s](const gsVector<real_t> & u) { return subPitchforkResidual(u,0.0,s); };
    return p;
}

// ---------------------------------------------------------------------------
// Fixture T: transcritical, state-dependent forcing. See the file header.
// ---------------------------------------------------------------------------
/// Fixture T residual R(u,lambda) = ( lambda*u1 - (1+lambda)*u1^2,  u2 ), i.e.
/// F_int - lambda*F_ext with a state-dependent load (see the file header).
inline gsVector<real_t> transcriticalResidual(const gsVector<real_t> & u, real_t lambda)
{
    gsVector<real_t> R(2);
    const real_t u1 = u[0], u2 = u[1];
    R[0] = lambda*u1 - (1.0+lambda)*u1*u1;
    R[1] = u2;
    return R;
}

/// Fixture T tangent stiffness K = dR/du = diag( lambda - 2*(1+lambda)*u1, 1 ),
/// returned dense (2x2); callers pass it through toSparse2.
inline gsMatrix<real_t> transcriticalTangent(const gsVector<real_t> & u, real_t lambda)
{
    gsMatrix<real_t> K(2,2);
    const real_t u1 = u[0];
    K(0,0) = lambda - 2.0*(1.0+lambda)*u1;   K(0,1) = 0.0;
    K(1,0) = 0.0;                            K(1,1) = 1.0;
    return K;
}

/// f = -dR/dlambda = ( -(u1-u1^2), 0 ); lambda does not enter (the fixture header).
inline gsVector<real_t> transcriticalForcing(const gsVector<real_t> & u, real_t lambda)
{
    GISMO_UNUSED(lambda);
    gsVector<real_t> f(2);
    const real_t u1 = u[0];
    f[0] = -(u1 - u1*u1);
    f[1] = 0.0;
    return f;
}

/// Bundled operators for fixture T. Jacobian_t has no lambda argument
/// (gsStructuralAnalysisOps<T>::Jacobian_t), so \a Jacobian reads the load factor
/// from \a lambda, a captured side channel the caller must keep in sync with the
/// state passed to computeBranchTangent -- see the file header's captured-lambda
/// contract. \a ALResidual writes *lambda = the residual's own lambda argument, so
/// a solver that steps through ALResidual keeps \a Jacobian's load factor current;
/// computeBranchTangent itself never calls ALResidual, so this write does not
/// synchronise direct computeBranchTangent calls -- the tests in
/// gsALMSolvers_test.cpp set *lambda explicitly.
struct AlmForcingProblem
{
    gsVector<real_t>        Force;      ///< f(0,lambda) = 0; only sizes the solver (m_numDof, computeForcing's size check).
    ALMJacobian_t           Jacobian;   ///< K(u, *lambda)
    ALMResidual_t           ALResidual; ///< R(u, lambda); also writes *lambda = lambda
    ALMForce_t              Forcing;    ///< f(u, lambda)
    std::shared_ptr<real_t> lambda;     ///< captured load factor read by Jacobian; starts at quiet_NaN
};

/// Builds fixture T. The Jacobian and ALResidual callbacks capture the
/// shared_ptr \a lambda by value, so the solver's copies of the callbacks keep it
/// alive; \a lambda starts at quiet_NaN until the caller sets it.
inline AlmForcingProblem transcriticalForcingProblem()
{
    AlmForcingProblem p;
    p.Force = gsVector<real_t>::Zero(2);
    p.lambda = std::make_shared<real_t>(std::numeric_limits<real_t>::quiet_NaN());

    const std::shared_ptr<real_t> lambda = p.lambda;
    p.Jacobian =
        [lambda](gsVector<real_t> const & u, gsSparseMatrix<real_t> & m) -> bool
        { toSparse2(transcriticalTangent(u,*lambda), m); return true; };
    p.ALResidual =
        [lambda](gsVector<real_t> const & u, const real_t l, gsVector<real_t> & result) -> bool
        { *lambda = l; result = transcriticalResidual(u,l); return true; };
    p.Forcing =
        [](gsVector<real_t> const & u, const real_t l, gsVector<real_t> & result) -> bool
        { result = transcriticalForcing(u,l); return true; };
    return p;
}

/// Closed-form ABE tangent oracle at the fixture-T branch point (U*,L*)=(0,eps),
/// derived in the file header from a1=-2*(1+eps), b1=1-del, al1b=-2*(1-del): the
/// raw tau1 = (-2*(1-del), 0 ; -2*(1+eps)) is proportional, up to sign, to
/// (1-del, 0, 1+eps). Never computed from solver output.
inline gsVector<real_t> transcriticalAbeDirection(real_t eps, real_t del)
{
    gsVector<real_t> d(3);
    d << 1.0-del, 0.0, 1.0+eps;
    return d;
}

/// ||a/||a|| - s*b/||b|||, with s = +1 if a.b >= 0 else -1: the distance between
/// two directions up to an overall sign flip (tau1 in computeBranchTangent has no
/// fixed sign).
inline real_t directionDistanceUpToSign(const gsVector<real_t> & a, const gsVector<real_t> & b)
{
    const real_t s = (a.dot(b) >= 0.0) ? 1.0 : -1.0;
    return (a.normalized() - s*b.normalized()).norm();
}

// ---------------------------------------------------------------------------
// Call-counting / fault-injecting operator wrapper.
//
// Forwards to a wrapped AlmProblem while counting invocations, and can be told
// to return false on the n-th call. The `false` return is the documented
// assembly-failure convention of gsStructuralAnalysisOps; the solvers must map
// it to gsStatus::AssemblyError.
//
// The callbacks returned by residual()/jacobian() capture `this`, so the probe
// must OUTLIVE every solver it was handed to.
// ---------------------------------------------------------------------------
class AlmOperatorProbe
{
public:
    explicit AlmOperatorProbe(const AlmProblem & problem)
    :
    m_problem(problem),
    m_nResidual(0), m_nJacobian(0),
    m_failResidualAt(-1), m_failJacobianAt(-1)
    {}

    /// Force the \a n-th residual evaluation (1-based) to report failure; -1 disables.
    void failResidualAt(index_t n) { m_failResidualAt = n; }
    /// Force the \a n-th Jacobian evaluation (1-based) to report failure; -1 disables.
    void failJacobianAt(index_t n) { m_failJacobianAt = n; }

    index_t residualCalls() const { return m_nResidual; }
    index_t jacobianCalls() const { return m_nJacobian; }

    void resetCounters() { m_nResidual = 0; m_nJacobian = 0; }

    const gsVector<real_t> & force() const { return m_problem.Force; }

    ALMResidual_t residual()
    {
        return [this](gsVector<real_t> const & u, const real_t lambda,
                      gsVector<real_t> & result) -> bool
        {
            ++m_nResidual;
            if (m_nResidual == m_failResidualAt) return false;
            return m_problem.ALResidual(u,lambda,result);
        };
    }

    ALMJacobian_t jacobian()
    {
        return [this](gsVector<real_t> const & u, gsSparseMatrix<real_t> & m) -> bool
        {
            ++m_nJacobian;
            if (m_nJacobian == m_failJacobianAt) return false;
            return m_problem.Jacobian(u,m);
        };
    }

private:
    AlmProblem m_problem;
    index_t    m_nResidual;
    index_t    m_nJacobian;
    index_t    m_failResidualAt;
    index_t    m_failJacobianAt;
};

} // namespace gsALMTest
