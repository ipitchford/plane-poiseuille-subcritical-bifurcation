#!/usr/bin/env python
"""The minimum of the neutral curve R*(alpha) of plane Poiseuille flow near alpha = 1.02056, R = 5772.22, and the
conclusions of the scout's certificate on a whole wavenumber interval [a, b] around it.

usage: ppf_nose_cert.py [N_even] [PREC] [--delta-exp=E1] [--rho-exp=E2] [--rhoa-exp=E3] [--fd-exp=F] [--cauchy-exp=C]
                        [--alpha-start=DEC] [--R-start=DEC] [--sig0=RE,IM] [--tag=TEXT] [--no-second] [--iso-exp=ES]
                        [--offset-alpha=K]      (K != 0: NEGATIVE CONTROL, the interval is displaced by K 2^-E1)

It uses the functions of ppf_neutral_hardened.py (same recurrences, same tail lemma, same formulas; no assert
statements; every uncertified flag ends the program with exit status 2).  The wavenumber and the Reynolds number
are balls here.  Arguments for each step: NOTES.md, section 3.

 0. (not rigorous) Newton iteration with a finite-difference Jacobian for
        Re sigma(alpha, R) = 0,   Re d sigma/d alpha (alpha, R) = 0,
    at midpoints.  It only produces the centres.  They are then rounded to dyadic rationals
        alpha_hat = n_alpha / 2^(E1+64),   R_hat = n_R / 2^(E2+64),
    and   a = alpha_hat - 2^-E1,  b = alpha_hat + 2^-E1,  J = [R_hat - 2^-E2, R_hat + 2^-E2].
 1. (rigorous; alpha = the ball [a, b], R = the ball J)  interval Newton: for every (alpha, R) in [a,b] x J the even
    determinant has exactly one zero sigma(alpha, R) in a box B, and it is simple; Re d sigma/dR > 0; <f*, M f> != 0;
    second harmonic solvable; Landau constant for both closures, Re Lambda > 0; other modes k = 1 (odd), k = 2..K-1
    (both sectors) by determinants, k >= K by the energy bound.
 1c. (rigorous) the same interval Newton test on a larger, explicitly stated square S (half-width a power of two,
    centre a dyadic rational on the imaginary axis) containing B: sigma(alpha, R) is the only zero of the even
    determinant in S, for every (alpha, R) in [a,b] x J.
 2. (rigorous; alpha = the ball [a, b], R = R_hat -+ 2^-E2 exactly)  Re sigma < 0 at the lower end and > 0 at the
    upper end, for every alpha in [a, b]; these eigenvalues lie in B.
    1 + 2  =>  for every alpha in [a, b] exactly one R*(alpha) in J with Re sigma(alpha, R*(alpha)) = 0, and R* is
    real-analytic (so C^1) on [a, b] with dR*/d alpha = - Re sigma_alpha / Re sigma_R.
 3. (rigorous; alpha = a exactly, then alpha = b exactly)  the scout's one-parameter procedure with an R-interval of
    half-width 2^-E3 inside J and a box inside B locates R*(a), R*(b); the adjoint formula encloses sigma_alpha there:
    Re sigma_alpha > 0 at a (dR*/d alpha < 0) and < 0 at b (dR*/d alpha > 0).
 4. (rigorous; s in B, alpha in [a, b], R in J)  second-order Taylor jets of the even determinant in (s, alpha, R)
    (ppf_jets.py; tails by Cauchy's inequality on complex polydiscs where the tail lemma is certified) give
    sigma_alpha,alpha, sigma_alpha,R, sigma_R,R by implicit differentiation; then
        d^2 R*/d alpha^2 = -(h_aa + 2 h_aR R*' + h_RR R*'^2)/h_R,  h = Re sigma,  |R*'| <= L on [a, b],
    is enclosed and shown > 0 on [a, b].
 5. Hence R* restricted to [a, b] attains its minimum at an interior point alpha_c, where dR*/d alpha = 0; by 4 it is
    the only minimiser and the only critical point in [a, b].
    Enclosures: alpha_c in (a, b);  R_c = R*(alpha_c) in [R*(a) - L (b - a), R*(a)], L = sup |Re sigma_alpha| / inf
    Re sigma_R over [a,b] x J (mean value theorem), and the same from b.
NOT done here: anything about other eigenvalue branches, about wavenumbers outside [a, b], or about R outside J.
"""
import hashlib, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ppf_neutral_hardened as H
from flint import arb, acb, ctx

fail, require = H.fail, H.require

def dyadic(n, M):
    """the exact rational n / 2^M as an arb with zero radius (checked)"""
    x = arb(n) / (arb(2) ** M)
    if not ((x.rad() == 0) is True and (x * (arb(2) ** M) == arb(n)) is True): fail("dyadic rational not represented exactly: raise the precision")
    return x

def floor_int(x):
    """floor of the midpoint of x as a Python integer"""
    v = x.mid().floor().unique_fmpz()
    if v is None: fail("floor_int: no unique integer")
    return int(v)

def rs(x, n=5): return x.str(n, radius=False)

def me(x):
    """an exact arb (zero radius) as [mantissa, exponent] with Python integers written as strings"""
    if not (x.rad() == 0) is True: fail("me: the number is not exact")
    m, e = x.man_exp()
    return [str(int(m)), str(int(e))]

def main():
    t0 = time.process_time()
    pos = [a for a in sys.argv[1:] if not a.startswith("--")]
    opt = dict(a[2:].partition("=")[::2] for a in sys.argv[1:] if a.startswith("--"))
    for key in opt:
        if key not in ("delta-exp", "rho-exp", "rhoa-exp", "fd-exp", "alpha-start", "R-start", "sig0", "tag", "offset-alpha", "cauchy-exp", "no-second", "iso-exp"): fail("unknown option --" + key)
    NE = int(pos[0]) if len(pos) > 0 else 2000
    PREC = int(pos[1]) if len(pos) > 1 else 4000
    E1 = int(opt.get("delta-exp", "1700")); E2 = int(opt.get("rho-exp", "1500")); E3 = int(opt.get("rhoa-exp", "2900"))
    FD = int(opt.get("fd-exp", "1500")); REXP = int(opt.get("cauchy-exp", "30")); OFFS = int(opt.get("offset-alpha", "0"))
    ES_LIST = [int(opt["iso-exp"])] if "iso-exp" in opt else [48, 64, 80, 96, 112, 128, 160, 200, 256]
    TAG = opt.get("tag", "default")
    H.NE = NE; H.PREC = PREC; ctx.prec = PREC
    if not (E2 + 64 < PREC - 100 and E1 + 64 < PREC - 100 and E3 < PREC - 100): fail("exponents too large for the precision")
    if "sig0" in opt:
        re_, _, im_ = opt["sig0"].partition(","); H.SIG_START = acb(arb(re_), arb(im_))
    print(f"plane Poiseuille flow, minimum of the neutral curve; truncation index N = {NE} (even) / {NE+1} (odd); precision {PREC} bits")
    print(f"exponents: delta = 2^-{E1} (half-length of [a,b]), rho = 2^-{E2} (half-length of J), 2^-{E3} (R-intervals at a and b); finite-difference step 2^-{FD}")
    print("scripts (sha256, first 16 hex digits): " + "; ".join("%s %s" % (n, hashlib.sha256(open(os.path.join(HERE, n), "rb").read()).hexdigest()[:16])
                                                               for n in ("ppf_nose_cert.py", "ppf_neutral_hardened.py", "ppf_jets.py")))

    # ------------------------------------------------------------------------------------------------------------
    print("=== 0. Newton iteration for (Re sigma, Re sigma_alpha) = 0 in (alpha, R) at midpoints (NOT rigorous; it only produces the centres) ===")
    alpha = arb(opt.get("alpha-start", "1.02056")).mid(); Rm = arb(opt.get("R-start", "5772.22")).mid(); sk = H.SIG_START
    hfd = arb(2) ** (-FD)
    def G(alv, Rv, s0):
        H.al = alv
        return H.run(Rv, s0, 'lin', quiet=True)
    target = arb(2) ** (-(PREC - 1150)); fdinfo = None
    for it in range(16):
        r0 = G(alpha, Rm, sk); sk = r0['smid']
        ra = G(alpha + hfd, Rm, sk); rR = G(alpha, Rm + hfd, sk)
        g1, g2 = r0['sig'].real.mid(), r0['dsda'].real.mid()
        J11 = ((ra['sig'].real - r0['sig'].real) / hfd).mid(); J12 = ((rR['sig'].real - r0['sig'].real) / hfd).mid()
        J21 = ((ra['dsda'].real - r0['dsda'].real) / hfd).mid(); J22 = ((rR['dsda'].real - r0['dsda'].real) / hfd).mid()
        if it == 0:
            fda = (ra['sig'] - r0['sig']) / hfd; fdR = (rR['sig'] - r0['sig']) / hfd
            print("  check of the adjoint formulas against finite differences at the start point (not rigorous):")
            print("    |sigma_alpha(adjoint) - sigma_alpha(FD)| <=", rs(abs(r0['dsda'] - fda).upper()), "; |sigma_R(adjoint) - sigma_R(FD)| <=", rs(abs(r0['dsdR'] - fdR).upper()))
            print("    sigma_alpha(adjoint) =", r0['dsda'].str(20), "; sigma_R(adjoint) =", r0['dsdR'].str(20))
        det = J11 * J22 - J12 * J21
        da = ((g1 * J22 - J12 * g2) / det).mid(); dR = ((J11 * g2 - J21 * g1) / det).mid()
        alpha = (alpha - da).mid(); Rm = (Rm - dR).mid()
        print(f"  Newton {it}: |d alpha| <= {rs(abs(da).upper())}, |dR| <= {rs(abs(dR).upper())}")
        fdinfo = (J11, J12, J21, J22)
        fd2 = ((ra['dsda'] - r0['dsda']) / hfd, (rR['dsda'] - r0['dsda']) / hfd, (ra['dsdR'] - r0['dsdR']) / hfd, (rR['dsdR'] - r0['dsdR']) / hfd)
        if (abs(da) < target) is True and (abs(dR) < target) is True: break
    else:
        fail("the Newton iteration for the centre did not reach the target step size")
    J11, J12, J21, J22 = fdinfo
    print("  finite-difference values at the last iterate (NOT certified): Re sigma_R =", J12.str(15, radius=False), ", Re sigma_alpha,alpha =", J21.str(15, radius=False),
          ", Re sigma_alpha,R =", J22.str(15, radius=False))
    print("  => d^2 R*/d alpha^2 at the minimum is about -Re sigma_alpha,alpha / Re sigma_R =", (-J21 / J12).str(15, radius=False), "(NOT certified)")
    MA, MR = E1 + 64, E2 + 64
    nA = floor_int(alpha * arb(2) ** MA); nR = floor_int(Rm * arb(2) ** MR)
    if OFFS != 0:
        nA += OFFS * 2 ** 64
        print(f"NEGATIVE CONTROL: the centre alpha_hat is displaced by {OFFS} times 2^-{E1}; for |offset| >= 2 the interval [a, b] does not contain the minimum and step 3 must fail")
    alhat = dyadic(nA, MA); Rhat = dyadic(nR, MR)
    na_, nb_ = nA - 2 ** 64, nA + 2 ** 64
    a_end, b_end = dyadic(na_, MA), dyadic(nb_, MA)
    delta = arb(2) ** (-E1); rho = arb(2) ** (-E2)
    require((delta.rad() == 0) is True and (rho.rad() == 0) is True, "powers of two not exact")
    print(f"alpha_hat = n_alpha / 2^{MA},  n_alpha = {nA}")
    print(f"R_hat     = n_R / 2^{MR},  n_R = {nR}")
    print(f"a = (n_alpha - 2^64) / 2^{MA},  b = (n_alpha + 2^64) / 2^{MA},  b - a = 2^{1-E1} =", rs(2 * delta))
    print("alpha_hat =", alhat.str(80, radius=False)); print("R_hat     =", Rhat.str(80, radius=False))
    print(f"J = [R_hat - 2^-{E2}, R_hat + 2^-{E2}],  2^-{E2} =", rs(rho))

    # ------------------------------------------------------------------------------------------------------------
    print("=== 1. everything for all (alpha, R) in [a, b] x J (rigorous; alpha and R are balls) ===")
    Aball = arb(alhat, delta); Jball = arb(Rhat, rho)
    require(Aball.contains(a_end) and Aball.contains(b_end), "the alpha ball does not contain [a, b]")
    require(Jball.contains(Rhat - rho) and Jball.contains(Rhat + rho), "the R ball does not contain J")
    H.al = Aball
    full = H.run(Jball, sk, 'full')
    sig = full['sig']; boxB = full['box']
    print("d sigma/d alpha on [a,b] x J in", full['dsda'].str(12), "(contains 0 in its real part, as it must)")
    print("=== 1b. other modes for all (alpha, R) in [a, b] x J: is k sigma an Orr-Sommerfeld eigenvalue at wavenumber k alpha ? (rigorous) ===")
    K, dets = H.other_modes(sig, Jball, wname="alpha")
    worst = None
    for k, de, do in dets:
        for x in (de, do):
            if x is None: continue
            q = (x.rad() / abs(x).lower()).upper()
            if worst is None or (q > worst[1]) is True: worst = (k, q)
    print("radii on [a,b] x J: sigma", rs(sig.rad()), "; d sigma/dR", rs(full['dsdR'].rad()), "; d sigma/d alpha", rs(full['dsda'].rad()), "; <f*, M f>", rs(full['den'].rad()),
          "; Lambda", rs(full['fixed pressure gradient'].rad()), rs(full['fixed flux'].rad()), "; determinants k = 1..%d: largest radius/|det| = %s at k = %d" % (K - 1, rs(worst[1]), worst[0]))

    # ------------------------------------------------------------------------------------------------------------
    print("=== 1c. the branch is the only zero of the even determinant in an explicitly stated square S containing B (rigorous; alpha and R are balls) ===")
    MS = 200
    nW = floor_int(full['smid'].imag * arb(2) ** MS)
    omhat = dyadic(nW, MS)
    H.al = Aball; H.R = Jball
    D0S, _ = H.Ddet(Aball, full['smid'], NE, 0, True)                         # D at the point s0 = midpoint of B, for all (alpha, R) in [a,b] x J
    ES = None
    for es in ES_LIST:                                                         # the largest square of the list for which the test passes
        rS = arb(2) ** (-es)
        require((rS.rad() == 0) is True, "power of two not exact")
        Sbox = acb(arb(0, rS), arb(omhat, rS))
        _, DpS = H.Ddet(Aball, Sbox, NE, 0, True)                             # D' on S, for all (alpha, R) in [a,b] x J
        if DpS.contains(0): print(f"  half-width 2^-{es}: D'(S) contains 0, smaller square tried"); continue
        NimgS = full['smid'] - D0S / DpS
        fS1 = Sbox.contains(full['smid']) and Sbox.contains_interior(NimgS); fS2 = Sbox.contains(boxB)
        if fS1 is True and fS2 is True: ES = es; break
        print(f"  half-width 2^-{es}: test not passed, smaller square tried")
    require(ES is not None, "interval Newton on a square S failed for every half-width of the list")
    print(f"  S = {{ |Re s| <= 2^-{ES}, |Im s - omega_hat| <= 2^-{ES} }},  omega_hat = n_omega / 2^{MS},  n_omega = {nW}")
    print(f"  omega_hat = {omhat.str(60, radius=False)},  2^-{ES} = {rs(rS)}")
    print("  D'(S) =", DpS.str(8), "does not contain 0: True ; s0 in S and s0 - D(s0)/D'(S) in the interior of S:", fS1, "; B inside S:", fS2)
    print("  => for every (alpha, R) in [a,b] x J the even determinant has exactly one zero in S, and it is sigma(alpha, R) of step 1")

    # ------------------------------------------------------------------------------------------------------------
    print(f"=== 2. ends of J: sign of Re sigma(alpha, R_hat -+ 2^-{E2}) for every alpha in [a, b] (rigorous; alpha is a ball, R exact) ===")
    H.al = Aball
    res_lo = H.run(Rhat - rho, sk, 'eig', quiet=True); res_hi = H.run(Rhat + rho, sk, 'eig', quiet=True)
    flo = (res_lo['sig'].real < 0) is True; fhi = (res_hi['sig'].real > 0) is True
    print(f"  Re sigma([a,b], R_hat - 2^-{E2}) in", res_lo['sig'].real.str(20), "radius", rs(res_lo['sig'].real.rad()), " < 0 certified:", flo)
    print(f"  Re sigma([a,b], R_hat + 2^-{E2}) in", res_hi['sig'].real.str(20), "radius", rs(res_hi['sig'].real.rad()), " > 0 certified:", fhi)
    require(flo, "Re sigma < 0 at the lower end of J not certified")
    require(fhi, "Re sigma > 0 at the upper end of J not certified")
    same = boxB.contains(res_lo['sig']) and boxB.contains(res_hi['sig'])
    print("  both enclosures lie inside the box B of step 1 (same eigenvalue branch):", same)
    require(same, "end enclosures are not inside the box B")
    flag = (full['dsdR'].real > 0) is True
    print("  Re(d sigma/dR) > 0 on [a,b] x J:", flag, " => for every alpha in [a,b] exactly one R*(alpha) in J, in its interior; R* is real-analytic on [a,b]")
    require(flag, "Re d sigma/dR > 0 on [a,b] x J not certified")

    # ------------------------------------------------------------------------------------------------------------
    print(f"=== 3. the two ends a and b: R*(a), R*(b) within 2^-{E3} and the sign of dR*/d alpha (rigorous; alpha exact, R a ball) ===")
    rhoe = arb(2) ** (-E3); ends = {}
    for name, av, want in (("a", a_end, +1), ("b", b_end, -1)):
        H.al = av
        Rk = Rhat.mid(); se = sk
        for it in range(6):                                      # Newton in R at midpoints (not rigorous)
            rr = H.run(Rk, se, 'lin', quiet=True)
            step = rr['sig'].real / rr['dsdR'].real
            se = rr['smid']; Rk = (Rk - step).mid()
            if (abs(step) < rhoe / 2 ** 40) is True: break
        else:
            fail("Newton in R at the end %s did not converge below 2^-%d" % (name, E3 + 40))
        Re_hat = Rk
        e_lo = H.run(Re_hat - rhoe, se, 'eig', quiet=True); e_hi = H.run(Re_hat + rhoe, se, 'eig', quiet=True)
        f1 = (e_lo['sig'].real < 0) is True; f2 = (e_hi['sig'].real > 0) is True
        Reb = arb(Re_hat, rhoe)
        require(Reb.contains(Re_hat - rhoe) and Reb.contains(Re_hat + rhoe), "end %s: the R-ball does not contain its interval" % name)
        lin = H.run(Reb, se, 'lin', quiet=True)
        f3 = lin['box'].contains(e_lo['sig']) and lin['box'].contains(e_hi['sig'])
        f4 = (lin['dsdR'].real > 0) is True
        f5 = Jball.contains(Reb) and boxB.contains(lin['box'])
        sa = lin['dsda']
        f6 = ((sa.real > 0) is True) if want > 0 else ((sa.real < 0) is True)
        slope = -sa.real / lin['dsdR'].real
        print(f"  alpha = {name}: R_hat_{name} = {Re_hat.str(70, radius=False)}")
        print(f"    Re sigma({name}, R_hat_{name} - 2^-{E3}) in {e_lo['sig'].real.str(12)} < 0 certified: {f1};  Re sigma({name}, R_hat_{name} + 2^-{E3}) in {e_hi['sig'].real.str(12)} > 0 certified: {f2}")
        print(f"    these lie in the box B_{name} of the ball run: {f3};  Re d sigma/dR > 0 on the R-ball: {f4};  R-ball inside J and B_{name} inside B (so this is R*({name}) of steps 1-2): {f5}")
        print(f"    d sigma/d alpha at ({name}, R*({name})) in {sa.str(25)}, radius {rs(sa.rad())};  Re {'> 0' if want > 0 else '< 0'} certified: {f6}")
        print(f"    dR*/d alpha ({name}) = -Re sigma_alpha / Re sigma_R in {slope.str(25)}, radius {rs(slope.rad())};  {'< 0' if want > 0 else '> 0'} certified: {((slope < 0) is True) if want > 0 else ((slope > 0) is True)}")
        require(f1 and f2, "end %s: signs of Re sigma at the ends of the R-ball not certified" % name)
        require(f3, "end %s: endpoint enclosures not in the box of the ball run" % name)
        require(f4, "end %s: Re d sigma/dR > 0 not certified" % name)
        require(f5, "end %s: the R-ball is not inside J or the box is not inside B" % name)
        require(f6, "end %s: sign of Re d sigma/d alpha not certified" % name)
        require(((slope < 0) is True) if want > 0 else ((slope > 0) is True), "end %s: sign of dR*/d alpha not certified" % name)
        ends[name] = (Re_hat, slope, sa)

    # ------------------------------------------------------------------------------------------------------------
    L = (abs(full['dsda'].real).upper() / full['dsdR'].real.lower()).upper()      # sup |dR*/d alpha| on [a,b]
    require(L.is_finite() and (L >= 0) is True, "slope bound not finite")
    drop = (2 * delta * L).upper()
    second = None
    if "no-second" not in opt:
        print(f"=== 4. second derivatives on [a,b] x J: Taylor jets of the even determinant in (s, alpha, R) over B x [a,b] x J, tail by Cauchy's inequality with radius 2^-{REXP} (rigorous) ===")
        import ppf_jets as JT
        Dj, Ws = JT.det_jet(boxB, Aball, Jball, NE, REXP)
        imp = JT.implicit_second_order(Dj)
        print("  tail bounds on the complex polydiscs:", rs(Ws[0]), rs(Ws[1]), ";  D_s (jets) =", imp['Ds'].str(12))
        c1 = imp['Ds'].overlaps(full['DpBox']); c2 = imp['sa'].overlaps(full['dsda']); c3 = imp['sR'].overlaps(full['dsdR'])
        print("  consistency with step 1: D_s overlaps D'(box):", c1, "; -D_alpha/D_s overlaps the adjoint-formula sigma_alpha:", c2, "; -D_R/D_s overlaps the adjoint-formula sigma_R:", c3)
        print("    -D_alpha/D_s =", imp['sa'].str(25), "radius", rs(imp['sa'].rad()), ";  -D_R/D_s =", imp['sR'].str(25), "radius", rs(imp['sR'].rad()))
        require(c1 and c2 and c3, "jets of the determinant are inconsistent with step 1")
        print("  sigma_alpha,alpha in", imp['saa'].str(25), "radius", rs(imp['saa'].rad()))
        print("  sigma_alpha,R     in", imp['saR'].str(25), "radius", rs(imp['saR'].rad()))
        print("  sigma_R,R         in", imp['sRR'].str(25), "radius", rs(imp['sRR'].rad()))
        dist = lambda z, w: rs(abs(z.mid() - w.mid()).upper())
        print("  comparison with finite differences of the adjoint formulas at the centre of step 0 (NOT rigorous, step 2^-%d): |sigma_aa - FD| <= %s; |sigma_aR - FD in alpha of sigma_R| <= %s; |sigma_aR - FD in R of sigma_alpha| <= %s; |sigma_RR - FD| <= %s"
              % (FD, dist(imp['saa'], fd2[0]), dist(imp['saR'], fd2[2]), dist(imp['saR'], fd2[1]), dist(imp['sRR'], fd2[3])))
        haa, haR, hRR = imp['saa'].real, imp['saR'].real, imp['sRR'].real
        fconc = (haa < 0) is True
        print("  Re sigma_alpha,alpha < 0 on [a,b] x J (alpha -> Re sigma(alpha, R) strictly concave on [a,b] for every R in J):", fconc)
        require(fconc, "Re sigma_alpha,alpha < 0 not certified")
        slopes = arb(0, L)                                                     # contains dR*/d alpha (alpha) for every alpha in [a,b]
        second = -(haa + 2 * haR * slopes + hRR * slopes * slopes) / full['dsdR'].real
        fconv = (second > 0) is True
        print("  d^2 R*/d alpha^2 = -(h_aa + 2 h_aR R*' + h_RR R*'^2)/h_R, h = Re sigma, |R*'| <= L =", rs(L), ":")
        print("  d^2 R*/d alpha^2 on [a,b] in", second.str(40), "radius", rs(second.rad()), ";  > 0 certified:", fconv)
        require(fconv, "d^2 R*/d alpha^2 > 0 on [a,b] not certified")
    print("=== 5. conclusion ===")
    lo = max_arb(ends["a"][0] - rhoe - drop, ends["b"][0] - rhoe - drop)
    hi = min_arb(ends["a"][0] + rhoe, ends["b"][0] + rhoe)
    require((lo <= hi) is True or lo.overlaps(hi), "inconsistent enclosure of R_c")
    Rc = lo.union(hi)
    require(Jball.contains(Rc), "the enclosure of R_c is not inside J")
    print("  R* is C^1 on [a,b], dR*/d alpha (a) < 0 < dR*/d alpha (b): the minimum of R* over [a,b] is attained at an interior point alpha_c, and dR*/d alpha (alpha_c) = 0.")
    if second is not None:
        print("  d^2 R*/d alpha^2 > 0 on [a,b]: R* is strictly convex there, alpha_c is the only minimiser and the only zero of dR*/d alpha in [a,b].")
    else:
        print("  d^2 R*/d alpha^2 was NOT examined in this run (--no-second): uniqueness of the minimiser in [a,b] is not claimed.")
    print("  alpha_c in (a, b):  alpha_c =", alhat.str(80, radius=False), "+/-", rs(delta))
    print("  sup |dR*/d alpha| on [a,b] <= L =", rs(L), ";  L (b - a) <=", rs(drop))
    print("  R_c = R*(alpha_c) in", Rc.str(90), " radius", rs(Rc.rad()))
    print("  R_c decimal:", Rc.mid().str(110, radius=False))
    for name in ("fixed pressure gradient", "fixed flux"):
        lam = full[name]
        print(f"  Landau constant ({name}), every alpha in [a,b], R = R*(alpha): Lambda in {lam.str(40)}, radius {rs(lam.rad())}")
        print(f"      R_2 = -Re Lambda / Re sigma_R in {(-lam.real / full['dsdR'].real).str(30)}")
    print("  d sigma/dR on [a,b] x J in", full['dsdR'].str(40))
    print("  omega = Im sigma on [a,b] x J in", sig.imag.str(40), "; c = -omega/alpha in", (-sig.imag / Aball).str(40))
    import json
    summary = dict(N=NE, prec=PREC, E_delta=E1, E_rho=E2, E_ends=E3, n_alpha=str(nA), M_alpha=MA, n_R=str(nR), M_R=MR, K=K,
                   alpha_hat=alhat.str(120, radius=False), R_hat=Rhat.str(120, radius=False),
                   R_c_mid=Rc.mid().str(120, radius=False), R_c_rad=rs(Rc.rad()),
                   Lambda_pressure=full['fixed pressure gradient'].str(60), Lambda_flux=full['fixed flux'].str(60),
                   Lambda_radius=rs(full['fixed flux'].rad()), dsigma_dR=full['dsdR'].str(60),
                   d2R_dalpha2=(second.str(60) if second is not None else None),
                   exact=dict(note="exact dyadic numbers as [mantissa, exponent]: value = mantissa * 2^exponent",
                              R_c_lower=me(Rc.lower()), R_c_upper=me(Rc.upper()),
                              B_re_lower=me(boxB.real.lower()), B_re_upper=me(boxB.real.upper()), B_im_lower=me(boxB.imag.lower()), B_im_upper=me(boxB.imag.upper()),
                              n_omega=str(nW), M_omega=MS, E_S=ES))
    outdir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
    with open(os.path.join(outdir, "nose_summary_%s.json" % TAG), "w") as fh: json.dump(summary, fh, indent=1)
    print("ALL CHECKS PASSED")
    print("CPU seconds: %.1f" % (time.process_time() - t0))

def max_arb(x, y):
    """used for LOWER bounds: the larger of two lower bounds; if the order is undecided, a number below both (still a lower bound)"""
    if (x >= y) is True: return x
    if (y >= x) is True: return y
    return x.union(y).lower()
def min_arb(x, y):
    """used for UPPER bounds: the smaller of two upper bounds; if the order is undecided, a number above both (still an upper bound)"""
    if (x <= y) is True: return x
    if (y <= x) is True: return y
    return x.union(y).upper()

if __name__ == "__main__":
    main()
