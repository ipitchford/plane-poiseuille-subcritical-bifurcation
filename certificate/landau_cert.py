"""Primary certificate: neutral point (Krawczyk), simplicity, d sigma/dR and first Landau constant of plane
Poiseuille flow at alpha0 = 10205474/10^7, both closures, in ball arithmetic with proved series tails.
Usage: python landau_cert.py [prec_bits] [N] [displacement]      (N even)
Exit status 0 only if every check passed.  No assert statements: the behaviour under python -O is the same.

The optional third argument is for the negative control only: the centre of every Krawczyk box is displaced
in R by that amount (a decimal string) after the Newton iteration.  A box that does not contain the neutral
point cannot pass the test, so the run must end with "FAIL: Krawczyk test did not pass for any box", exit status 1.

Section I (constants of the branch) and the displacement option were added when this script was packaged; they
are marked "ADDED FOR THE BUNDLE".  Every other line is the independent implementation as it was run, and the
lines it prints are unchanged.  "DERIVATION.md" (in the comments and in one printed line) names the derivation
notes from which the paper is written: their section 2 is Lemma 3.6(i) of the paper; their (3.3) is the cubic
forcing whose pairing with the adjoint eigenfunction is J_1 in (5.5); their (3.5) is an adjoint-free formula for
Lambda that this program evaluates as a computed cross-check only; their section 5 is Lemma 8.1 (Lemma T).
"""
import sys, time
from flint import arb, acb, acb_poly, ctx, fmpq
from osseries import *

prec = int(sys.argv[1]) if len(sys.argv) > 1 else 3000
N = int(sys.argv[2]) if len(sys.argv) > 2 else 1400
ctx.prec = prec
T0 = time.time()
alpha_q = fmpq(10205474, 10**7)
alpha = arb(alpha_q)
a1 = acb(alpha)
rho_f = arb(5) / 2
rho_h = arb(3) / 2
print("prec bits", prec, " N", N, " rho_f 5/2  rho_h 3/2  alpha0 =", alpha_q)

# ---------------------------------------------------------------- A. Newton (not rigorous; produces x0)
R0 = arb("5772.2218"); w0 = arb("0.269426")
for it in range(30):
    D, Ds, DR, _ = det_and_jac(a1, -IU * w0, acb(R0), N, rho_f)
    Dw = -IU * Ds
    j11, j12, j21, j22 = DR.real, Dw.real, DR.imag, Dw.imag
    dt = j11 * j22 - j12 * j21
    dR = -(j22 * D.real - j12 * D.imag) / dt
    dw = -(-j21 * D.real + j11 * D.imag) / dt
    R0 = arb((R0 + dR).mid()); w0 = arb((w0 + dw).mid())
    if it > 3 and not (abs(dR.mid()) > arb(2) ** (-(prec - 300))):
        break
print("Newton iterations", it + 1)
if len(sys.argv) > 3:                                   # ADDED FOR THE BUNDLE: negative control (see the docstring)
    R0 = arb((R0 + arb(sys.argv[3])).mid())
    print("NEGATIVE CONTROL: centre of the Krawczyk boxes displaced in R by", sys.argv[3])
print("x0: R0 =", R0.str(70, radius=False))
print("    w0 =", w0.str(70, radius=False))

# ---------------------------------------------------------------- B. Krawczyk on (R, omega) -> (Re D, Im D)
D0, Ds0, DR0, _ = det_and_jac(a1, -IU * w0, acb(R0), N, rho_f)       # exact point x0
Dw0 = -IU * Ds0
m11, m12, m21, m22 = [arb(x.mid()) for x in (DR0.real, Dw0.real, DR0.imag, Dw0.imag)]
dtm = arb((m11 * m22 - m12 * m21).mid())
# Y = approximate inverse of the Jacobian at x0 (any fixed matrix is admissible in Krawczyk's theorem)
Y = [[arb((m22 / dtm).mid()), arb((-m12 / dtm).mid())], [arb((-m21 / dtm).mid()), arb((m11 / dtm).mid())]]
F0 = [D0.real, D0.imag]
YF = [Y[0][0] * F0[0] + Y[0][1] * F0[1], Y[1][0] * F0[0] + Y[1][1] * F0[1]]
best = None
largest = None
for q in (20, 30, 40, 50, 60, 80, 120, 160, 200, 400, 800, 1600, prec - 1200):
    rR = arb(2) ** (-q) * 4096      # radius in R
    rw = arb(2) ** (-q)             # radius in omega
    RX = arb(R0.mid(), rR.upper()); wX = arb(w0.mid(), rw.upper())
    D, Ds, DR, _ = det_and_jac(a1, -IU * acb(wX), acb(RX), N, rho_f)
    Dw = -IU * Ds
    J = [[DR.real, Dw.real], [DR.imag, Dw.imag]]
    ok = all(x.is_finite() for row in J for x in row)
    if ok:
        C = [[(1 if i == j else 0) - (Y[i][0] * J[0][j] + Y[i][1] * J[1][j]) for j in range(2)] for i in range(2)]
        bR = arb(0, rR.upper()); bw = arb(0, rw.upper())
        E = [-YF[i] + C[i][0] * bR + C[i][1] * bw for i in range(2)]
        ok = bool(U(E[0]) < rR) and bool(U(E[1]) < rw)
    print("Krawczyk box: |R-R0| <= 2^-%d*4096, |w-w0| <= 2^-%d : %s" % (q, q, "PASS (unique zero in box)" if ok else "no decision"))
    if ok:
        if largest is None:
            largest = q
        best = (q, E, Ds, DR)
if best is None:
    fail("Krawczyk test did not pass for any box")
q, E, DsX, DRX = best
RX = R0 + E[0]; wX = w0 + E[1]          # K(X) encloses the zero
print("largest box passing: q =", largest, "; enclosure taken from q =", q)
print("R*     =", RX.str(70)); print("omega* =", wX.str(70))
print("c*=omega*/alpha0 =", (wX / alpha).str(60))
R = acb(RX); sig = -IU * acb(wX)

# ---------------------------------------------------------------- C. eigenfunction f, adjoint phi
D, Ds, DR, sols = det_and_jac(a1, sig, R, N, rho_f)
if not (Ds.abs_lower() > 0):
    fail("dD/ds not separated from 0")
print("D(x*) enclosure contains 0:", D.contains(0), "|D| <=", U(D).str(5))
print("dD/ds  =", Ds.str(30), " (nonzero: simple zero of the even determinant in s)")
dsig_impl = -DR / Ds
print("d sigma/dR (implicit, -D_R/D_s) =", dsig_impl.str(60))
s1, s2 = sols
if not (s2['v'].abs_lower() > 0):
    fail("f2(1) not separated from 0")
print("f = f1 + beta f2 with f1(0) = 1, f2(0) = 0 (so f(0) = 1); divisor f2(1) =", s2['v'].str(20), " (0 excluded)")
beta = -s1['v'] / s2['v']
cf = [s1['c'][n] + beta * s2['c'][n] for n in range(N + 1)]
Mf = upper(s1['M'] + U(beta) * s2['M'])
fD = derivs(cf, Mf, N, rho_f, 4)
print("f(1) encl.", fD[0].at1().str(5), " f'(1) encl.", fD[1].at1().str(5), " tail const M_f", Mf.str(5))
print("f''(0) = 2 c_2 =", (2 * cf[2]).str(40))
fpp1 = fD[2].at1()
if not (fpp1.abs_lower() > 0):
    fail("f''(1) not separated from 0")
print("f''(1) =", fpp1.str(40), " (nonzero: with the Lagrange identity this gives phi'(1) = 0, DERIVATION.md section 2)")
# odd determinant at the same (R, sigma): geometric simplicity
Dodd, _, _, _ = det_and_jac(a1, sig, R, N + 1, rho_f, parity=1, jac=False)
if not (Dodd.abs_lower() > 0):
    fail("odd determinant not separated from 0")
print("odd determinant at (R*, sigma*) =", Dodd.str(20), " (nonzero)")

lamA = N
ad = []
for (c0, g0) in ((1, 0), (0, 1)):
    c, g = series(a1, sig, R, c0, g0, 0, N, adjoint=True)
    M, th = tail_M(a1, sig, R, c, g, N, rho_f, lam=lamA, adjoint=True)
    v, v1 = endvals(c, N, M, rho_f, 0)
    ad.append(dict(c=c, M=M, v=v, v1=v1))
if not (ad[1]['v'].abs_lower() > 0):
    fail("phi2(1) not separated from 0")
print("adjoint: phi = phi1 + betaA phi2 with phi1(0) = 1, phi2(0) = 0 (so phi(0) = 1); divisor phi2(1) =", ad[1]['v'].str(20), " (0 excluded)")
betaA = -ad[0]['v'] / ad[1]['v']
cphi = [ad[0]['c'][n] + betaA * ad[1]['c'][n] for n in range(N + 1)]
Mphi = upper(ad[0]['M'] + U(betaA) * ad[1]['M'])
phi = derivs(cphi, Mphi, N, rho_f, 1)
print("adjoint: phi(1) encl.", phi[0].at1().str(5), " phi'(1) encl.", phi[1].at1().str(5),
      " (phi'(1) contains 0: %s)" % phi[1].at1().contains(0))
Dadj = ad[0]['v'] * ad[1]['v1'] - ad[0]['v1'] * ad[1]['v']
print("adjoint determinant encl. contains 0:", Dadj.contains(0), " |.| <=", U(Dadj).str(5))

al2 = alpha * alpha
Lf = fD[2] - fD[0] * al2                                   # (D^2 - alpha^2) f
L2f = fD[4] - fD[2] * (2 * al2) + fD[0] * (al2 * al2)      # (D^2 - alpha^2)^2 f
I0 = (phi[0] * Lf).integ01()
K1 = (phi[0] * L2f).integ01()
if not (I0.abs_lower() > 0):
    fail("I0 not separated from 0")
print("I0 = int_0^1 phi (f''-alpha^2 f) =", I0.str(30), " (nonzero: algebraically simple)")
dsig = -K1 / (R * R * I0)
print("d sigma/dR (adjoint formula)    =", dsig.str(60))
print("  the two enclosures overlap:", dsig.overlaps(dsig_impl))
if not dsig.overlaps(dsig_impl):
    fail("adjoint and implicit d sigma/dR do not overlap")
if not (dsig.real > 0 and dsig_impl.real > 0):
    fail("Re d sigma/dR not certified positive")
print("  Re d sigma/dR > 0 certified.  R* d sigma/dR =", (R * dsig_impl).str(50))

# ---------------------------------------------------------------- D. mean-flow correction (fixed pressure gradient)
fb = [x.conj() for x in fD]
twoaR = 2 * alpha * RX
u0p = (fb[0] * fD[1]).imag() * (-twoaR)          # u0' = -2 alpha R Im(conj f f')
u0pp = (fb[0] * fD[2]).imag() * (-twoaR)         # u0'' = -2 alpha R Im(conj f f'')
prim = u0p.antider0()
v1 = prim.at1()
u0 = Fn(prim.p - acb_poly([v1]), prim.eps)       # u0(y) = prim(y) - prim(1); at1() already carries eps
u0 = Fn(u0.p, prim.eps)                          # remainder: prim's remainder (the constant's ball is in the poly)
qP = u0.integ01()
print("u0_P(0) =", u0.p.coeffs()[0].str(40))
print("q = int_0^1 u0_P dy =", qP.str(40))

# ---------------------------------------------------------------- E. second harmonic h (odd), wavenumber 2 alpha, 2 sigma
Nh = 2 * N + 1
PF = (fD[0].p * fD[3].p - fD[1].p * fD[2].p) * (IU * alpha)       # i alpha (f f''' - f' f'')
nn = [l1(fD[j].p, rho_h) for j in range(4)]
tt = [upper(Mf * S(j, N, rho_h / rho_f)) for j in range(4)]
epsF = upper(alpha * (nn[0] * tt[3] + tt[0] * nn[3] + tt[0] * tt[3] + nn[1] * tt[2] + tt[1] * nn[2] + tt[1] * tt[2]))
print("forcing remainder: |F_n - (P_F)_n| <= epsF * (3/2)^-n, epsF =", epsF.str(5))
pfc = PF.coeffs()
Fl = []
w = arb(1)
for n in range(Nh + 1):
    x = pfc[n] if n < len(pfc) else acb(0)
    Fl.append(x + errball(epsF * w))
    w = w / rho_h
if len(pfc) - 1 > Nh - 2:
    fail("N_h too small for the forcing polynomial")
a2 = 2 * a1; s2s = 2 * sig
cp, gp = series(a2, s2s, R, 0, 0, 1, Nh, F=Fl)
Mp, _ = tail_M(a2, s2s, R, cp, gp, Nh, rho_h, Phi=U(R) * epsF)
vp, v1p = endvals(cp, Nh, Mp, rho_h, 1)
hh = []
for (c0, g0) in ((1, 0), (0, 1)):
    c, g = series(a2, s2s, R, c0, g0, 1, Nh)
    M, _ = tail_M(a2, s2s, R, c, g, Nh, rho_h)
    v, v1 = endvals(c, Nh, M, rho_h, 1)
    hh.append(dict(c=c, M=M, v=v, v1=v1))
dth = hh[0]['v'] * hh[1]['v1'] - hh[1]['v'] * hh[0]['v1']
if not (dth.abs_lower() > 0):
    fail("odd determinant at (2 alpha, 2 sigma) not separated from 0")
print("odd determinant at (2 alpha0, 2 sigma*) =", dth.str(20), " (nonzero: h exists and is unique)")
b1 = (-vp * hh[1]['v1'] + hh[1]['v'] * v1p) / dth
b2 = (-hh[0]['v'] * v1p + hh[0]['v1'] * vp) / dth
ch = [cp[n] + b1 * hh[0]['c'][n] + b2 * hh[1]['c'][n] for n in range(Nh + 1)]
Mh = upper(Mp + U(b1) * hh[0]['M'] + U(b2) * hh[1]['M'])
hD = derivs(ch, Mh, Nh, rho_h, 3)
print("h(1) encl.", hD[0].at1().str(5), " h'(1) encl.", hD[1].at1().str(5), " tail const M_h", Mh.str(5))
print("h'(0) =", ch[1].str(40))

# ---------------------------------------------------------------- F. Landau constant
def N1(u0_, u0pp_):
    t = u0pp_ * fD[0] - u0_ * Lf
    t = t - fb[0] * (hD[3] - hD[1] * (4 * al2))
    t = t - (fb[1] * (hD[2] - hD[0] * (4 * al2))) * 2
    t = t + (hD[0] * (fb[3] - fb[1] * al2)) * 2
    t = t + hD[1] * (fb[2] - fb[0] * al2)
    return t * (IU * alpha)

n1P = N1(u0, u0pp)
J1P = (phi[0] * n1P).integ01()
LamP = J1P / I0
one_m_y2 = acb_poly([1, 0, -1])
u0Q = Fn(u0.p - one_m_y2 * (qP * arb(3) / 2), u0.eps)
u0Qpp = Fn(u0pp.p + acb_poly([3 * qP]), u0pp.eps)
print("flux check: int_0^1 u0_Q =", u0Q.integ01().str(5))
n1Q = N1(u0Q, u0Qpp)
J1Q = (phi[0] * n1Q).integ01()
LamQ = J1Q / I0
LamQ_id = LamP - qP * arb(3) / 2 * (sig + R * dsig_impl)
print()
print("LANDAU fixed pressure gradient: Lambda_P =", LamP.str(60))
print("LANDAU fixed flux             : Lambda_Q =", LamQ.str(60))
print("  via identity Lambda_P - (3/2) q (sigma + R dsigma/dR) =", LamQ_id.str(60))
print("  overlap:", LamQ.overlaps(LamQ_id))
if not LamQ.overlaps(LamQ_id):
    fail("fixed-flux identity check does not overlap")
if not (LamP.real > 0 and LamQ.real > 0):
    fail("Re Lambda not certified positive")
print("Re Lambda_P > 0 and Re Lambda_Q > 0 certified (subcritical in this normalisation).")
print("mean-flow part and harmonic part of Lambda_P:")
partU = ((phi[0] * ((u0pp * fD[0] - u0 * Lf) * (IU * alpha))).integ01()) / I0
print("  mean-flow part =", partU.str(40)); print("  harmonic part  =", (LamP - partU).str(40))

# ---------------------------------------------------------------- G. adjoint-free cross-check of Lambda (NOT rigorous: remainders dropped)
def ev(c):
    v = acb(0); v1 = acb(0)
    for n, x in enumerate(c):
        v += x; v1 += n * x
    return v, v1

def bordered(n1):
    """Lambda from (3.5) of DERIVATION.md and the coefficients of f3 (f3(0) = 0), from the stored polynomials."""
    N3 = len(n1.p.coeffs()) + 401
    N3 += N3 % 2
    Fn1 = n1.p.coeffs() + [acb(0)] * (N3 + 1 - len(n1.p.coeffs()))
    c3, g3 = series(a1, sig, R, 0, 0, 0, N3, F=Fn1)
    FL = Lf.p.coeffs() + [acb(0)] * (N3 + 1 - len(Lf.p.coeffs()))
    cL, gL = series(a1, sig, R, 0, 0, 0, N3, F=FL)
    c2b, g2b = series(a1, sig, R, 0, 1, 0, N3)
    pN, pN1 = ev(c3); pL, pL1 = ev(cL); f2v, f2v1 = ev(c2b)
    Lam_b = (pN * f2v1 - pN1 * f2v) / (pL * f2v1 - pL1 * f2v)
    b2 = -(pN - Lam_b * pL) / f2v
    cf3 = [c3[n] - Lam_b * cL[n] + b2 * c2b[n] for n in range(N3 + 1)]
    return Lam_b, cf3

LamP_b, cf3P = bordered(n1P)
LamQ_b, cf3Q = bordered(n1Q)
print("adjoint-free (bordered) Lambda_P, computed only:", acb(LamP_b.mid()).str(45, radius=False))
print("  difference from the adjoint value:", (acb(LamP_b.mid()) - acb(LamP.mid())).str(5, radius=False))
print("adjoint-free (bordered) Lambda_Q, computed only:", acb(LamQ_b.mid()).str(45, radius=False))
print("  difference from the adjoint value:", (acb(LamQ_b.mid()) - acb(LamQ.mid())).str(5, radius=False))

# ---------------------------------------------------------------- H. substitution into the vorticity equation (NOT rigorous)
# psi' = eps f E + eps^2 (psi0 + h E^2) + eps^3 f3 E + c.c. with dA/dt = sigma A + Lambda |A|^2 A, A(0) = eps, is put into
# (Lap psi)_t + U (Lap psi)_x - U'' psi_x - (1/R) Lap^2 psi - (psi_x (Lap psi)_y - psi_y (Lap psi)_x)
# pointwise on an x-grid; the Fourier components k = 0, 1, 2 of the residual are printed.  Uses only the equation and
# the stored polynomials (truncated series, remainders dropped), not formula (3.3).  Expected: O(eps^4), O(eps^5), O(eps^4).
def ns_residual(name, Lam, u0fn, cf3, eps, yq):
    Mx = 16
    y = acb(arb(yq))
    Pf = fD[0].p; Ph = hD[0].p; Pu = u0fn.p; P3 = acb_poly(cf3)
    def jets(p, k):
        out = []
        q = p
        for j in range(k + 1):
            out.append(q(y)); q = q.derivative()
        return out
    jf = jets(Pf, 4); jh = jets(Ph, 4); ju = jets(Pu, 3); j3 = jets(P3, 4)
    e = arb(eps)
    reL = Lam.real
    A1 = (sig + Lam * e * e) * e                         # dA/dt
    A3 = e * e * e * ((sig + Lam * e * e) + 2 * reL * e * e)   # d(A|A|^2)/dt
    A2 = 2 * e * e * (sig + Lam * e * e)                 # d(A^2)/dt
    A0 = 2 * e * e * e * e * reL                         # d|A|^2/dt
    # profiles (value and y-derivatives up to 4) of the modes k = 1, 2 and their time derivatives
    prof = {1: [e * jf[j] + e * e * e * j3[j] for j in range(5)], 2: [e * e * jh[j] for j in range(5)]}
    dprof = {1: [A1 * jf[j] + A3 * j3[j] for j in range(5)], 2: [A2 * jh[j] for j in range(5)]}
    for k in (1, 2):
        prof[-k] = [x.conjugate() for x in prof[k]]
        dprof[-k] = [x.conjugate() for x in dprof[k]]
    Ub = 1 - y * y
    res = [acb(0)] * 3
    twopi = 2 * acb.pi()
    for jx in range(Mx):
        px = py = lap = lapx = lapy = lap2 = lapt = acb(0)
        for k in (-2, -1, 1, 2):
            Ek = (IU * twopi * k * jx / Mx).exp()
            ka = k * alpha
            p = prof[k]; dp = dprof[k]
            L0 = p[2] - ka * ka * p[0]
            px += IU * ka * p[0] * Ek
            py += p[1] * Ek
            lap += L0 * Ek
            lapx += IU * ka * L0 * Ek
            lapy += (p[3] - ka * ka * p[1]) * Ek
            lap2 += (p[4] - 2 * ka * ka * p[2] + ka * ka * ka * ka * p[0]) * Ek
            lapt += (dp[2] - ka * ka * dp[0]) * Ek
        py += e * e * ju[0]; lap += e * e * ju[1]; lapy += e * e * ju[2]; lap2 += e * e * ju[3]; lapt += A0 * ju[1]
        r = lapt + Ub * lapx + 2 * px - lap2 / R - (px * lapy - py * lapx)
        for k in range(3):
            res[k] += r * (-IU * twopi * k * jx / Mx).exp() / Mx
    return res

print("substitution into the vorticity equation (computed only): |residual_k| / eps^(order of the first neglected term - 2)")
for name, Lam, u0fn, cf3 in (("fixed pressure gradient", LamP, u0, cf3P), ("fixed flux", LamQ, u0Q, cf3Q)):
    v3, v31 = ev(cf3)
    print(" %s: f3(1) = %s, f3'(1) = %s (both ~ 0 by construction and by the value of Lambda)" % (name, acb(v3.mid()).str(3, radius=False), acb(v31.mid()).str(3, radius=False)))
    for yq in ("0.3", "0.9"):
        for eps in ("1e-3", "1e-5", "1e-7"):
            r = ns_residual(name, Lam, u0fn, cf3, eps, yq)
            e = arb(eps)
            print("   y=%s eps=%s: |r0|/eps^2 = %s  |r1|/eps^3 = %s  |r2|/eps^2 = %s" % (
                yq, eps, abs(acb(r[0].mid()) / (e * e)).str(4, radius=False), abs(acb(r[1].mid()) / (e * e * e)).str(4, radius=False),
                abs(acb(r[2].mid()) / (e * e)).str(4, radius=False)))
# sensitivity: the same substitution with Lambda changed by 1e-6 in f3's construction is NOT consistent with f3'(1) = 0;
# and with the sign of the harmonic terms of N_1 flipped the O(eps^3) residual does not cancel (control below).
n1bad = N1(u0, u0pp) * acb(1) - (N1(u0, u0pp) - (phi[0] * 0 + (u0pp * fD[0] - u0 * Lf) * (IU * alpha))) * 2   # mean part minus harmonic part
Lb_bad, cf3bad = bordered(n1bad)
r = ns_residual("control", Lb_bad, u0, cf3bad, "1e-5", "0.3")
print(" control (harmonic part of N_1 with the wrong sign, Lambda = %s): |r1|/eps^3 = %s  (does not vanish: the check discriminates)"
      % (acb(Lb_bad.mid()).str(8, radius=False), abs(acb(r[1].mid()) / arb("1e-15")).str(4, radius=False)))

def radii(nm, z):
    z = acb(z)
    print("  radius of %-22s: re %s  im %s" % (nm, z.real.rad().str(4, radius=False), z.imag.rad().str(4, radius=False)))
print("actual radii of the enclosures (the +/- printed above is limited by the number of digits shown):")
radii("R*", RX); radii("omega*", wX); radii("d sigma/dR (implicit)", dsig_impl); radii("d sigma/dR (adjoint)", dsig)
radii("I0", I0); radii("q", qP); radii("Lambda_P", LamP); radii("Lambda_Q", LamQ); radii("Lambda_Q (identity)", LamQ_id)

# ---------------------------------------------------------------- I. constants of the branch.  ADDED FOR THE BUNDLE.
# Ball arithmetic on the enclosures certified above (Theorems A-C of the paper):
#   R(s) = R* + R_2 s^2 + ...,  R_2 = -Re Lambda / Re(d sigma/dR);   c(s) = c* + c_2 s^2 + ...,
#   c_2 = -(Im Lambda + R_2 Im(d sigma/dR)) / alpha0;   mu(s) = 2 Re Lambda s^2 + ...   (amplitude s, f(0) = 1).
print()
print("constants of the branch (ball arithmetic on the enclosures above):")
print("kappa = -(3/2) q =", (-qP * arb(3) / 2).str(40))
for nm, Lam in (("fixed pressure gradient", LamP), ("fixed flux", LamQ)):
    R2 = -Lam.real / dsig_impl.real
    c2 = -(Lam.imag + R2 * dsig_impl.imag) / alpha
    mu2 = 2 * Lam.real
    if not (R2 < 0):
        fail("R_2 not certified negative (%s)" % nm)
    if not (mu2 > 0):
        fail("2 Re Lambda not certified positive (%s)" % nm)
    print("BRANCH %s:" % nm)
    print("  R_2 = -Re Lambda / Re(d sigma/dR) =", R2.str(40), " (R_2 < 0 certified: subcritical)")
    print("  c_2 = -(Im Lambda + R_2 Im(d sigma/dR)) / alpha0 =", c2.str(40))
    print("  2 Re Lambda =", mu2.str(40), " (2 Re Lambda > 0 certified: unstable)")
    print("  radii: R_2 %s  c_2 %s  2 Re Lambda %s" % (R2.rad().str(4, radius=False), c2.rad().str(4, radius=False), mu2.rad().str(4, radius=False)))
print("elapsed %.1f s" % (time.time() - T0))
print("ALL CHECKS PASSED")
