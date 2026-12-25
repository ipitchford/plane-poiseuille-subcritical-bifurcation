"""Newton + Krawczyk enclosure of the neutral point (R*, omega*) at alpha0 (same algorithm as landau_cert.py)."""
from flint import arb, acb, ctx, fmpq
from osseries import *


def neutral_point(N, rho, qlist, verbose=True):
    prec = ctx.prec
    alpha = arb(fmpq(10205474, 10**7))
    a1 = acb(alpha)
    R0 = arb("5772.2218"); w0 = arb("0.269426")
    for it in range(40):
        D, Ds, DR, _ = det_and_jac(a1, -IU * w0, acb(R0), N, rho)
        Dw = -IU * Ds
        j11, j12, j21, j22 = DR.real, Dw.real, DR.imag, Dw.imag
        dt = j11 * j22 - j12 * j21
        dR = -(j22 * D.real - j12 * D.imag) / dt
        dw = -(-j21 * D.real + j11 * D.imag) / dt
        R0 = arb((R0 + dR).mid()); w0 = arb((w0 + dw).mid())
        if it > 3 and not (abs(dR.mid()) > arb(2) ** (-(prec - 300))):
            break
    D0, Ds0, DR0, _ = det_and_jac(a1, -IU * w0, acb(R0), N, rho)
    Dw0 = -IU * Ds0
    m11, m12, m21, m22 = [arb(x.mid()) for x in (DR0.real, Dw0.real, DR0.imag, Dw0.imag)]
    dtm = arb((m11 * m22 - m12 * m21).mid())
    Y = [[arb((m22 / dtm).mid()), arb((-m12 / dtm).mid())], [arb((-m21 / dtm).mid()), arb((m11 / dtm).mid())]]
    YF = [Y[0][0] * D0.real + Y[0][1] * D0.imag, Y[1][0] * D0.real + Y[1][1] * D0.imag]
    best = None
    for q in qlist:
        rR = arb(2) ** (-q) * 4096
        rw = arb(2) ** (-q)
        RX = arb(R0.mid(), rR.upper()); wX = arb(w0.mid(), rw.upper())
        D, Ds, DR, _ = det_and_jac(a1, -IU * acb(wX), acb(RX), N, rho)
        Dw = -IU * Ds
        J = [[DR.real, Dw.real], [DR.imag, Dw.imag]]
        ok = all(x.is_finite() for row in J for x in row)
        if ok:
            C = [[(1 if i == j else 0) - (Y[i][0] * J[0][j] + Y[i][1] * J[1][j]) for j in range(2)] for i in range(2)]
            bR = arb(0, rR.upper()); bw = arb(0, rw.upper())
            E = [-YF[i] + C[i][0] * bR + C[i][1] * bw for i in range(2)]
            ok = bool(U(E[0]) < rR) and bool(U(E[1]) < rw)
        if verbose:
            print("Krawczyk q=%d: %s" % (q, "PASS" if ok else "no decision"))
        if ok:
            best = (q, E)
    if best is None:
        fail("Krawczyk test did not pass for any box")
    q, E = best
    RX = R0 + E[0]; wX = w0 + E[1]
    if verbose:
        print("enclosure from q=%d: rad R* <= %s, rad omega* <= %s" % (q, RX.rad().str(5), wX.rad().str(5)))
        print("R*     =", RX.str(60)); print("omega* =", wX.str(60))
    return alpha, RX, wX
