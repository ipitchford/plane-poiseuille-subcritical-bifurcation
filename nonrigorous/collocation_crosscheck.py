#!/usr/bin/env python
"""NOT a certificate.  An independent numerical cross-check of the nose values by a different discretisation, written
from scratch for this purpose: Chebyshev collocation of the Orr-Sommerfeld problem on [-1, 1] (no parity reduction,
clamped conditions built into the fourth-derivative matrix in the standard way), 256-bit arithmetic, inverse iteration
for the eigenvalue nearest to a shift.  Only the equation is shared with the power-series certificate:
     sigma (D^2 - a^2) f = (1/R)(D^2 - a^2)^2 f - i a U (D^2 - a^2) f - 2 i a f,   U = 1 - y^2,  f(+-1) = f'(+-1) = 0.
It prints sigma at (alpha_hat, R_hat) of the certificate, central differences in alpha and R, and the same at alpha = 1.
Ball radii are discarded (midpoints); the difference between two resolutions indicates the discretisation error.
usage: collocation_crosscheck.py [N1 N2 ...]
"""
import sys, time
from flint import arb, acb, arb_mat, acb_mat, ctx
ctx.prec = 256
I = acb(0, 1)

def cheb(N):
    x = [(arb.pi() * j / N).cos() for j in range(N + 1)]
    c = [(2 if j in (0, N) else 1) * (-1) ** j for j in range(N + 1)]
    D = [[arb(0)] * (N + 1) for _ in range(N + 1)]
    for i in range(N + 1):
        for j in range(N + 1):
            if i != j: D[i][j] = (arb(c[i]) / c[j] / (x[i] - x[j])).mid()
        D[i][i] = (-sum((D[i][j] for j in range(N + 1) if j != i), arb(0))).mid()
    return arb_mat(D), x

def mids(M): return arb_mat([[M[i, j].mid() for j in range(M.ncols())] for i in range(M.nrows())])

class OS:
    def __init__(self, N):
        self.N = N
        D, x = cheb(N); self.x = x
        D2 = mids(D * D); D3 = mids(D2 * D); D4 = mids(D3 * D)
        n = N - 1
        # clamped fourth derivative on the interior points: [(1-x^2) D^4 - 8 x D^3 - 12 D^2] applied to f/(1-x^2)
        self.D2 = [[D2[i + 1, j + 1] for j in range(n)] for i in range(n)]
        self.D4 = [[(((1 - x[i + 1] ** 2) * D4[i + 1, j + 1] - 8 * x[i + 1] * D3[i + 1, j + 1] - 12 * D2[i + 1, j + 1]) / (1 - x[j + 1] ** 2)).mid()
                    for j in range(n)] for i in range(n)]
        self.U = [1 - x[i + 1] ** 2 for i in range(n)]
    def eig(self, al, R, s0, iters=40):
        n = self.N - 1; al = arb(al); R = arb(R); a2 = al * al
        M = [[acb(self.D2[i][j]) - (a2 if i == j else 0) for j in range(n)] for i in range(n)]
        L = [[(acb(self.D4[i][j]) - 2 * a2 * self.D2[i][j] + (a2 * a2 if i == j else 0)) / R - I * al * self.U[i] * M[i][j] - (2 * I * al if i == j else 0)
              for j in range(n)] for i in range(n)]
        Mm = acb_mat(M); Lm = acb_mat(L)
        s = acb(s0); v = acb_mat([[acb((1 - self.x[i + 1] ** 2) ** 2)] for i in range(n)])
        for it in range(iters):
            A = acb_mat([[(Lm[i, j] - s * Mm[i, j]).mid() for j in range(n)] for i in range(n)])
            Mv = Mm * v
            try:
                w = A.solve(acb_mat([[Mv[i, 0].mid()] for i in range(n)]))
            except ZeroDivisionError:                            # shift equal to an eigenvalue to working precision: converged
                break
            k = max(range(n), key=lambda i: float(abs(w[i, 0]).mid()))
            mu = (w[k, 0] / v[k, 0]).mid()                       # (L - s M)^-1 M v ~ v / (sigma - s)
            v = acb_mat([[(w[i, 0] / w[k, 0]).mid()] for i in range(n)])
            ds = (1 / mu).mid(); s = (s + ds).mid()
            if float(abs(ds).mid()) < 1e-50: break
        return s

if __name__ == "__main__":
    t0 = time.process_time()
    Ns = [int(a) for a in sys.argv[1:]] or [96, 128]
    alh = arb("1.0205474492853335062494640066413477873020"); Rh = arb("5772.2218162096982371337585664017084430090")
    s_ref = acb(0, arb("-0.2694247924423013899083221100905047224145"))
    ha = arb("1e-8"); hR = arb("1e-4")
    for N in Ns:
        P = OS(N)
        s0 = P.eig(alh, Rh, s_ref)
        s_ap = P.eig(alh + ha, Rh, s0); s_am = P.eig(alh - ha, Rh, s0)
        s_Rp = P.eig(alh, Rh + hR, s0); s_Rm = P.eig(alh, Rh - hR, s0)
        sa = (s_ap - s_am) / (2 * ha); saa = (s_ap - 2 * s0 + s_am) / (ha * ha); sR = (s_Rp - s_Rm) / (2 * hR)
        print(f"N = {N} collocation points: at (alpha_hat, R_hat) of the certificate")
        print("   sigma                =", s0.real.str(12, radius=False), "+", s0.imag.str(30, radius=False), "i")
        print("   |sigma - i omega_cert| =", abs(s0 - s_ref).str(5, radius=False), "   (certificate: Re sigma = 0 at R*(alpha), Im sigma = -0.26942479244230138990832...)")
        print("   sigma_alpha (central difference, h = 1e-8) =", sa.real.str(12, radius=False), "+", sa.imag.str(20, radius=False), "i   (certificate: Re = 0 at the minimum, Im = -0.38309880576149492058...)")
        print("   Re sigma_alpha,alpha (second difference)    =", saa.real.str(15, radius=False), "  (certificate: -0.37342888959527780346...; the difference quotient itself has an O(h^2) error)")
        print("   sigma_R (central difference, h = 1e-4)      =", sR.real.str(15, radius=False), "+", sR.imag.str(15, radius=False), "i   (certificate: 1.68250623075713396e-6 + 8.11277707794957250e-6 i)")
        print("   -Re sigma_alpha,alpha / Re sigma_R          =", (-saa.real / sR.real).str(12, radius=False), "  (certificate: d^2R*/d alpha^2 = 221947.998033406...)")
        s1 = P.eig(arb(1), arb("5814.828757113110440806373607204547986"), acb(0, arb("-0.2612327414557")))
        print("   at alpha = 1, R = 5814.8287571131104408...: sigma =", s1.real.str(12, radius=False), "+", s1.imag.str(30, radius=False), "i   (certificate: Re = 0, Im = -0.26123274145570708849157995...)")
        print("   CPU seconds so far: %.1f" % (time.process_time() - t0), flush=True)
