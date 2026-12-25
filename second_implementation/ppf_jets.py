#!/usr/bin/env python
"""Second-order Taylor jets in (s, alpha, R) of the even boundary determinant D(s, alpha, R) at wavenumber alpha (k = 1),
with a Cauchy bound for the Taylor tail.  Used by ppf_nose_cert.py (step 5).  No assert statements.

Why this is rigorous (NOTES.md, section 3.5).
 * The Taylor coefficients c_n, d_n (n <= N) produced by the recurrence are POLYNOMIALS in (s, alpha, R):
       d_{n+2} = [ (alpha^2 + R (i alpha + s)) d_n - i alpha R d_{n-2} + 2 i alpha R c_n ] / ((n+2)(n+1)),
       c_{n+2} = (d_n + alpha^2 c_n) / ((n+2)(n+1)),
   which is the scout's direct recurrence multiplied through by R.  Running it in truncated Taylor arithmetic (class
   Jet: all monomials of total degree <= 2 in three variables) with ball inputs gives enclosures of the Taylor
   coefficients, at every point of the input box, of the partial sums P(s, alpha, R) = sum_{n <= N} c_n and
   sum_{n <= N} n c_n.
 * The remainders T = sum_{n > N} c_n and sum_{n > N} n c_n are entire in (s, alpha) and analytic in R != 0.  The
   tail lemma holds verbatim for complex a, R, beta, delta, e0 (its proof uses only moduli and the triangle
   inequality; rho_n is replaced by |rho_n|, the second hypothesis reads 2.45 |a|^2 <= |R| (|beta| + |delta|)).  So if
   the lemma's hypotheses are certified on a complex polydisc, |T| <= W there, and Cauchy's inequality gives, at every
   point p whose polydisc of polyradius r lies inside:   |Taylor coefficient of T of multi-index g at p| <= W / r^|g|.
"""
import ppf_neutral_hardened as H
from flint import arb, acb

I = acb(0, 1)
IDX = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (1, 1, 0), (1, 0, 1), (0, 2, 0), (0, 1, 1), (0, 0, 2)]
POS = {m: i for i, m in enumerate(IDX)}
PAIRS = [(i, j, POS[tuple(x + y for x, y in zip(IDX[i], IDX[j]))]) for i in range(10) for j in range(10) if sum(IDX[i]) + sum(IDX[j]) <= 2]

class Jet:
    """Taylor polynomial of total degree <= 2 in (s, alpha, R); c[i] is the coefficient of the monomial IDX[i]."""
    __slots__ = ("c",)
    def __init__(self, c): self.c = c
    @staticmethod
    def const(x): return Jet([acb(x)] + [acb(0)] * 9)
    @staticmethod
    def var(x, which):
        c = [acb(x)] + [acb(0)] * 9; c[1 + which] = acb(1); return Jet(c)
    def __add__(self, o): return Jet([x + y for x, y in zip(self.c, o.c)])
    def __sub__(self, o): return Jet([x - y for x, y in zip(self.c, o.c)])
    def __mul__(self, o):
        if isinstance(o, Jet):
            a = self.c; b = o.c; r = [acb(0)] * 10
            for i, j, k in PAIRS: r[k] = r[k] + a[i] * b[j]
            return Jet(r)
        return Jet([x * o for x in self.c])
    def div_int(self, n): return Jet([x / n for x in self.c])
    def get(self, *m): return self.c[POS[tuple(m)]]

def jet_partial_sums(s, al, R, N):
    """For the two even solutions (initial data (c_0, c_2) = (1, 0) and (0, 1)): jets of sum_{n<=N} c_n and of
    sum_{n<=N} n c_n.  s, al, R may be balls; the result encloses the Taylor coefficients at every point of the box."""
    if not (N % 2 == 0 and N >= 20): H.fail("jet_partial_sums: N must be even and >= 20")
    S = Jet.var(s, 0); A = Jet.var(al, 1); Rj = Jet.var(R, 2)
    A2 = A * A
    b1 = A2 + Rj * (A * I + S)          # R * beta
    AR = A * Rj
    b2 = AR * (-I)                      # R * delta
    b3 = AR * (2 * I)                   # R * e0
    out = []
    for init in ((1, 0), (0, 1)):
        c_n = Jet.const(init[0]); c_n2 = Jet.const(init[1])        # c_n, c_{n+2}
        d_n = c_n2 * 2 - A2 * c_n; d_prev = None                   # d_n, d_{n-2}
        val = c_n; der = Jet.const(0)
        n = 0
        while n + 2 <= N:
            t = b1 * d_n + b3 * c_n
            if d_prev is not None: t = t + b2 * d_prev
            d_next = t.div_int((n + 2) * (n + 1))                  # d_{n+2}
            c_n4 = (d_next + A2 * c_n2).div_int((n + 4) * (n + 3)) # c_{n+4}
            val = val + c_n2; der = der + c_n2 * (n + 2)           # index n + 2 <= N
            d_prev, d_n = d_n, d_next
            c_n, c_n2 = c_n2, c_n4
            n += 2
        out.append((val, der))
    return out

def tail_on_polydisc(s, al, R, N):
    """s, al, R: complex balls (acb).  Certifies the hypotheses of the tail lemma for every parameter value in them and
    returns, for the two even solutions, W with  sum_{n>N} (n+13)^3 m_n <= W  (so |sum_{n>N} c_n| and
    |sum_{n>N} n c_n| are <= W) on the whole set."""
    up = H.up
    a2 = al * al
    beta = a2 / R + I * al + s; delta = -I * al; e0 = 2 * I * al
    Ws = []
    for init in ((1, 0), (0, 1)):
        c = {0: acb(init[0]), 2: acb(init[1])}; d = {0: acb(init[1]) * 2 - a2 * acb(init[0])}
        n = 0
        while n + 2 <= N:
            rho = R / ((n + 2) * (n + 1))
            t = beta * d[n] + e0 * c[n]
            if n - 2 >= 0: t += delta * d[n - 2]
            d[n + 2] = rho * t
            c[n + 4] = (d[n + 2] + a2 * c[n + 2]) / ((n + 4) * (n + 3))
            n += 2
        mN = (up(d[N]) + up(d[N - 2]) + up(c[N]) * N * N / 2).upper()
        rhoN = (up(R) / ((N + 2) * (N + 1))).upper()
        theta = (rhoN * (up(beta) + up(delta) + up(e0) * 2 / (N * N))).upper()
        if (theta <= arb(1) / 4) is not True: H.fail("tail lemma on the polydisc: theta > 1/4")
        if (arb("2.45") * up(a2) <= abs(R).lower() * (abs(beta).lower() + abs(delta).lower())) is not True:
            H.fail("tail lemma on the polydisc: 2.45 |a|^2 <= |R| (|beta| + |delta|) not certified")
        if not (mN.is_finite() and theta.is_finite()): H.fail("tail data on the polydisc not finite")
        Ws.append(H.W3_hom((mN, theta, rhoN), N))
    return Ws

def det_jet(s, al, R, N, r_exp):
    """Jet (degree <= 2 in (s, alpha, R)) of the even determinant D = phi1(1) phi2'(1) - phi1'(1) phi2(1), enclosing the
    Taylor coefficients at every point of the box s x al x R (real balls for al and R, complex ball for s).
    The tail is bounded by Cauchy's inequality on polydiscs of polyradius r = 2^-r_exp."""
    r = arb(2) ** (-r_exp)
    for x in (s.real, s.imag, al, R):
        if (x.rad() < r) is not True: H.fail("det_jet: the box is not smaller than the Cauchy radius")
    # complex squares of half-width 2 r around the midpoints: they contain the disc of radius r around every point of the box
    r2 = 2 * r
    sc = acb(arb(s.real.mid(), r2), arb(s.imag.mid(), r2))
    alc = acb(arb(al.mid(), r2), arb(0, r2)); Rc = acb(arb(R.mid(), r2), arb(0, r2))
    Ws = tail_on_polydisc(sc, alc, Rc, N)
    parts = jet_partial_sums(s, al, R, N)
    full = []
    for (val, der), W in zip(parts, Ws):
        tail = [H.ballr((W / r ** sum(m)).upper()) for m in IDX]
        full.append((Jet([x + t for x, t in zip(val.c, tail)]), Jet([x + t for x, t in zip(der.c, tail)])))
    (v1, dv1), (v2, dv2) = full
    return v1 * dv2 - dv1 * v2, Ws

def implicit_second_order(D):
    """From the jet of D: first and second derivatives of the implicit function sigma(alpha, R), D(sigma, alpha, R) = 0."""
    Ds, Da, DR = D.get(1, 0, 0), D.get(0, 1, 0), D.get(0, 0, 1)
    Dss, Dsa, DsR = 2 * D.get(2, 0, 0), D.get(1, 1, 0), D.get(1, 0, 1)
    Daa, DaR, DRR = 2 * D.get(0, 2, 0), D.get(0, 1, 1), 2 * D.get(0, 0, 2)
    if Ds.contains(0): H.fail("D_s contains 0 on the box")
    sa = -Da / Ds; sR = -DR / Ds
    saa = -(Daa + 2 * Dsa * sa + Dss * sa * sa) / Ds
    saR = -(DaR + Dsa * sR + DsR * sa + Dss * sa * sR) / Ds
    sRR = -(DRR + 2 * DsR * sR + Dss * sR * sR) / Ds
    return dict(Ds=Ds, sa=sa, sR=sR, saa=saa, saR=saR, sRR=sRR)
