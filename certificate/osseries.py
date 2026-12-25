"""Power-series solver with proved tail bounds for the Orr-Sommerfeld problem of plane Poiseuille flow
U = 1 - y^2 on [-1,1].  Written independently for p2-independent (2026-12-25).  Ball arithmetic: python-flint.

Equation solved by series() (a = wavenumber, s = temporal eigenvalue, g = f'' - a^2 f):

  direct :  (1/R)(D^2-a^2)^2 f - (s + i a (1-y^2)) (D^2-a^2) f - 2 i a f = -F
  adjoint:  (1/R)(D^2-a^2)^2 f - (s + i a (1-y^2)) (D^2-a^2) f + 4 i a y f' = 0

Coefficient recurrences (f = sum c_n y^n, g = sum g_n y^n, d = (n+2)(n+1), A = a^2 + R (s + i a)):
  c_{n+2} = (g_n + a^2 c_n)/d
  g_{n+2} = (A g_n - i a R g_{n-2} + m_n c_n - R F_n)/d,   m_n = 2 i a R (direct),  -4 i a R n (adjoint)

Tail lemma T (proved in DERIVATION.md section 5), used by tail_M().
No assert statements: every failed check calls fail() -> exit status 1.
"""
import sys
from flint import arb, acb, acb_poly, ctx

IU = acb(0, 1)


def fail(msg):
    print("FAIL: " + msg)
    sys.stdout.flush()
    sys.exit(1)


def U(x):
    """Rigorous upper bound of |x| (arb or acb) as an exact arb."""
    u = x.abs_upper()
    if not u.is_finite():
        fail("non-finite upper bound")
    return u


def upper(x):
    """Upper end point of a real ball, as an exact arb; exits if not finite."""
    u = arb(x).upper()
    if not u.is_finite():
        fail("non-finite upper end point")
    return u


def errball(e):
    """Complex ball centred at 0 containing the disc of radius e (e >= 0 an arb)."""
    eu = upper(e)
    b = arb(0, eu)
    return acb(b, b)


def series(a, s, R, c0, g0, parity, N, F=None, adjoint=False):
    """Return lists c, g of length N+1 (entries of the other parity are 0)."""
    if (N - parity) % 2 != 0:
        fail("N must have the parity of the series")
    z = acb(0)
    c = [z] * (N + 1)
    g = [z] * (N + 1)
    c[parity] = acb(c0)
    g[parity] = acb(g0)
    a2 = a * a
    A = a2 + R * (s + IU * a)
    iaR = IU * a * R
    for n in range(parity, N - 1, 2):
        d = (n + 2) * (n + 1)
        c[n + 2] = (g[n] + a2 * c[n]) / d
        t = A * g[n]
        if n >= 2:
            t -= iaR * g[n - 2]
        if adjoint:
            t -= 4 * n * iaR * c[n]
        else:
            t += 2 * iaR * c[n]
        if F is not None:
            t -= R * F[n]
        g[n + 2] = t / d
    return c, g


def tail_M(a, s, R, c, g, N, rho, lam=1, adjoint=False, Phi=None):
    """Lemma T: returns an exact arb M with |c_n| rho^n <= M and |g_n| rho^n <= lam*M for all n >= N
    (n of the series' parity), also |g_{N-2}| rho^(N-2) <= lam*M.
    Phi must satisfy R |F_n| rho^n <= Phi for all n >= N (Phi=None means F = 0 for n >= N)."""
    rho = arb(rho)
    lam = arb(lam)
    d = arb((N + 2) * (N + 1))
    A = a * a + R * (s + IU * a)
    aR = U(a) * U(R)
    r2 = rho * rho
    # (i)  rho^2 (lam + a^2) <= (n+2)(n+1) for n >= N   (left side constant, right side increasing)
    if not (upper(r2 * (lam + U(a) * U(a))) < d):
        fail("tail lemma (i) fails at N=%d" % N)
    mu = 4 * N * aR if adjoint else 2 * aR
    lhs = r2 * (U(A) + aR * r2) + r2 * mu / lam
    theta = upper(lhs / d)
    if not (theta < arb(9) / 10):
        fail("tail lemma (ii) fails at N=%d: theta=%s" % (N, theta.str(6)))
    if adjoint:
        # monotonicity of theta*(n+2)(n+1) - 4 rho^2 a R n / lam in n >= N
        if not (lam * theta * (4 * N + 10) > upper(8 * r2 * aR)):
            fail("tail lemma (ii) monotonicity fails (adjoint) at N=%d" % N)
    rN = rho ** N
    M = U(c[N]) * rN + U(g[N]) * rN / lam + U(g[N - 2]) * rN / (r2 * lam)
    if Phi is not None:
        M = M + r2 * upper(Phi) / (lam * (1 - theta) * d)
    return upper(M), theta


def S(j, N, t):
    """Upper bound of sum_{n >= N+2, step 2} n^j t^n for 0 < t < 1 (arb), as an exact arb."""
    t = arb(t)
    q = upper((1 + arb(2) / (N + 2)) ** j * t * t)
    if not (q < arb(99) / 100):
        fail("tail sum ratio too close to 1")
    return upper(arb(N + 2) ** j * t ** (N + 2) / (1 - q))


def l1(p, r=None):
    """Upper bound of sum |p_n| r^n (r >= 1 exact arb or None for r = 1), exact arb."""
    tot = arb(0)
    cs = p.coeffs()
    if r is None:
        for x in cs:
            tot += U(x)
    else:
        w = arb(1)
        for x in cs:
            tot += U(x) * w
            w = w * r
    return upper(tot)


class Fn:
    """A function on [-1,1] given as f = poly + rem, where the power series rem has
    l^1 norm (sum of |coefficients|, i.e. radius 1) at most eps."""

    def __init__(self, poly, eps):
        self.p = poly
        self.eps = upper(eps)
        self._n = None

    def nrm(self):
        if self._n is None:
            self._n = l1(self.p)
        return self._n

    def __mul__(self, o):
        if isinstance(o, Fn):
            e = self.nrm() * o.eps + self.eps * o.nrm() + self.eps * o.eps
            return Fn(self.p * o.p, e)
        o = acb(o)
        return Fn(self.p * o, self.eps * U(o))

    __rmul__ = __mul__

    def __add__(self, o):
        return Fn(self.p + o.p, self.eps + o.eps)

    def __sub__(self, o):
        return Fn(self.p - o.p, self.eps + o.eps)

    def __neg__(self):
        return Fn(-self.p, self.eps)

    def conj(self):
        return Fn(acb_poly([x.conjugate() for x in self.p.coeffs()]), self.eps)

    def imag(self):
        return Fn(acb_poly([acb(x.imag) for x in self.p.coeffs()]), self.eps)

    def integ01(self):
        """Enclosure of int_0^1 f dy."""
        tot = acb(0)
        for n, x in enumerate(self.p.coeffs()):
            tot += x / (n + 1)
        return tot + errball(self.eps)

    def antider0(self):
        """Antiderivative vanishing at y = 0 (remainder norm does not increase)."""
        return Fn(self.p.integral(), self.eps)

    def at1(self):
        tot = acb(0)
        for x in self.p.coeffs():
            tot += x
        return tot + errball(self.eps)


def derivs(c, M, N, rho, jmax):
    """Fn objects for f, f', ..., f^(jmax) from coefficient list c (degree N) and tail constant M."""
    p = acb_poly(c)
    out = []
    t = 1 / arb(rho)
    for j in range(jmax + 1):
        out.append(Fn(p, M * S(j, N, t)))
        p = p.derivative()
    return out


def endvals(c, N, M, rho, parity):
    """Enclosures of f(1) and f'(1)."""
    v = acb(0)
    v1 = acb(0)
    for n in range(parity, N + 1, 2):
        v += c[n]
        v1 += n * c[n]
    t = 1 / arb(rho)
    return v + errball(M * S(0, N, t)), v1 + errball(M * S(1, N, t))


def det_and_jac(a, s, R, N, rho, parity=0, jac=True):
    """D = f1(1) f2'(1) - f1'(1) f2(1) for the two fundamental solutions of the given parity
    ((c,g) = (1,0) and (0,1) at the lowest index), with dD/ds and dD/dR (a, s independent of R).
    Returns D, D_s, D_R and the data of the two solutions."""
    sols = []
    for (c0, g0) in ((1, 0), (0, 1)):
        c, g = series(a, s, R, c0, g0, parity, N)
        M, th = tail_M(a, s, R, c, g, N, rho)
        v, v1 = endvals(c, N, M, rho, parity)
        rec = dict(c=c, g=g, M=M, v=v, v1=v1)
        if jac:
            # d/ds: forcing F = -g ; d/dR: F = -(1/R)[(s+ia) g_n - i a g_{n-2} + 2 i a c_n]
            Fs = [-x for x in g]
            FR = []
            for n in range(N + 1):
                t = (s + IU * a) * g[n] + 2 * IU * a * c[n]
                if n >= 2:
                    t -= IU * a * g[n - 2]
                FR.append(-t / R)
            cs, gs = series(a, s, R, 0, 0, parity, N, F=Fs)
            Ms, _ = tail_M(a, s, R, cs, gs, N, rho, Phi=U(R) * M)
            rr = arb(rho)
            cR, gR = series(a, s, R, 0, 0, parity, N, F=FR)
            MR, _ = tail_M(a, s, R, cR, gR, N, rho, Phi=(U(s + IU * a) + U(a) * rr * rr + 2 * U(a)) * M)
            rec['vs'], rec['v1s'] = endvals(cs, N, Ms, rho, parity)
            rec['vR'], rec['v1R'] = endvals(cR, N, MR, rho, parity)
        sols.append(rec)
    s1, s2 = sols
    D = s1['v'] * s2['v1'] - s1['v1'] * s2['v']
    if not jac:
        return D, None, None, sols
    Ds = s1['vs'] * s2['v1'] + s1['v'] * s2['v1s'] - s1['v1s'] * s2['v'] - s1['v1'] * s2['vs']
    DR = s1['vR'] * s2['v1'] + s1['v'] * s2['v1R'] - s1['v1R'] * s2['v'] - s1['v1'] * s2['vR']
    return D, Ds, DR, sols


def fmt(x, nd=50):
    return x.str(nd)
