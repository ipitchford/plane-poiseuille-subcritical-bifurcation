#!/usr/bin/env python
"""Float sanity check (NOT a proof, nothing here is certified) for Theorems A-C of the paper.

Plane Poiseuille flow U = 1 - y^2, wavenumber alpha0 = 1.0205474, double precision, Chebyshev collocation in y
(clamped functions written as (1 - y^2) q with q(+-1) = 0), Fourier modes k = 0..K in xi = x - c t.

Part 1 (formula): discrete neutral point R*_N, eigenfunction f (f(0) = 1), left eigenvector, sigma_R, second
        harmonic h, mean flow u0, Landau constant Lambda by the formula of Section 5 of the paper, for
        both closures; R_2 = -Re Lambda / Re sigma_R and c_2.
Part 2 (direct): Newton solve of the travelling-wave equations F(w, R, c) = 0 with phi_1(0) = s (real), unknowns
        (phi_1..phi_K, u0, 1/R, c [, K]); (R(s) - R*_N)/s^2 and (c(s) - c*_N)/s^2 compared with R_2, c_2 of Part 1.
        The Newton residual never uses the Landau formula, the adjoint or the left eigenvector.
Part 3 (stability): generalised eigenvalues of the linearisation about the computed wave (pencil (A_s, M)) nearest 0,
        compared with 0 and 2 s^2 Re Lambda.
usage: float_wave_check.py N K     (N even)
Exit status 0 if the script ran to the end; it makes no pass/fail claim.
"""
import sys, time
import numpy as np
import scipy.linalg as sla

N = int(sys.argv[1]) if len(sys.argv) > 1 else 80
K = int(sys.argv[2]) if len(sys.argv) > 2 else 3
if N % 2 != 0:
    print("N must be even"); sys.exit(2)
al = 1.0205474
t0 = time.process_time()

def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2.0, np.ones(N - 1), 2.0]) * (-1.0) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(D.sum(axis=1))
    return D, x

def clencurt(N):
    th = np.pi * np.arange(N + 1) / N
    w = np.zeros(N + 1); ii = np.arange(1, N); v = np.ones(N - 1)
    w[0] = w[N] = 1.0 / (N * N - 1)
    for k in range(1, N // 2):
        v -= 2.0 * np.cos(2 * k * th[ii]) / (4 * k * k - 1)
    v -= np.cos(N * th[ii]) / (N * N - 1)
    w[ii] = 2.0 * v / N
    return w

D, xf = cheb(N)
D2f = D @ D; D3f = D2f @ D; D4f = D3f @ D
x = xf[1:N]; n = N - 1
S = np.diag(1.0 / (1.0 - x ** 2))
I_ = np.eye(n)
def inner(Mx): return Mx[1:N, 1:N]
D1c = (np.diag(1 - x ** 2) @ inner(D) - 2 * np.diag(x)) @ S
D2c = (np.diag(1 - x ** 2) @ inner(D2f) - 4 * np.diag(x) @ inner(D) - 2 * I_) @ S
D3c = (np.diag(1 - x ** 2) @ inner(D3f) - 6 * np.diag(x) @ inner(D2f) - 6 * inner(D)) @ S
D4c = (np.diag(1 - x ** 2) @ inner(D4f) - 8 * np.diag(x) @ inner(D3f) - 12 * inner(D2f)) @ S
D2d = inner(D2f)                       # second derivative with Dirichlet conditions (mean flow)
U = 1.0 - x ** 2
wq = clencurt(N)[1:N]                  # quadrature weights at interior points (integrand vanishes at the walls)
i0 = N // 2 - 1                        # interior index of y = 0

def Mk(k):  a = k * al; return D2c - a * a * I_
def M2k(k): a = k * al; return D4c - 2 * a * a * D2c + a ** 4 * I_
def Lk(k, R):
    a = k * al
    return M2k(k) / R - 1j * a * (U[:, None] * Mk(k)) - 2j * a * I_
def Ladj(k, R):                        # continuous adjoint, collocated: (1/R) M^2 g + i a U M g - 4 i a y g'
    a = k * al
    return M2k(k) / R + 1j * a * (U[:, None] * Mk(k)) - 4j * a * (x[:, None] * D1c)

def lead(R):
    ev, vl, vr = sla.eig(Lk(1, R), Mk(1), left=True, right=True)
    ok = np.isfinite(ev) & (np.abs(ev) < 5)
    idx = np.where(ok)[0]; j = idx[np.argmax(ev[idx].real)]
    return ev[j], vr[:, j], vl[:, j]

# ---------------------------------------------------------------- Part 1
Ra, Rb = 5772.0, 5772.5
sa, sb = lead(Ra)[0].real, lead(Rb)[0].real
for it in range(40):
    Rn = Rb - sb * (Rb - Ra) / (sb - sa)
    Ra, sa = Rb, sb
    Rb, sb = Rn, lead(Rn)[0].real
    if abs(Rb - Ra) < 1e-9: break
Rs = Rb
sig, f, v = lead(Rs)
f = f / f[i0]
om = sig.imag; cs = -om / al
print(f"N = {N}, K = {K}, alpha = {al}")
print(f"[1] discrete neutral point R*_N = {Rs:.9f}   (certified R* = 5772.2218162099678)")
print(f"    sigma = {sig.real:.3e} + {sig.imag:.12f} i   (certified omega* = -0.26942477356114686), c*_N = {cs:.12f}")
g = Mk(1) @ f; fp = D1c @ f; gp = (D3c - al * al * D1c) @ f
den = np.vdot(v, g)                                           # v^H M f  (discrete analogue of <f*, M f>)
sigR = -(1.0 / Rs ** 2) * np.vdot(v, M2k(1) @ f) / den
dR = 1.0
sigR_fd = (lead(Rs + dR)[0] - lead(Rs - dR)[0]) / (2 * dR)
print(f"    sigma_R (left-eigenvector formula) = {sigR.real:.9e} + {sigR.imag:.9e} i")
print(f"    sigma_R (finite difference in R)   = {sigR_fd.real:.9e} + {sigR_fd.imag:.9e} i")
print( "    certified d sigma/dR               = 1.682506621e-06 + 8.112776446e-06 i")
# continuous adjoint eigenfunction (collocated) and quadrature pairing, as a second route to the same numbers
eva, vra = sla.eig(Ladj(1, Rs), Mk(1))
ja = np.argmin(np.abs(eva - np.conj(sig)))
fs = vra[:, ja]
def pair(a_, b_): return np.sum(wq * np.conj(a_) * b_)
den_c = pair(fs, g)
print(f"    adjoint eigenvalue - conj(sigma) = {abs(eva[ja] - np.conj(sig)):.2e}")
F2 = -1j * al * (fp * g - f * gp)
h = np.linalg.solve(2 * sig * Mk(2) - Lk(2, Rs), F2)
m2 = Mk(2) @ h; m2p = (D3c - 4 * al * al * D1c) @ h; hp = D1c @ h
rs = -2 * al * np.imag(np.conj(f) * g)
u_part = np.linalg.solve(D2d, Rs * rs)
u_one = np.linalg.solve(D2d, Rs * np.ones(n))                 # = (R/2)(y^2 - 1)
Kflux = -np.sum(wq * u_part) / np.sum(wq * u_one)
J2 = 1j * al * (2 * np.conj(fp) * m2 + np.conj(f) * m2p - hp * np.conj(g) - 2 * h * np.conj(gp))
res1 = {}
for name, Kc in (("pg", 0.0), ("flux", Kflux)):
    u0 = u_part + Kc * u_one
    u0pp = Rs * (rs + Kc)
    J1 = 1j * al * (u0 * g - f * u0pp) + J2
    Lam = -np.vdot(v, J1) / den
    Lam_c = -pair(fs, J1) / den_c
    R2 = -Lam.real / sigR.real
    c2 = -(Lam.imag + sigR.imag * R2) / al
    res1[name] = dict(Lam=Lam, R2=R2, c2=c2, u0=u0, K=Kc)
    print(f"[1] {name:4s}: Lambda (left eigenvector)        = {Lam.real:.9f} {Lam.imag:+.9f} i")
    print(f"          Lambda (adjoint ODE + quadrature) = {Lam_c.real:.9f} {Lam_c.imag:+.9f} i")
    print(f"          R_2 = -Re Lambda/Re sigma_R = {R2:.6f},   c_2 = {c2:.6f},   int u0 dy = {np.sum(wq * u0):.6f},  K = {Kc:.9f}")
print("    certified: Lambda_pg = 29.687796013188 -143.762321664251 i, Lambda_flux = 30.956162486461 -172.833482315351 i")
print("    certified: R_2 pg = -17644980.195136, flux = -18398835.459136")
kap = -0.75 * np.sum(wq * res1['pg']['u0'])
ident = res1['flux']['Lam'] - res1['pg']['Lam'] - kap * (Rs * sigR + sig)
print(f"[1] identity Lambda_flux - Lambda_pg = kappa (R* sigma_R + sigma*), kappa = -(3/4) int u0_pg = {kap:.6f}: defect {abs(ident):.2e}")
print(f"    R_2 flux - R_2 pg = {res1['flux']['R2'] - res1['pg']['R2']:.4f} ;  (3/4) R* int u0_pg = {0.75 * Rs * np.sum(wq * res1['pg']['u0']):.4f}")

# ---------------------------------------------------------------- Part 2
A4 = [None] + [M2k(k) for k in range(1, K + 1)]
Mm = [None] + [Mk(k) for k in range(1, K + 1)]
D3m = [None] + [D3c - (k * al) ** 2 * D1c for k in range(1, K + 1)]

def unpack(xv, flux):
    ph = [None]
    for k in range(1, K + 1):
        b = 2 * n * (k - 1)
        ph.append(xv[b:b + n] + 1j * xv[b + n:b + 2 * n])
    b = 2 * n * K
    u0 = xv[b:b + n]; nu = xv[b + n]; c = xv[b + n + 1]
    Kp = xv[b + n + 2] if flux else 0.0
    return ph, u0, nu, c, Kp

def residual(xv, s, flux):
    ph, u0, nu, c, Kp = unpack(xv, flux)
    m = [None] + [Mm[k] @ ph[k] for k in range(1, K + 1)]
    php = [None] + [D1c @ ph[k] for k in range(1, K + 1)]
    mp = [None] + [D3m[k] @ ph[k] for k in range(1, K + 1)]
    def get(lst, p): return lst[p] if p > 0 else np.conj(lst[-p])
    u0pp = D2d @ u0
    out = []
    for k in range(1, K + 1):
        a = k * al
        r = nu * (A4[k] @ ph[k]) - 1j * a * (U + u0 - c) * m[k] + 1j * a * (-2.0 + u0pp) * ph[k]
        Jk = np.zeros(n, dtype=complex)
        for p in range(-K, K + 1):
            q = k - p
            if p == 0 or q == 0 or abs(q) > K: continue
            Jk += get(php, p) * (1j * q * al) * get(m, q) - (1j * p * al) * get(ph, p) * get(mp, q)
        r = r - Jk
        out += [r.real, r.imag]
    r0 = nu * u0pp - Kp
    for p in range(1, K + 1):
        r0 = r0 + 2 * p * al * np.imag(np.conj(ph[p]) * m[p])
    out.append(r0)
    out.append(np.array([ph[1][i0].real - s, ph[1][i0].imag]))
    if flux: out.append(np.array([np.sum(wq * u0)]))
    return np.concatenate(out)

def jacobian(xv, s, flux):
    nx = xv.size; J = np.zeros((nx, nx)); e = np.zeros(nx)
    for j in range(nx):                 # the residual is a quadratic polynomial: central differences are exact
        e[j] = 1.0
        J[:, j] = (residual(xv + e, s, flux) - residual(xv - e, s, flux)) / 2.0
        e[j] = 0.0
    return J

def wave(s, flux):
    r1 = res1['flux' if flux else 'pg']
    parts = []
    for k in range(1, K + 1):
        z = s * f if k == 1 else (s * s * h if k == 2 else np.zeros(n, dtype=complex))
        parts += [z.real, z.imag]
    parts.append(s * s * r1['u0'])
    parts.append(np.array([1.0 / (Rs + r1['R2'] * s * s), cs + r1['c2'] * s * s]))
    if flux: parts.append(np.array([s * s * r1['K']]))
    xv = np.concatenate(parts)
    hist = []
    for it in range(12):
        r = residual(xv, s, flux)
        J = jacobian(xv, s, flux)
        dx = np.linalg.solve(J, -r)
        xv = xv + dx
        hist.append((np.linalg.norm(r), np.linalg.norm(dx)))
        if np.linalg.norm(dx) < 1e-11 * (1 + np.linalg.norm(xv)) and it >= 2: break
    return xv, hist, J

print("[2] Newton travelling waves; amplitude s = phi_1(0) (f(0) = 1). Columns: s^2, R(s), (R - R*_N)/s^2, (c - c*_N)/s^2, Newton steps, last |residual|, last |dx|")
tab = {}
for flux in (False, True):
    name = 'flux' if flux else 'pg'
    rows = []
    for s2 in (2.5e-7, 5e-7, 1e-6, 2e-6, 4e-6):
        s = np.sqrt(s2)
        xv, hist, J = wave(s, flux)
        ph, u0, nu, c, Kp = unpack(xv, flux)
        Rw = 1.0 / nu
        rows.append((s2, Rw, (Rw - Rs) / s2, (c - cs) / s2, xv, J))
        print(f"    {name:4s} {s2:.2e}  R = {Rw:.6f}  {(Rw - Rs) / s2:16.3f}  {(c - cs) / s2:12.5f}   {len(hist)}  {hist[-1][0]:.1e}  {hist[-1][1]:.1e}")
    # Richardson in s^2 on the last two and on the first two pairs
    for (a_, b_) in ((rows[0], rows[1]), (rows[2], rows[3]), (rows[3], rows[4])):
        ex = (b_[0] * a_[2] - a_[0] * b_[2]) / (b_[0] - a_[0])
        exc = (b_[0] * a_[3] - a_[0] * b_[3]) / (b_[0] - a_[0])
        print(f"         extrapolated to s = 0 from s^2 = {a_[0]:.1e}, {b_[0]:.1e}:  R_2 ~ {ex:.3f},  c_2 ~ {exc:.5f}")
    print(f"         formula (Part 1): R_2 = {res1[name]['R2']:.3f}, c_2 = {res1[name]['c2']:.5f}")
    tab[name] = rows

# ---------------------------------------------------------------- Part 3
print("[3] eigenvalues of the linearisation about the wave nearest 0 (pencil (A_s, M)); prediction: 0 and 2 s^2 Re Lambda")
nw = 2 * n * K + n
Mass = np.zeros((nw, nw))
for k in range(1, K + 1):
    b = 2 * n * (k - 1)
    Mass[b:b + n, b:b + n] = Mm[k]; Mass[b + n:b + 2 * n, b + n:b + 2 * n] = Mm[k]
Mass[2 * n * K:, 2 * n * K:] = np.eye(n)
for name in ('pg', 'flux'):
    for row in (tab[name][2], tab[name][4]):
        s2, J = row[0], row[5]
        if name == 'pg':
            Aw = J[:nw, :nw]; Mw = Mass
        else:                                   # unknowns (w, K), rows (equations, flux constraint); K has no mass
            idx = list(range(nw)) + [nw + 2]
            rowsi = list(range(nw)) + [nw + 2]
            Aw = J[np.ix_(rowsi, idx)]
            Mw = np.zeros((nw + 1, nw + 1)); Mw[:nw, :nw] = Mass
        ev = sla.eig(Aw, Mw, right=False)
        ev = ev[np.isfinite(ev)]
        near = ev[np.argsort(np.abs(ev))[:4]]
        pred = 2 * s2 * res1[name]['Lam'].real
        print(f"    {name:4s} s^2 = {s2:.1e}: four eigenvalues nearest 0: " + ", ".join(f"{z.real:+.4e}{z.imag:+.1e}i" for z in near) + f" ; 2 s^2 Re Lambda = {pred:.4e}")
        print(f"         largest real part in the computed spectrum: {ev.real.max():+.4e}")
print(f"CPU seconds: {time.process_time() - t0:.1f}")
