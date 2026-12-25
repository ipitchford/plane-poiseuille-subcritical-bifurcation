# Exact symbolic check (SymPy) of Section 5 of the paper (the coefficient Lambda):
# the E_2, mean and E_1 coefficients of the nonlinearity, and the closure identity (8.3) at the level of J_1.
# No assert statements: failures are counted and the exit status is non-zero if any check fails.
import sys
import sympy as sp
y, xi, al = sp.symbols('y xi alpha', real=True)
A, Ab = sp.symbols('A Abar')            # A and its conjugate, treated as independent symbols
f, fb, h, hb, u0 = [sp.Function(n)(y) for n in ('f', 'fbar', 'h', 'hbar', 'u0')]
E = sp.exp(sp.I*al*xi)
lap = lambda p: sp.diff(p, xi, 2) + sp.diff(p, y, 2)
J = lambda p, w: sp.diff(p, y)*sp.diff(w, xi) - sp.diff(p, xi)*sp.diff(w, y)
phi1 = A*f*E + Ab*fb/E
phi2 = A**2*h*E**2 + Ab**2*hb/E**2
g  = sp.diff(f, y, 2) - al**2*f
gb = sp.diff(fb, y, 2) - al**2*fb
m  = sp.diff(h, y, 2) - 4*al**2*h
bad = 0
def check(name, expr):
    global bad
    z = sp.simplify(sp.expand(expr))
    ok = (z == 0)
    if not ok: bad += 1
    print(('[ok]   ' if ok else '[FAIL] ') + name + ('' if ok else '   residual: ' + str(z)))
def coef(expr, k, pa, pb):
    """coefficient of E^k A^pa Abar^pb in a polynomial expression in E, 1/E, A, Abar"""
    X = sp.Symbol('X')
    e = sp.expand(sp.expand(expr).subs(E, X))
    e = sp.expand(e * X**6)
    c = sp.Poly(e, X).coeff_monomial(X**(k + 6))
    return sp.Poly(sp.expand(c), A, Ab).coeff_monomial(A**pa*Ab**pb)
# quadratic order: N(zeta_A) = ( -P J(phi1, lap phi1), <phi1_xi lap phi1> )
J11 = sp.expand(J(phi1, lap(phi1)))
check('E_2 coefficient of J(phi1, lap phi1) = i alpha (f\' g - f g\')',
      coef(J11, 2, 2, 0) - sp.I*al*(sp.diff(f, y)*g - f*sp.diff(g, y)))
mean = coef(sp.expand(sp.diff(phi1, xi)*lap(phi1)), 0, 1, 1)
check('mean of phi1_xi lap phi1 = i alpha (f gbar - fbar g)   [= 2 alpha Im(conj f g) when fbar = conj f]',
      mean - sp.I*al*(f*gb - fb*g))
check('no E_1 component at quadratic order', coef(J11, 1, 2, 0) + coef(J11, 1, 1, 1) + coef(J11, 1, 0, 2))
# cubic order, E_1 A^2 Abar: N_ne = -u0 d_xi lap phi + u0'' d_xi phi - J(phi, lap phi), with u0 -> A Abar u0
phi = phi1 + phi2
U0 = A*Ab*u0
Nne = -U0*sp.diff(lap(phi), xi) + sp.diff(U0, y, 2)*sp.diff(phi, xi) - J(phi, lap(phi))
c1 = coef(sp.expand(Nne), 1, 2, 1)
J1 = sp.I*al*((u0*g - f*sp.diff(u0, y, 2)) + 2*sp.diff(fb, y)*m + fb*sp.diff(m, y)
              - sp.diff(h, y)*gb - 2*h*sp.diff(gb, y))
check('E_1 A^2 Abar coefficient of N = -J_1 with J_1 as in (6.5)', c1 + J1)
# closure identity at the level of J_1: replacing u0 by u0 + kappa U, U = 1 - y^2, adds i alpha kappa (U g + 2 f)
kap = sp.Symbol('kappa')
Ub = 1 - y**2
J1fl = J1.subs(u0, u0 + kap*Ub).doit()
check('J_1(u0 + kappa U) - J_1(u0) = i alpha kappa (U g + 2 f)', J1fl - J1 - sp.I*al*kap*(Ub*g + 2*f))
# Orr-Sommerfeld: (1/R) M^2 f - i a U M f - 2 i a f = sigma M f  =>  i a (U g + 2 f) = (1/R) M^2 f - sigma g
print('problems:', bad)
sys.exit(1 if bad else 0)
