"""p2-independent: non-resonance.  For k = 2..KMAX certify that k*sigma* is not an eigenvalue of the
Orr-Sommerfeld problem at wavenumber k*alpha0, R = R* (even and odd determinants enclosed away from 0),
and check the analytic bound for k > KMAX:  (k alpha0)^2 > R*/sqrt(2)  =>  every eigenvalue has Re sigma < 0.
Usage: python nonres_cert.py [prec_bits]
"""
import sys, time
from flint import arb, acb, ctx
from osseries import *
from neutral import neutral_point

prec = int(sys.argv[1]) if len(sys.argv) > 1 else 4000
ctx.prec = prec
T0 = time.time()
alpha, RX, wX = neutral_point(1400, arb(5) / 2, (200, 800, 1600, prec - 1500))
R = acb(RX); sig = -IU * acb(wX)
# analytic bound: smallest k with (k alpha0)^2 > R*/sqrt(2)
kk = 2
while not ((kk * alpha) * (kk * alpha) > RX / arb(2).sqrt()):
    kk += 1
    if kk > 1000:
        fail("analytic bound not reached")
KMAX = kk - 1
print("analytic bound: (k alpha0)^2 > R*/sqrt(2) certified for k = %d (hence for all k >= %d); R*/sqrt2 = %s, (%d alpha0)^2 = %s"
      % (kk, kk, (RX / arb(2).sqrt()).str(12), kk, ((kk * alpha) * (kk * alpha)).str(12)))
rho = arb(5) / 4
worst = None
for k in range(2, KMAX + 1):
    a = acb(k * alpha); s = k * sig
    Nk = 1400 + 60 * k
    Nk += Nk % 2
    De, _, _, se = det_and_jac(a, s, R, Nk, rho, parity=0, jac=False)
    Do, _, _, so = det_and_jac(a, s, R, Nk + 1, rho, parity=1, jac=False)
    for nm, Dd, ss in (("even", De, se), ("odd", Do, so)):
        lo = Dd.abs_lower()
        if not (lo > 0):
            fail("k=%d %s determinant not separated from 0: %s" % (k, nm, Dd.str(10)))
        # relative size against the product of entries (cancellation measure)
        scale = U(ss[0]['v']) * U(ss[1]['v1']) + U(ss[0]['v1']) * U(ss[1]['v'])
        rel = lo / scale
        relrad = U(acb(Dd.real.rad(), Dd.imag.rad())) / lo
        print("k=%2d %-4s N=%d |D| >= %s  |D|/(sum of |products|) >= %s  rad/|D| <= %s"
              % (k, nm, Nk, lo.str(8, radius=False), rel.str(5, radius=False), relrad.str(3, radius=False)))
    sys.stdout.flush()
print("non-resonance certified for k = 2..%d (even and odd), and for k >= %d by the analytic bound" % (KMAX, kk))
print("elapsed %.1f s" % (time.time() - T0))
print("ALL CHECKS PASSED")
