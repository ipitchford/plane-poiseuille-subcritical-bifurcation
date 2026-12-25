#!/usr/bin/env python
"""Consistency check (floating point with 60 digits, NOT a certificate) of the closure identity of the paper (Proposition 7.2):
    Lambda_flux - Lambda_pg = kappa (R* sigma_R + i omega*),   kappa real,
using only numbers printed in second_implementation/expected/hardened_alpha0.out (printed digits, radii ignored).
The real part defines kappa; the imaginary part is then a prediction.  Also c_2 from the formula of Theorem A."""
from mpmath import mp, mpf, mpc
mp.dps = 60
Rs   = mpf("5772.221816209967797800146577069484811027594173281734930757311613326616")
om   = mpf("-0.2694247735611468619755157078712055004673")
sR   = mpc(mpf("1.682506621422605193128391e-6"), mpf("8.112776445730832102000851e-6"))
Lpg  = mpc(mpf("29.6877960131877291218761868549"), mpf("-143.762321664250712956540544546"))
Lfl  = mpc(mpf("30.9561624864605510586762253088"), mpf("-172.833482315351196052321139478"))
al   = mpf(10205474) / mpf(10**7)
d = Lfl - Lpg
kap = d.real / (Rs * sR.real)
pred_im = kap * (Rs * sR.imag + om)
print("kappa (from real parts)            =", mp.nstr(kap, 25))
print("Im(Lambda_flux - Lambda_pg) printed =", mp.nstr(d.imag, 25))
print("kappa (R* Im sigma_R + omega*)      =", mp.nstr(pred_im, 25))
print("relative difference                 =", mp.nstr(abs(pred_im - d.imag) / abs(d.imag), 5))
print("int u0_pg dy = -(4/3) kappa         =", mp.nstr(-4 * kap / 3, 20))
for name, L in (("pg", Lpg), ("flux", Lfl)):
    R2 = -L.real / sR.real
    c2 = -(L.imag + sR.imag * R2) / al
    print(f"{name:4s}: R_2 = {mp.nstr(R2, 22)}   c_2 = {mp.nstr(c2, 22)}   2 Re Lambda = {mp.nstr(2 * L.real, 22)}")
print("R_2 flux - R_2 pg =", mp.nstr(-(Lfl.real - Lpg.real) / sR.real, 20), "; -R* kappa =", mp.nstr(-Rs * kap, 20))
