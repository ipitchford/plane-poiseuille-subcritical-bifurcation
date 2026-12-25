#!/usr/bin/env python
"""Consistency of several runs of ppf_nose_cert.py, from their out/nose_summary_<tag>.json files, in exact rational
arithmetic (Python fractions; every number used is a dyadic rational stored exactly in the summaries).

Why the runs must agree.  Let X be a run whose [a,b] and J lie inside those of a run Y, and whose box B_X lies in the
square S_Y of run Y.  For alpha in [a,b]_X and R in J_X the eigenvalue of run X is a zero of the even determinant in
B_X, hence in S_Y, hence it is the eigenvalue of run Y (uniqueness in S_Y).  So the neutral point of run X is a neutral
point of the branch of run Y in J_Y, i.e. R*_X = R*_Y on [a,b]_X; the minimiser of run X is a critical point of R*_Y
in [a,b]_Y, and run Y has exactly one: the two runs enclose the same alpha_c and the same R_c.  Checked here, for the
given order of tags (narrowest first):
  [a,b]_X inside [a,b]_Y;  J_X inside J_Y;  B_X inside S_Y;
  the two enclosures of R_c intersect;  the enclosure of R_c from X lies in J_Y;
  the Landau constants and derivatives agree to the digits printed (reported; compared as strings).
Exit status 1 if one of the exact checks fails.
usage: compare_nose_runs.py TAG_NARROWEST ... TAG_WIDEST
"""
import json, os, re, sys
from fractions import Fraction as Fr

def sci(x):
    """a Fraction in scientific notation without floating-point underflow"""
    if x == 0: return "0"
    x = abs(x); e = len(str(x.numerator)) - len(str(x.denominator))
    m = float(x / Fr(10) ** e)
    while m >= 10: m /= 10; e += 1
    while m < 1: m *= 10; e -= 1
    return "%.4fe%+d" % (m, e)

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "out")
tags = sys.argv[1:]
runs = []
for t in tags:
    d = json.load(open(os.path.join(OUT, "nose_summary_%s.json" % t)))
    nA, MA, nR, MR = int(d["n_alpha"]), d["M_alpha"], int(d["n_R"]), d["M_R"]
    d["a"] = Fr(nA - 2**64, 2**MA); d["b"] = Fr(nA + 2**64, 2**MA)
    d["Jlo"] = Fr(nR, 2**MR) - Fr(1, 2**d["E_rho"]); d["Jhi"] = Fr(nR, 2**MR) + Fr(1, 2**d["E_rho"])
    ex = d["exact"]
    def val(key):
        m, e = int(ex[key][0]), int(ex[key][1])
        return Fr(m) * Fr(2) ** e
    d["Rclo"], d["Rchi"] = val("R_c_lower"), val("R_c_upper")
    d["B"] = (val("B_re_lower"), val("B_re_upper"), val("B_im_lower"), val("B_im_upper"))
    om = Fr(int(ex["n_omega"]), 2 ** ex["M_omega"]); rS = Fr(1, 2 ** ex["E_S"])
    d["S"] = (-rS, rS, om - rS, om + rS)
    d["tag"] = t; runs.append(d)
    print("%-5s N = %d, prec = %d: b - a = 2^%d, |J| = 2^%d, S half-width 2^-%d, K = %d, length of the R_c enclosure %s"
          % (t, d["N"], d["prec"], 1 - d["E_delta"], 1 - d["E_rho"], ex["E_S"], d["K"], sci(d["Rchi"] - d["Rclo"])))
bad = 0
for x, y in zip(runs, runs[1:]):
    n1 = y["a"] <= x["a"] and x["b"] <= y["b"]; n2 = y["Jlo"] <= x["Jlo"] and x["Jhi"] <= y["Jhi"]
    Bx, Sy = x["B"], y["S"]
    n5 = Sy[0] <= Bx[0] and Bx[1] <= Sy[1] and Sy[2] <= Bx[2] and Bx[3] <= Sy[3]
    n3 = max(x["Rclo"], y["Rclo"]) <= min(x["Rchi"], y["Rchi"])
    n4 = y["Jlo"] <= x["Rclo"] and x["Rchi"] <= y["Jhi"]
    n6 = y["Rclo"] <= x["Rclo"] and x["Rchi"] <= y["Rchi"]
    print("%s inside %s:  [a,b] nested: %s;  J nested: %s;  B(%s) inside S(%s): %s;  R_c enclosures intersect: %s;  R_c(%s) inside J(%s): %s"
          % (x["tag"], y["tag"], n1, n2, x["tag"], y["tag"], n5, n3, x["tag"], y["tag"], n4))
    print("    (information, not a requirement) R_c enclosure of %s inside that of %s: %s;  |alpha_hat difference| = %s;  distance of the midpoints of the R_c enclosures = %s"
          % (x["tag"], y["tag"], n6, sci((x["a"] + x["b"]) / 2 - (y["a"] + y["b"]) / 2), sci((x["Rclo"] + x["Rchi"]) / 2 - (y["Rclo"] + y["Rchi"]) / 2)))
    bad += (not n1) + (not n2) + (not n3) + (not n4) + (not n5)
def digits(s): return [m[:32] for m in re.findall(r"-?\d+\.\d+", s)[0:3:2]]
for key in ("Lambda_pressure", "Lambda_flux", "dsigma_dR", "d2R_dalpha2"):
    vals = [digits(d[key]) if d[key] else None for d in runs]
    print(key, ": identical to the 30 digits printed in all runs:", all(v == vals[0] for v in vals), vals[0])
print("RESULT:", "consistent" if bad == 0 else "%d check(s) failed" % bad)
sys.exit(0 if bad == 0 else 1)
