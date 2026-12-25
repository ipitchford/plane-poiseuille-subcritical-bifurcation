# Subcritical bifurcation of travelling waves from plane Poiseuille flow: a computer-assisted proof at a fixed wavenumber and at a local minimum of the neutral curve

Two-dimensional plane Poiseuille flow (`U = 1 − y²` between walls at `y = ±1`) loses linear stability
at a Reynolds number close to 5772. Whether small travelling waves bifurcate below or above that
threshold depends on the sign of the real part of one complex number, the Landau constant `Λ`.
Numerical calculations since the 1960s give the subcritical sign. This package contains the paper
(`paper/poiseuille-subcritical.pdf`, 36 pages) and the programs that prove the sign with ball
arithmetic and power series with proved tail bounds.

Assurance: AI-assisted; internally checked by a line-by-line reading, an adversarial review by a second
model, an independent re-derivation with a second implementation, and a direct non-rigorous computation
of the waves; not peer reviewed; not formalised. In more detail (Section 13 of the paper): the proofs of
Theorems A–C had one adversarial review by a second model; the certificate at `α0` has a second,
separately written implementation whose digits agree with the first; the programs for the local minimum
of the neutral curve (`ppf_nose_cert.py`, `ppf_jets.py`) had one adversarial reading by a second model
and no line-by-line review, and "a second implementation agrees" does not apply to them. The whole paper
then had one further adversarial reading by a second model; its points were checked against the
programs before the text was revised.

## Results

| Paper | Statement | How it is established |
|---|---|---|
| Theorems A, B, C (Sections 4–7) | At a neutral point where the critical Orr–Sommerfeld eigenvalue is algebraically simple (S1), no harmonic is resonant (S2) and the eigenvalue crosses transversally (S3), a real-analytic branch of travelling waves of the same period bifurcates, unique up to translation among nearby solutions other than the laminar flow, with `R(s) = R* + R2 s² + O(s⁴)`, `R2 = −Re Λ / Re σ_R`. If `Re Λ > 0`, each non-zero small wave has a positive real eigenvalue `2 Re Λ s² + O(s⁴)`; if also `Re σ_R > 0`, the branch is subcritical. Fixed pressure gradient (PG) and fixed flux (FL), with an exact relation between the two constants. | Proved in full in the paper. A theorem of classical type (Joseph–Sattinger 1972, Iooss 1972); no novelty is claimed for it. |
| Theorem D (Section 9) | At `α0 = 10205474/10⁷`, S1–S3 hold, `Re σ_R > 0` and `Re Λ > 0` in both closures: `R2 = −17644980.195…` (PG), `−18398835.459…` (FL). | Computer-assisted proof; two separately written implementations (sharing the ball-arithmetic library) agree. |
| Theorem E (Section 10) | The neutral curve of the Tollmien–Schlichting eigenvalue has a unique non-degenerate minimum on an explicit interval of width `3.5·10⁻⁵¹²`, hence a local minimum of the neutral curve, at `α_c = 1.02054744928533350624946…`, `R_c = 5772.22181620969823713375856640…`; S1–S3 hold, `Re σ_R > 0` and `Re Λ > 0` at every neutral point over that interval; at the local minimum `Λ_PG = 29.68782061320760… − 143.76235656209801… i`, `R2 = −17644998.913…` (PG), `−18398854.284…` (FL). | Computer-assisted proof; one implementation, built on the second implementation of Theorem D. |
| Section 10.4 | The same conclusions at `α = 1` and `α = 21/20`. | Computer-assisted proof (second implementation). |
| Table 5 (Section 12) | The certified constants against the values printed by Hagan and Priede (2013) and the values quoted there. | Arithmetic on the certified enclosures, conditional on the conversion to their notation stated in Section 12. |
| Section 11 | Travelling waves computed directly by Newton's method lie on the certified parabola. | Floating point; an illustration, not part of any proof. |

Not claimed: nonlinear instability; any stability statement; the rest of the spectrum; other periods
and three-dimensional disturbances (beyond the remark that the unstable eigenfunction remains
admissible there); global continuation of the branch; anything at wavenumbers other than the certified
ones; that `R_c` is the critical Reynolds number of the flow (that is the subject of two recent studies
whose proofs were not checked here); anything about the mean mode `k = 0` beyond what Theorems A–C use.
The arithmetic library (Arb, through python-flint 0.9.0) and the Python interpreter are trusted.

## Checking the results

Requirements: Python 3.13 with python-flint 0.9.0, SymPy, mpmath, NumPy and SciPy (versions in
`ENVIRONMENT.md`). Then, from this folder:

```
PYTHON=/path/to/python ./verify.sh quick     # 11 runs, about 3 minutes on the reference machine
PYTHON=/path/to/python ./verify.sh full      # 20 runs, about 7 minutes
```

`verify.sh` copies each program folder into a fresh work folder (`VERIFY_WORKDIR`, or a new folder
from `mktemp`), runs every program as `$PYTHON -E -s -O`, one at a time and single-threaded, and
compares each output with the reference output in `<folder>/expected/` by `verify_compare.py`. Nothing
in the package is modified. Before the runs, `verify_compare.py --selftest` checks the comparison rules
on 28 synthetic and altered cases; among them, a threshold or parameter moved by one unit in its last
digit, and a flipped verdict, must each be reported as a mismatch. The exit status is 0 if every run
matches, 1 on a mismatch and 2 on a setup error.

Comparison rules (`verify_compare.py`): timing lines are ignored; every other line must be present in
the same order with identical labels, verdicts and failure messages; in certificates and negative
controls every number (thresholds, parameters, counts, radii, enclosures) must be textually identical;
in the floating-point illustrations decimals may differ by one unit in the last printed digit or a
relative `10⁻³`. Each certificate must end with exit status 0 and print no failure line; each negative
control must stop with its expected non-zero status and failure message.

Negative controls (each must fail, and does):

| Run | What is altered | Expected outcome |
|---|---|---|
| `nc_landau_N600`, `nc_landau_N100` | primary certificate with too small a truncation | exit 1, "tail lemma (ii) fails" |
| `nc_landau_shiftR` | primary certificate with the centre of the Krawczyk boxes displaced in `R` by `10⁻³⁰` | exit 1, "Krawczyk test did not pass for any box" |
| `nc1_hardened_N100` | second implementation with truncation 100 | exit 2, "tail lemma hypothesis theta > 1/4" |
| `nc2_hardened_alpha` | second implementation with the Reynolds interval of `α0` used at `α = 10205475/10⁷` | exit 2, sign at the right end not certified |
| `nc3_nose_offset` | the interval of Theorem E displaced by three half-widths | exit 2, "end a: sign of Re d sigma/d alpha not certified" |

No program uses `assert` or `__debug__`; every check is an explicit test that ends the program with a
non-zero exit status, so the programs behave identically with and without `-O` (the replays use `-O`).

Receipts: `replay/quick.txt` and `replay/full.txt` are the packaged quick and full replays on the
final bytes of every program, reference output and comparison rule in this package (PASS 11/11 in
179 s and PASS 20/20 in 432 s, 25 December 2026). The two lines that print the divisors in
`landau_cert.py` (see "Notes on the programs") were added before these replays; the reference outputs
of the two `landau_cert.py` certificates gained exactly those two lines.

## Notes on the programs

Names used in comments and printed lines, and where the paper treats them:

| Name in the code | Meaning |
|---|---|
| `p2-independent` (headers in `certificate/`) | the working name of the primary certificate |
| `p3-neutral-curve`, "the scout", "the scout's certificate / file / line / procedure" (`second_implementation/`) | the second implementation: `ppf_neutral_hardened.py` is a copy of an earlier certificate in which every `assert` was replaced by an explicit check with exit status 2. Its 59 printed lines at `α0` are identical to those recorded for the earlier file (compared for this package, timing lines aside). The earlier file named in its header is not part of this package |
| "DERIVATION.md section 2" (one printed line of `landau_cert.py`) | Lemma 3.6(i) (`f''(1) ≠ 0` and the Lagrange identity) |
| "DERIVATION.md (3.3)", "(3.5)" (comments in `landau_cert.py`) | the cubic forcing whose pairing gives `J1` in (5.5); an adjoint-free formula for `Λ` that the program evaluates as a computed cross-check only |
| "DERIVATION.md section 5" (`osseries.py`) | Lemma 8.1 (Lemma T) |
| "the lemma in the scout's NOTES.md (section 3)" (`ppf_neutral_hardened.py`) | Lemma 8.2 (majorant lemma) and Corollary 8.3 (W1, W3) |
| "NOTES.md section 2" (`ppf_neutral_hardened.py`, `d sigma/d alpha`) | the adjoint formula for `σ_α` in the proof of Theorem E (Section 10.2) |
| "NOTES.md, section 3" (`ppf_nose_cert.py`), "section 3.5" (`ppf_jets.py`) | the proof of Theorem E, Section 10.2 (same step numbers); step 4 (Taylor jets and Cauchy's inequality) |
| "(6.5)" (output of `landau_formula_check.py`), "(8.3)" (its header comment) | equation (5.5) (`J1`) and the closure identity (7.3) |

Points to know when reading `ppf_nose_cert.py` and `ppf_neutral_hardened.py`:

- The headings of steps 1 and 1b say "for all (alpha, R) in [a, b] x J". For `k = 1` (odd sector) and
  `k = 2, …, 74` the determinant statements do hold on the whole box. For `k ≥ 75` the energy bound
  shows that no eigenvalue at wavenumber `kα` has a non-negative real part, which excludes `kσ` only
  where `Re σ = 0`, that is on the neutral graph `R = R*(α)`. That is all hypothesis S2 requires (remark
  in Section 10.2).
- In `run()` of `ppf_neutral_hardened.py` the early-exit test of the (non-rigorous) Newton iteration for
  the eigenvalue compares a double with `2.0 ** (-PREC // 2 - 40)`, which is `0.0` at 4000 bits; the loop
  therefore always runs its nine iterations. Its result is only a centre; the box that follows is
  certified by the interval Newton test.
- The line `<f*, M f> = … ; nonzero (simple eigenvalue): True` is printed before the odd-sector
  determinant at `σ` is checked (in `other_modes`, `k = 1`). Algebraic simplicity needs both (Lemma 3.5);
  the program stops with exit status 2 if the later check fails.
- `rec()` bounds `ρ_N = R/((N+2)(N+1))` by `(R/…).upper()`, the upper end of the ball, which bounds
  `|ρ_N|` because `R > 0`.
- Normalisation `f(0) = 1` (Section 8.8 of the paper). Both implementations write the eigenfunction as
  `f1 + b f2` with `f1(0) = 1`, `f2(0) = 0`, so `f(0) = 1` holds by construction once `b = −f1(1)/f2(1)`
  is defined. `landau_cert.py` checks that the ball for `f2(1)` excludes 0 before dividing, and prints it
  (line 25 of `landau_p3000_N1400.out`); it does the same for the adjoint divisor `phi2(1)` (line 30).
  `ppf_neutral_hardened.py` makes the same checks (`phi2(1)` and `psi2(1)`, exit status 2 if either ball
  contains 0) without printing the divisors.

## Contents

| File | Role |
|---|---|
| `paper/poiseuille-subcritical.pdf`, `paper/*.tex` | the paper and its LaTeX source (main file `poiseuille-subcritical.tex`) |
| `certificate/landau_cert.py`, `osseries.py`, `neutral.py` | primary certificate at `α0`: neutral point, simplicity, adjoint, `Λ` in both closures, `R2`, `c2` (Sections 8–9) |
| `certificate/nonres_cert.py` | primary certificate of non-resonance at `α0`: `k = 2, …, 62` by determinants, `k ≥ 63` by the energy bound |
| `second_implementation/ppf_neutral_hardened.py` | second implementation at a fixed wavenumber (`α0`, `1`, `21/20`) |
| `second_implementation/ppf_nose_cert.py`, `ppf_jets.py` | the certificate for the local minimum of the neutral curve (Theorem E) |
| `second_implementation/compare_nose_runs.py` | checks that the three runs for Theorem E give overlapping enclosures |
| `symbolic/landau_formula_check.py` | exact SymPy check of the coefficients of the nonlinearity and of the closure identity |
| `nonrigorous/float_wave_check.py`, `closure_identity_check.py`, `collocation_crosscheck.py` | floating-point illustrations (Section 11); not part of any proof |
| `<folder>/expected/` | reference outputs |
| `verify.sh`, `verify_runs.txt`, `verify_compare.py` | replay and comparison |
| `replay/` | receipts of the packaged replays |
| `README.md`, `AI_INDEX.md`, `CLAIM_BINDING.md`, `ENVIRONMENT.md`, `STATUS.md`, `PROVENANCE.md` | documentation |
| `CITATION.cff`, `.zenodo.json` | citation and archive metadata |
| `LICENSE`, `licences/FONTS.txt`, `licences/OFL-1.1.txt` | licences |
| `REPLAY_RECEIPT.md` | receipt of the publisher's replay of the frozen package (`./verify.sh full`, PASS 20/20) |
| `RESEARCH_GATES.json` | record of the prior-work searches, the sources read, the triage of every limitation and the re-screen before release |
| `requirements.txt` | the pinned versions of the Python packages |
| `.github/workflows/verify.yml` | research CI: installs `requirements.txt`, checks `SHA256SUMS` and runs `./verify.sh quick` on a clean export at every push |
| `MANIFEST.sha256` | checksums of every file except itself and `SHA256SUMS` |
| `SHA256SUMS` | checksums of every other file |

## Licences

Everything in this package except the licence text in `licences/` is dedicated to the public domain
under CC0-1.0 (`LICENSE`), the programs included: the paper and its source, the documentation, the
reference outputs, the replay receipts and the programs (the `.py` files and `verify.sh`). The fonts
embedded in the PDF keep their own licences, listed in `licences/FONTS.txt`: the Type 1 Computer Modern
fonts and the AMS fonts MSAM, MSBM and Euler Fraktur, which the American Mathematical Society
distributes under the SIL Open Font License 1.1 (`licences/OFL-1.1.txt`). Cited works keep their own
rights; none is included.

## Citation

Anonymous (2026). *Subcritical bifurcation of travelling waves from plane Poiseuille flow: a
computer-assisted proof at a fixed wavenumber and at a local minimum of the neutral curve.* Evidence Press.
Version 0.1.0-candidate (unrefereed). Zenodo. doi:[10.5281/zenodo.25627938](https://doi.org/10.5281/zenodo.25627938) (all versions: doi:[10.5281/zenodo.25627937](https://doi.org/10.5281/zenodo.25627937)).
Repository: https://github.com/ipitchford/plane-poiseuille-subcritical-bifurcation.
