# Claim binding

Each claim of the paper (`paper/poiseuille-subcritical.pdf`) that a program in this package checks,
with the run that checks it (`verify_runs.txt`) and the output lines that carry the decision. Reference
outputs are in `<folder>/expected/<run>.out`; line numbers below refer to those files.

Version 0.1.0-candidate, doi:10.5281/zenodo.25627938 (all versions: doi:10.5281/zenodo.25627937); repository https://github.com/ipitchford/plane-poiseuille-subcritical-bifurcation.

Three kinds of run:

- **cert**: a certificate in ball arithmetic (Arb through python-flint) or an exact symbolic check.
  Every decision is printed as `certified: True`, `nonzero: True`, `PASS` or `[ok]`; any failed
  decision ends the program with a non-zero exit status and a line starting with `FAIL` or containing
  `CERTIFICATE FAILURE`. A run passes only with exit status 0 and its final line (`ALL CHECKS PASSED`,
  `problems: 0`, `RESULT: consistent`).
- **control**: a negative control, which must stop with its expected exit status and failure message.
- **float**: a floating-point illustration. Evidence, not proof; no step of the paper depends on it.

The analytic parts of the paper (Theorems A–C, Sections 2–7; Lemmas 8.1, 8.2, 8.4 and Corollary 8.3) are proved in the text.
The programs check the hypotheses S1–S3 and N at specific points and enclose the constants; they do not
check the analytic arguments.

## Theorem D: the fixed wavenumber `α0 = 10205474/10⁷` (Section 9)

| Claim | Run | Output lines |
|---|---|---|
| neutral point `(R*, ω*)` exists and is unique in a box (Krawczyk, Section 8.7) | `landau_p3000_N1400` | 12–17 `Krawczyk box: … : PASS (unique zero in box)` |
| S1: simple zero of the even determinant; odd determinant non-zero; `⟨f*, M₁f⟩ ≠ 0` (Lemmas 3.5, 3.6(i)) | `landau_p3000_N1400` | 23 `dD/ds … (nonzero …)`; 28 `f''(1) … (nonzero …)`; 29 `odd determinant at (R*, sigma*) … (nonzero)`; 33 `I0 … (nonzero: algebraically simple)` |
| normalisation `f(0) = 1`, `f*(0) = 1`: the divisors are non-zero (Section 8.8) | `landau_p3000_N1400` | 25 `… divisor f2(1) = … (0 excluded)`; 30 `adjoint: … divisor phi2(1) = … (0 excluded)` |
| S3: `Re σ_R > 0`; implicit and adjoint values agree | `landau_p3000_N1400` | 24, 34 `d sigma/dR (implicit …)`, `(adjoint formula)`; 36 `Re d sigma/dR > 0 certified.` |
| S2: non-resonance, `k = 2, …, 62` by determinants, `k ≥ 63` by the energy bound (Lemma 3.4) | `nonres_p4000` | last lines `non-resonance certified for k = 2..62 (even and odd), and for k >= 63 by the analytic bound`, `ALL CHECKS PASSED` |
| second harmonic solvable (`k = 2`, odd sector) | `landau_p3000_N1400` | 40 `odd determinant at (2 alpha0, 2 sigma*) … (nonzero: h exists and is unique)` |
| N: `Re Λ_PG > 0`, `Re Λ_FL > 0`; enclosures of `Λ` (Table 2) | `landau_p3000_N1400` | 45–46 `LANDAU …`; 49 `Re Lambda_P > 0 and Re Lambda_Q > 0 certified` |
| `κ`, `R2 < 0`, `c2`, `2 Re Λ > 0` in both closures | `landau_p3000_N1400` | 85 `kappa = …`; 87, 92 `R_2 = … (R_2 < 0 certified: subcritical)`; 88, 93 `c_2 = …`; 89, 94 `2 Re Lambda = … (… certified: unstable)`; 97 `ALL CHECKS PASSED` |
| the same with a larger truncation and precision | `landau_p3600_N1700` | same lines |
| second implementation agrees (Section 9.1) | `hardened_alpha0` | 15–16 signs of `Re σ` at the ends of the `R`-interval, `certified: True`; 18 interval Newton; 22 `<f*, M f> … nonzero (simple eigenvalue): True`; 23 `d sigma/dR … Re > 0 certified: True`; 24 `odd determinant at (2 alpha, 2 sigma) … nonzero: True`; 31, 37 `Re Lambda > 0 certified: True`; 32, 38 `R_2 …`; 44 `k = 1, odd sector … nonzero: True`; 58–59 `all k = 2..74 … True`, `k >= 75: energy bound … True` |

## Theorem E: a local minimum of the neutral curve (Section 10)

| Claim | Run | Output lines |
|---|---|---|
| (i) one simple zero `σ(α, R)` in `B` for every `(α, R) ∈ [a, b] × J`; S1, S3 and N on the whole box | `nose_main` | 25 heading of step 1; 26 `interval Newton … N(box) in interior …`; 30 `<f*, M f> … nonzero …: True`; 31 `d sigma/dR … Re > 0 certified: True`; 32 `odd determinant at (2 alpha, 2 sigma) … nonzero: True`; 39, 45 `Re Lambda > 0 certified: True` |
| S2 on the neutral graph: `k = 1` odd sector and `k = 2, …, 74` by determinants on the whole box, `k ≥ 75` by the energy bound | `nose_main` | 49 `k = 1, odd sector … nonzero: True`; 63 `all k = 2..74, both sectors, nonzero: True`; 64 `k >= 75: energy bound … True` (scope: README, "Notes on the programs") |
| (i) `σ` is the only zero of the even determinant in the square `S` | `nose_main` | 67–71 squares `2⁻⁴⁸ … 2⁻¹¹²` without decision; 74 `D'(S) … does not contain 0: True ; … ; B inside S: True`; 75 `=> for every (alpha, R) … exactly one zero in S …` |
| (ii) exactly one `R*(α)` in the interior of `J` for every `α ∈ [a, b]` | `nose_main` | 77–78 `Re sigma([a,b], R_hat ∓ 2^-1500) … certified: True`; 80 `Re(d sigma/dR) > 0 on [a,b] x J: True => …` |
| (iii) `R*'(a) < 0 < R*'(b)` | `nose_main` | 83, 88 neutral points at `a`, `b`; 85, 90 `d sigma/d alpha … certified: True`; 86, 91 `dR*/d alpha … certified: True` |
| (iii) `R*'' > 0` on `[a, b]`, enclosure | `nose_main` | 93–101 jets, Cauchy tails, consistency with step 1, `sigma_alpha,alpha`, `sigma_alpha,R`, `sigma_R,R`; 102 `d^2 R*/d alpha^2 on [a,b] in [221947.998… ] … > 0 certified: True` |
| (iv) unique minimiser `α_c ∈ (a, b)`; enclosure of `R_c` | `nose_main` | 104–106; 108 `R_c = R*(alpha_c) in […] radius 4.1529e-862`; 116 `ALL CHECKS PASSED` |
| robustness: two further settings give nested, overlapping enclosures and the same 30 digits of `Λ`, `σ_R`, `R*''` | `nose_wide`, `nose_alt`, `compare_nose_runs` | `compare_nose_runs.out`: `… nested: True`, `… intersect: True`, `identical to the 30 digits printed in all runs: True`, `RESULT: consistent` |

## Other wavenumbers (Section 10.4)

| Claim | Run | Output lines |
|---|---|---|
| S1–S3 and N at `α = 1`; `R2` both closures (Table 4) | `hardened_alpha_1` | 15–16 end signs `certified: True`; 22 `<f*, M f> … True`; 23 `d sigma/dR … True`; 30–32, 36–38 `Lambda`, `Re Lambda > 0 certified: True`, `R_2`; 44 `k = 1, odd sector … True`; 58–59 `all k = 2..76 …: True`, `k >= 77: energy bound … True` |
| the same at `α = 21/20` | `hardened_alpha_21_20` | same lines; 58–59 `all k = 2..73 …`, `k >= 74 …` |

## Coefficients of the nonlinearity and the closure identity (Sections 5 and 7)

| Claim | Run | Output lines |
|---|---|---|
| the quadratic terms, the mean-flow forcing and the `E₁ A²Ā` coefficient `−J1` of (5.5) | `landau_formula` | lines 1–4 `[ok] …` (the program calls (5.5) "(6.5)") |
| the step in the proof of Proposition 7.2: `J1(u0 + κU) − J1(u0) = iακ(Ug + 2f)` | `landau_formula` | line 5 `[ok] …`; line 6 `problems: 0` |

## Negative controls

| Run | Expected | Output |
|---|---|---|
| `nc_landau_N600`, `nc_landau_N100` | exit 1 | `FAIL: tail lemma (ii) fails at N=…` |
| `nc_landau_shiftR` | exit 1 | `FAIL: Krawczyk test did not pass for any box` |
| `nc1_hardened_N100` | exit 2 | `CERTIFICATE FAILURE: tail lemma hypothesis theta > 1/4: increase N …` |
| `nc2_hardened_alpha` | exit 2 | `CERTIFICATE FAILURE: Re sigma > 0 at the right end of the R-interval not certified …` |
| `nc3_nose_offset` | exit 2 | `CERTIFICATE FAILURE: end a: sign of Re d sigma/d alpha not certified` |

## Floating-point illustrations (Section 11; not part of any proof)

| Statement | Run |
|---|---|
| closure identity on floating-point eigenfunctions | `closure_identity` |
| travelling waves computed by Newton's method; `R` against `s²`; Richardson extrapolation of `R2`; the eigenvalue of the wave (Figure 1) | `float_wave_N72_K3` |
| independent Chebyshev collocation reproduces `σ`, `σ_α`, `Re σ_αα`, `σ_R` and `R*''` | `collocation_96_128` |
