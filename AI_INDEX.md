# Guide to the verification package

This package accompanies the paper *Subcritical bifurcation of travelling waves from plane Poiseuille
flow: a computer-assisted proof at a fixed wavenumber and at a local minimum of the neutral curve*
(`paper/poiseuille-subcritical.pdf`, 36 pages). The paper concerns two-dimensional plane Poiseuille
flow `U = 1 − y²` on `−1 < y < 1` and the travelling waves that bifurcate from it where the
Tollmien–Schlichting eigenvalue of the Orr–Sommerfeld problem crosses the imaginary axis. It proves a
bifurcation theorem of classical type in full (no novelty claimed for it), and certifies with ball
arithmetic that its hypotheses hold, that `Re σ_R > 0` and that the Landau constant has `Re Λ > 0`, so the
bifurcation is subcritical and the small waves are spectrally unstable, at `α0 = 10205474/10⁷`, at `α = 1` and
`α = 21/20`, and at every neutral point over an interval of width `3.5·10⁻⁵¹²` that contains a local
minimum of the neutral curve, whose position and value are enclosed.

Assurance: AI-assisted; internally checked by a line-by-line reading, an adversarial review by a second
model, an independent re-derivation with a second implementation, and a direct non-rigorous computation
of the waves; not peer reviewed; not formalised. The programs for the local minimum of the neutral curve
had one adversarial reading by a second model and no line-by-line review; the agreement of two
implementations applies to `α0` only. The whole paper had one further adversarial reading by a second
model, whose points were checked against the programs. Status and provenance: [STATUS.md](STATUS.md),
[PROVENANCE.md](PROVENANCE.md).

Version 0.1.0-candidate, doi:[10.5281/zenodo.25627938](https://doi.org/10.5281/zenodo.25627938) (all versions: doi:[10.5281/zenodo.25627937](https://doi.org/10.5281/zenodo.25627937)); repository https://github.com/ipitchford/plane-poiseuille-subcritical-bifurcation; author: Anonymous (Evidence Press).

Start with [README.md](README.md) (results, replay, notes on the programs), then
[CLAIM_BINDING.md](CLAIM_BINDING.md) (which output line checks which claim) and
[ENVIRONMENT.md](ENVIRONMENT.md) (versions, machine, timings).

## Names of the results

| Paper | Content | Computation |
|---|---|---|
| Section 2 | the problem as an analytic equation `F(w, R, c) = 0` for travelling waves; fixed pressure gradient (PG) and fixed flux (FL) | none |
| Section 3, Lemmas 3.1–3.6 | Orr–Sommerfeld pencil, Fredholm and elliptic lemmas, energy bounds (Lemma 3.4), parity and boundary determinants (Lemma 3.5), the adjoint eigenfunction (Lemma 3.6); hypotheses S1 (algebraic simplicity), S2 (non-resonance), S3 (transversality), N (`Re Λ ≠ 0`) | none |
| Theorem A (Section 4), Section 5 | Lyapunov–Schmidt reduction; branch `R(s) = R* + R2 s² + O(s⁴)`, `R2 = −Re Λ / Re σ_R`; uniqueness up to translation; `Λ` term by term, equations (5.1)–(5.6) | `symbolic/` checks the coefficients of the nonlinearity |
| Theorem B (Section 6) | each small subcritical wave has a positive real eigenvalue `2 Re Λ s² + O(s⁴)` | none |
| Theorem C, Proposition 7.2 (Section 7) | fixed flux; `Λ_FL − Λ_PG = κ (R* σ_R + i ω*)` | `symbolic/` (one step), `nonrigorous/closure_identity_check.py` |
| Section 8, Lemmas 8.1–8.4, Corollary 8.3 | the method: power series with the tail bound of Lemma T (8.1) for the primary certificate, the majorant lemma (8.2) and the bounds W1, W3 (8.3) for the second implementation, interval Newton with parameters (8.4), Krawczyk | — |
| Theorem D (Section 9), Table 2 | the certified constants at `α0` in both closures | `certificate/` (primary), `second_implementation/ppf_neutral_hardened.py` (second) |
| Theorem E (Section 10), Table 3 | unique non-degenerate minimum of the neutral Reynolds number on `[a, b]`, a local minimum of the neutral curve; `α_c`, `R_c`, `R*''` enclosed; Theorems A–C apply over `[a, b]` | `second_implementation/ppf_nose_cert.py`, `ppf_jets.py`, `compare_nose_runs.py` |
| Section 10.4, Table 4 | `α = 1` and `α = 21/20`; a consistency check between Theorems D and E | `second_implementation/ppf_neutral_hardened.py` |
| Section 11, Figure 1 | travelling waves computed directly by Newton's method; collocation cross-check | `nonrigorous/` (floating point, not part of any proof) |
| Section 12, Table 5 | related work; certified values against printed values | arithmetic on the enclosures |
| Section 13 | what is not proved; trusted results; how the work was checked | — |
| Section 14 | plain-language summary | — |
| Appendix A | how to run the programs and read their output; Table 6, the runs and their times | `verify.sh` |

## Files

| File | Role |
|---|---|
| `paper/poiseuille-subcritical.pdf`, `paper/*.tex` | the paper and its source |
| `certificate/` | primary certificate at `α0` (`landau_cert.py`, `nonres_cert.py`, with `osseries.py`, `neutral.py`) |
| `second_implementation/` | second implementation (`ppf_neutral_hardened.py`), the certificate for the local minimum (`ppf_nose_cert.py`, `ppf_jets.py`) and the comparison of its runs (`compare_nose_runs.py`) |
| `symbolic/landau_formula_check.py` | exact symbolic check (SymPy) |
| `nonrigorous/` | floating-point illustrations |
| `<folder>/expected/` | reference outputs |
| `verify.sh`, `verify_runs.txt`, `verify_compare.py` | replay and comparison, with a self-test of the comparison rules |
| `replay/quick.txt`, `replay/full.txt` | receipts of the packaged replays |
| `README.md`, `CLAIM_BINDING.md`, `ENVIRONMENT.md`, `AI_INDEX.md`, `STATUS.md`, `PROVENANCE.md` | documentation |
| `CITATION.cff`, `.zenodo.json` | citation and archive metadata |
| `LICENSE` (CC0-1.0, everything including the programs), `licences/FONTS.txt` and `licences/OFL-1.1.txt` (the embedded fonts) | licences |
| `REPLAY_RECEIPT.md` | receipt of the publisher's replay of the frozen package (`./verify.sh full`, PASS 20/20) |
| `RESEARCH_GATES.json` | record of the prior-work searches, the sources read, the triage of every limitation and the re-screen before release |
| `requirements.txt` | the pinned versions of the Python packages |
| `.github/workflows/verify.yml` | research CI: installs `requirements.txt`, checks `SHA256SUMS` and runs `./verify.sh quick` on a clean export at every push |
| `MANIFEST.sha256`, `SHA256SUMS` | checksums |

## Replay

```
PYTHON=/path/to/python ./verify.sh quick    # 11 runs: both certificates at α0, the main run for the
                                            # minimum, the symbolic check, two illustrations, four controls
PYTHON=/path/to/python ./verify.sh full     # 20 runs: adds a second setting of each certificate, two more
                                            # runs for the minimum and their comparison, α = 1 and 21/20,
                                            # two more controls and the collocation cross-check
```

Measured on the reference machine, one thread (`replay/`): quick 179 s, full 432 s.

Exit status 0 means every run matched its reference output under the rules of `verify_compare.py`
(numbers in certificates and controls textually identical; every control failed as expected).
