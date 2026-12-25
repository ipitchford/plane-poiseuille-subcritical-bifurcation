# Status

Version 0.1.0-candidate, 25 December 2026. Author: Anonymous.

- AI-assisted. Checked internally through AI-model passes (line-by-line reading and adversarial review); these
  are not independent human checks. Not peer reviewed. Not formalised in a proof assistant.
- Theorems A–C (the bifurcation theorem, its stability statement and the fixed-flux relation): proved in the
  paper. The coefficients of the nonlinearity and one step of the closure identity are verified by exact
  computer algebra (`symbolic/landau_formula_check.py`).
- Theorem D (`α0 = 10205474/10⁷`, both closures): computer-assisted; two separately written implementations
  sharing one ball-arithmetic library, whose enclosures agree.
- Theorem E (a local minimum of the neutral curve, on an interval of width `3.5·10⁻⁵¹²`) and the points
  `α = 1`, `α = 21/20` (Section 10.4): computer-assisted; one implementation, built on the second
  implementation of Theorem D. That `R_c` is the critical Reynolds number of the flow (the minimum over all
  wavenumbers) is not claimed.
- Table 5 (comparison with Hagan and Priede, 2013): arithmetic on the certified enclosures, conditional on
  the conversion to their notation stated in Section 12 of the paper.
- Section 11 (travelling waves computed by Newton's method, collocation cross-check): floating point; an
  illustration, not part of any proof.
- Replay: the packaged quick mode (179 s) and full mode (432 s), one thread each on the reference machine,
  passed with every output line equal to the reference outputs in `<folder>/expected/` under the rules of
  `verify_compare.py` (25 December 2026). A replay shows that the shipped scripts reproduce the shipped
  outputs, not what each check tests.
