# Provenance

- Author: Anonymous. The work is AI-assisted: the mathematics, the programs and the text were produced with AI
  assistance and checked internally through AI-model passes.
- Subject: the sign of the real part of the Landau constant of the Tollmien–Schlichting branch of
  two-dimensional plane Poiseuille flow, which Joseph and Sattinger (1972) and Bian, Grenier and Haragus
  (2025) state is not known theoretically, and the hypotheses of the bifurcation theorem at a fixed
  wavenumber and at a local minimum of the neutral curve.
- Inputs from other works are cited in the paper (Sections 1, 12 and 13 and the references). Values printed in
  other works are compared only where the source was opened; works marked "abstract only" or "not read" in the
  references are cited for what their abstracts state or for values quoted by another source. No third-party
  text, data or code is included in this archive; the PDF embeds third-party fonts under their own licences
  (licences/FONTS.txt).
- Software used: see ENVIRONMENT.md. The reference outputs in `<folder>/expected/` were produced by the
  programs in `certificate/`, `second_implementation/`, `symbolic/` and `nonrigorous/` on the reference machine
  described there and replayed with `verify.sh` (quick and full modes) on 25 December 2026; the receipts are
  in `replay/`.
- The numbers in the tables and text of Sections 9 and 10 are taken from the reference outputs, rounded where
  fewer digits are shown, or computed from them by the stated arithmetic (for example `2 Re Λ`); every decimal
  with seven or more digits after the point in those sections was compared with the reference outputs on
  25 December 2026. Figure 1 is drawn (TikZ, in `sec11-float.tex`) from the values printed by
  `float_wave_N72_K3` and the certified slopes. The PDF `paper/poiseuille-subcritical.pdf` was built from
  `paper/poiseuille-subcritical.tex` with pdfTeX (three passes, `-halt-on-error`).
- Checksums of every file are in SHA256SUMS (also MANIFEST.sha256).
