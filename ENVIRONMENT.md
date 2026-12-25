# Environment

## Reference software

| Component | Version |
|---|---|
| Python | 3.13.5 (CPython) |
| python-flint (Arb ball arithmetic) | 0.9.0 |
| SymPy | 1.14.0 |
| mpmath | 1.3.0 |
| NumPy | 2.4.4 |
| SciPy | 1.17.1 |
| TeX (paper) | pdfTeX 3.141592653-2.6-1.40.29, TeX Live 2026 |

`verify.sh` prints the versions it finds at the start of each replay (see `replay/*.txt`). The
certificates (`certificate/`, `second_implementation/`) use only python-flint and the standard library;
the symbolic check uses SymPy; the floating-point illustrations (`nonrigorous/`) use python-flint,
mpmath, NumPy and SciPy.

## Reference machine

Apple M2, macOS 27.3 (arm64), 16 GB of memory. Every run single-threaded (`OMP_NUM_THREADS`,
`OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS`, `NUMEXPR_NUM_THREADS` and
`FLINT_NUM_THREADS` set to 1 by `verify.sh`), one run at a time, while
other single-threaded jobs were running on the same machine. Peak memory is not recorded by the
replays; the largest run, `nose_alt`, measured once separately with `/usr/bin/time -l`, reached a
maximum resident set size of 490 MB (100 s wall).

## Other platforms

The certificates make decisions in ball arithmetic. With the listed python-flint version they should
print the same lines on any platform; the comparator requires every number in their output to be
textually identical, so a different library version that changes the last digit of a printed radius
would be reported as a mismatch, not hidden. The floating-point illustrations depend on the BLAS and
LAPACK build; their decimals are compared with a tolerance of one unit in the last printed digit or a
relative `10⁻³`, and their labels and integers exactly.

## Reference timings

Wall-clock seconds per run in the packaged full replay (`replay/full.txt`), as printed by `verify.sh`:

| Run | s | Run | s |
|---|---|---|---|
| `landau_p3000_N1400` | 7 | `nose_main` | 74 |
| `nonres_p4000` | 7 | `nc3_nose_offset` | 59 |
| `landau_p3600_N1700` | 10 | `nose_wide` | 65 |
| `nc_landau_N600` | 0 | `nose_alt` | 92 |
| `nc_landau_N100` | 1 | `compare_nose_runs` | 0 |
| `nc_landau_shiftR` | 1 | `hardened_alpha_1` | 22 |
| `hardened_alpha0` | 31 | `hardened_alpha_21_20` | 30 |
| `nc1_hardened_N100` | 0 | `landau_formula` | 1 |
| `nc2_hardened_alpha` | 13 | `closure_identity` | 0 |
| | | `float_wave_N72_K3` | 6 |
| | | `collocation_96_128` | 11 |

Per-run times are rounded to whole seconds. Totals, as printed by `verify.sh` ("all runs finished in"):
quick 179 s (`replay/quick.txt`), full 432 s (`replay/full.txt`); the start and end times recorded in
the receipts give 180 s and 434 s including the self-test of the comparator. Both replays ran on
25 December 2026, one after the other, while other jobs were running on the machine.

## Building the paper

```
cd paper
pdflatex -halt-on-error poiseuille-subcritical.tex   # three times, for the cross-references
```

The source uses the standard packages `amsart`, `geometry`, `amsmath`, `amssymb`, `amsthm`, `mathtools`,
`booktabs`, `array`, `enumitem`, `tikz` and `hyperref`; the bibliography is in `biblio.tex` (no BibTeX
step).
