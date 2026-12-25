# Release replay

The frozen candidate package (67 files plus its `SHA256SUMS`) was replayed once, from a fresh extraction of a ZIP of
those files, before the release was assembled. `verify.sh` copies each program folder to a new work folder and writes
only there; the work folder was outside the extraction, and the replay never ran in the repository tree.

The released files differ from the replayed bytes only as follows. In `README.md` the contents table and in
`AI_INDEX.md` the file table name the added records. Added: this receipt, `RESEARCH_GATES.json`, `requirements.txt`
and `.github/workflows/verify.yml`. At publication a short "Data and code availability" paragraph giving the DOI and
the address of the GitHub repository is added before the references of `paper/poiseuille-subcritical.tex`, and
`paper/poiseuille-subcritical.pdf` is rebuilt from that source with three passes of `pdflatex`; `README.md` gains the
version and the DOI in its citation section, and `AI_INDEX.md`, `CLAIM_BINDING.md`, `CITATION.cff` and `.zenodo.json`
the DOI. `SHA256SUMS` (every file except itself) and `MANIFEST.sha256` (every file except itself and `SHA256SUMS`) are
regenerated. No program, run list, comparator, reference output or replay receipt changes: `certificate/`,
`second_implementation/`, `symbolic/`, `nonrigorous/` (with their `expected/` folders), `verify.sh`,
`verify_runs.txt`, `verify_compare.py` and `replay/` are byte-identical to the replayed files.

- Replayed ZIP (68 files): SHA-256 `a20afe5f047d240254b4b47fee699903c675b95c27bc621022b29f26635ef0a0`.
- Started 2026-12-25T10:45:11Z; ended 2026-12-25T10:52:36Z (UTC).
- Machine: Apple M2, 8 cores, 16 GB, macOS 27.3; 1-minute load average 2.67 at the start and 5.50 at the end (other
  jobs were running).
- Interpreter: `python --version` printed `Python 3.13.5` (CPython); python-flint 0.9.0, SymPy 1.14.0, mpmath 1.3.0,
  NumPy 2.4.4, SciPy 1.17.1.
- Threads: `verify.sh` sets the OpenMP, OpenBLAS, MKL, vecLib, NumExpr and FLINT thread counts to 1 and runs one
  program at a time, each as `python -E -s -O`.
- Command: `VERIFY_WORKDIR=<new folder outside the extraction> PYTHON=<that interpreter> ./verify.sh full`.

## Results

1. `SHA256SUMS` matched all 67 listed files before the run, and its own SHA-256 was that of the frozen candidate
   (`40660263f4dc2ad53a2df208df5cf0d7b6351e5fe38c1eaacfe35cb09bbb1952`).
2. `./verify.sh full` exited 0 and printed `OVERALL verify: PASS (20 of 20 runs match)`. Before the runs its comparator
   self-test printed `OVERALL selftest: PASS (28 cases)`. The 20 runs took 443 s by its own clock, and the whole
   command 444.6 s of wall time (the producer's replay of the same files took 432 s, `replay/full.txt`). Each
   certificate exited 0, each negative control stopped with its expected status (1 or 2) and failure message, and
   every output matched its reference under the rules of `verify_compare.py`, which allow a stated tolerance only for
   the decimals of the floating-point illustrations. A separate comparison found more: apart from the timing lines,
   which the comparator ignores, every one of the 20 outputs was byte-identical to its reference, the floating-point
   runs included, and no run wrote anything to stderr. The largest resident set reported by `/usr/bin/time -l` was
   0.57 GB.
3. None of the 13 Python files of the package contains an `assert` statement or `__debug__`, so no check can be
   disabled by `python -O` (`verify.sh` also refuses any).
4. The run changed no file of the extraction and wrote none there: the hashes of all 68 extracted files were identical
   before and after it.

## Other runs

- Research CI on GitHub (`.github/workflows/verify.yml`: ubuntu-24.04, Python 3.13, the versions of `requirements.txt`
  installed from PyPI) checks `SHA256SUMS` and runs `./verify.sh quick` (11 runs) on an export of the committed tree at
  every push to main. Timings are not compared.
- The same three workflow steps were run before the first push, on 25 December 2026, in the `python:3.13-slim` container
  (CPython 3.13.18, Debian 13) on linux/arm64 (native) and linux/amd64 (emulated), each limited to one CPU and 3 GB,
  on a `git archive` export of the tree as committed before the DOI was inserted (the programs, run list, comparator
  and reference outputs have not changed since). On both, `pip` installed only wheels (NumPy and SciPy with
  OpenBLAS), `sha256sum -c --strict SHA256SUMS` passed, and `./verify.sh quick` printed
  `OVERALL verify: PASS (11 of 11 runs match)` (652 s on arm64, 774 s on amd64). Apart from the timing lines, every
  certificate, exact-check and negative-control output and the closure-identity illustration were byte-identical to
  their references; the floating-point wave illustration differed in its last digits within its declared tolerance.
  No run wrote to stderr.
- `replay/` holds the producer's own receipts for the same files: a quick replay (PASS 11/11, 179 s) and a full replay
  (PASS 20/20, 432 s). `ENVIRONMENT.md` gives the reference versions and timings.

This is a replay by the producer, not an independent reproduction.
