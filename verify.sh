#!/bin/bash
# Re-run the certificates, the negative controls, the symbolic check and the floating-point
# illustrations in a fresh work folder and compare the results with the reference outputs in
# <folder>/expected/.
#
#   ./verify.sh quick   both certificates at alpha0, the neutral-curve certificate (main run), the
#                       symbolic check, two float illustrations and four negative controls
#                       (about 3 minutes on the reference machine)
#   ./verify.sh full    everything in quick, plus a second setting of each certificate, the two
#                       further neutral-curve runs and their comparison, the certificates at alpha = 1
#                       and 21/20, two more negative controls and the collocation cross-check
#                       (about 7 minutes on the reference machine)
#
# Environment:
#   PYTHON          interpreter to use (default: python3); needs python-flint, SymPy, mpmath, NumPy
#                   and SciPy (versions in ENVIRONMENT.md)
#   VERIFY_WORKDIR  new or empty folder for the run (default: a fresh folder from mktemp)
#
# Every script runs as  $PYTHON -E -s -O  (environment variables and user site-packages ignored,
# assertions stripped; no script uses assert) inside a copy of its folder (its working directory,
# from which it imports its sibling modules), single-threaded, ONE AT A TIME, in the order of verify_runs.txt.
# Standard output goes to <work>/<folder>/logs/<name>.out and standard error to
# <work>/<folder>/logs/<name>.err; the neutral-curve certificate also writes a summary
# <work>/out/nose_summary_<tag>.json, which compare_nose_runs.py reads.  Nothing in the package is
# modified and nothing is deleted.  Before the runs, verify_compare.py --selftest checks the comparison
# rules on synthetic lines and on altered copies of the reference outputs (a threshold or parameter
# moved by one unit in its last digit, a flipped verdict: each must be reported as a mismatch).
# Exit status: 0 if every run matches its reference, 1 on any mismatch, 2 on a setup error.
# CC0-1.0 (see LICENSE).
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
MODE="${1:-}"
if [ "$MODE" != quick ] && [ "$MODE" != full ]; then
  echo "usage: $0 quick|full" >&2; exit 2
fi
PYTHON="${PYTHON:-python3}"
case "$PYTHON" in
  /*) ;;
  */*) PYTHON="$(cd "$(dirname "$PYTHON")" && pwd)/$(basename "$PYTHON")" ;;
esac
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
       NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1

# ---- work folder (created, never removed) ----
if [ -n "${VERIFY_WORKDIR:-}" ]; then
  WORK="$VERIFY_WORKDIR"
  if [ -e "$WORK" ] && [ -n "$(find "$WORK" -mindepth 1 -maxdepth 1 2>/dev/null | head -n 1)" ]; then
    echo "setup error: VERIFY_WORKDIR $WORK exists and is not empty" >&2; exit 2
  fi
  mkdir -p "$WORK" || { echo "setup error: cannot create $WORK" >&2; exit 2; }
else
  WORK="$(mktemp -d "${TMPDIR:-/tmp}/poiseuille-verify.XXXXXX")" || { echo "setup error: mktemp failed" >&2; exit 2; }
fi
WORK="$(cd "$WORK" && pwd)"
mkdir -p "$WORK/status" "$WORK/out"

# ---- interpreter and libraries ----
"$PYTHON" -I -c 'import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)' 2>/dev/null \
  || { echo "setup error: $PYTHON is not a usable Python >= 3.9" >&2; exit 2; }
"$PYTHON" -I - > "$WORK/environment.txt" 2>&1 <<'EOF'
import platform, sys
print('python', platform.python_version(), platform.python_implementation())
print('platform', platform.platform())
missing = []
for mod in ('flint', 'sympy', 'mpmath', 'numpy', 'scipy'):
    try:
        m = __import__(mod)
        print(mod, m.__version__)
    except Exception as e:
        print(mod, 'unavailable:', e)
        missing.append(mod)
sys.exit(1 if missing else 0)
EOF
if [ $? -ne 0 ]; then
  cat "$WORK/environment.txt" >&2; echo "setup error: a required library is not importable" >&2; exit 2
fi
echo "verify.sh $MODE"
echo "work folder: $WORK"
sed 's/^/  /' "$WORK/environment.txt"
if ! grep -q '^flint 0\.9\.0$' "$WORK/environment.txt"; then
  echo "  note: the reference outputs were produced with python-flint 0.9.0; another version may print"
  echo "        different (still valid) enclosure radii, which the exact comparison reports as mismatches"
fi
if ! "$PYTHON" -I "$HERE/verify_compare.py" --selftest > "$WORK/compare_selftest.txt" 2>&1; then
  cat "$WORK/compare_selftest.txt" >&2; echo "setup error: the self-test of verify_compare.py failed" >&2; exit 2
fi
echo "comparison rules: $(tail -n 1 "$WORK/compare_selftest.txt")"

# ---- select the runs of this mode ----
NAMES=(); DIRS=(); EXPECTS=(); CMDS=()
while read -r name dir kind expect modes cmd; do
  case "$name" in ''|\#*) continue ;; esac
  case ",$modes," in *",$MODE,"*) ;; *) continue ;; esac
  NAMES+=("$name"); DIRS+=("$dir"); EXPECTS+=("$expect"); CMDS+=("$cmd")
done < "$HERE/verify_runs.txt"
N=${#NAMES[@]}
[ "$N" -gt 0 ] || { echo "setup error: no runs selected" >&2; exit 2; }

# ---- copy the script folders; refuse scripts that use assert (it is stripped by -O) ----
COPIED=" "
i=0
while [ $i -lt $N ]; do
  d="${DIRS[$i]}"
  case "$COPIED" in *" $d "*) ;; *)
    [ -d "$HERE/$d" ] || { echo "setup error: missing folder $d" >&2; exit 2; }
    if grep -nE '^[[:space:]]*assert([[:space:](]|$)|__debug__' "$HERE/$d"/*.py; then
      echo "setup error: assert or __debug__ in $d (checks must not depend on -O)" >&2; exit 2
    fi
    mkdir -p "$WORK/$d/logs"
    cp -p "$HERE/$d"/*.py "$WORK/$d/" || { echo "setup error: copy of $d failed" >&2; exit 2; }
    COPIED="$COPIED$d "
  ;; esac
  i=$((i + 1))
done

# ---- run, one at a time ----
echo "running $N runs (one at a time, one thread each)"
T0=$(date +%s)
i=0
while [ $i -lt $N ]; do
  name="${NAMES[$i]}"; dir="${DIRS[$i]}"; cmd="${CMDS[$i]}"
  t0=$(date +%s)
  ( cd "$WORK/$dir" && exec "$PYTHON" -E -s -O $cmd ) \
    > "$WORK/$dir/logs/$name.out" 2> "$WORK/$dir/logs/$name.err"
  st=$?
  t1=$(date +%s)
  echo "$st" > "$WORK/status/$name.status"
  echo "  finished $name: exit $st (expected ${EXPECTS[$i]}), $((t1 - t0)) s"
  i=$((i + 1))
done
echo "all runs finished in $(( $(date +%s) - T0 )) s"

# ---- compare with the reference outputs ----
"$PYTHON" -I "$HERE/verify_compare.py" --bundle "$HERE" --work "$WORK" --mode "$MODE"
RC=$?
echo "logs and outputs kept in $WORK"
exit $RC
