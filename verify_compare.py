"""Compare the outputs of a verify.sh run with the reference outputs.

Usage (called by verify.sh):
    python -I verify_compare.py --bundle BUNDLE --work WORK --mode quick|full
    python -I verify_compare.py --selftest     (controls of the rules below; exit 0 if all behave)

For every run of the mode listed in BUNDLE/verify_runs.txt, the standard output
WORK/<folder>/logs/<name>.out and the exit status WORK/status/<name>.status are compared with the
reference output BUNDLE/<folder>/expected/<name>.out and the expected exit status.

Rules.  Both outputs are read as text.  Timing lines are ignored: a line is a timing line when it is
exactly 'elapsed <seconds> s', 'CPU seconds: <seconds>' or 'CPU seconds so far: <seconds>' (with
optional leading spaces), <seconds> a decimal with one digit after the point.  Every other line is
compared:
  * the exit status must equal the expected one;
  * a run of kind cert must not print a line starting with 'FAIL' or containing 'CERTIFICATE FAILURE';
    a run of kind control must print such a line as its last line;
  * the two outputs must have the same lines once every number is masked, so every label, verdict
    (True/False), key and failure message is identical, line by line, and no line is added or lost;
  * numbers are then compared token by token:
      - in runs of kind cert and control every number (integers, fractions p/q, decimals, exponents,
        thresholds, parameters, counts, radii) must be textually identical;
      - in runs of kind float (floating-point illustrations, not part of any proof) an integer must be
        identical; a decimal matches if it differs from the reference by at most one unit in its last
        printed digit or by a relative 1e-3, or if both values are below 1e-6 in absolute value
        (rounding-level quantities such as residuals); a number that does not parse never matches.
Exit status: 0 if every run matches, 1 on any mismatch, 2 on a setup error.
CC0-1.0 (see LICENSE).
"""
import argparse
import os
import re
import sys
from fractions import Fraction

NUMBER = re.compile(r"(?<![A-Za-z_.\d])(?P<num>[-+]?\d+(?:/\d+|\.\d+(?:e[-+]?\d+)?|e[-+]?\d+)?)")
TIMING = re.compile(r'\s*(?:elapsed \d+\.\d s|CPU seconds: \d+\.\d|CPU seconds so far: \d+\.\d)')
TINY = Fraction(1, 10 ** 6)


def tokens(line):
    """Return (masked line, list of (kind, text))."""
    out, toks, pos = [], [], 0
    for m in NUMBER.finditer(line):
        out.append(line[pos:m.start()])
        t = m.group('num')
        kind = 'rat' if '/' in t else ('dec' if ('.' in t or 'e' in t) else 'int')
        toks.append((kind, t))
        out.append('<' + kind + '>')
        pos = m.end()
    out.append(line[pos:])
    return ''.join(out), toks


def last_place(t):
    """One unit in the last printed digit of a decimal string, as a Fraction."""
    mant, _, exp = t.lower().partition('e')
    digits = len(mant.split('.')[1]) if '.' in mant else 0
    return Fraction(10) ** ((int(exp) if exp else 0) - digits)


def compare_token(kind, a, b, run_kind):
    """True if the token a (new run) matches the token b (reference)."""
    if run_kind != 'float' or kind != 'dec':
        return a == b
    try:
        fa, fb = Fraction(a), Fraction(b)
    except (ValueError, ZeroDivisionError):
        return False
    if abs(fa) < TINY and abs(fb) < TINY:
        return True
    tol = max(last_place(a), last_place(b), Fraction(1, 1000) * max(abs(fa), abs(fb)))
    return abs(fa - fb) <= tol


def is_timing(line):
    return TIMING.fullmatch(line) is not None


def is_failure(line):
    return line.startswith('FAIL') or 'CERTIFICATE FAILURE' in line


def read_lines(path):
    with open(path, encoding='utf-8') as f:
        return [ln for ln in (raw.rstrip('\n') for raw in f) if not is_timing(ln)]


def line_matches(new, ref, run_kind):
    """True if one output line matches its reference line under the rules above."""
    m_new, t_new = tokens(new)
    m_ref, t_ref = tokens(ref)
    if m_new != m_ref or len(t_new) != len(t_ref):
        return False
    return all(compare_token(k, a, b, run_kind) for (k, a), (_, b) in zip(t_new, t_ref))


def compare_lines(kind, new, ref):
    """Return a list of problems (empty if the outputs match)."""
    problems = []
    if kind == 'cert' and any(is_failure(ln) for ln in new):
        problems.append('the output contains a failure line')
    if kind == 'control' and (not new or not is_failure(new[-1])):
        problems.append('a control must end with a failure line')
    if len(new) != len(ref):
        problems.append(f'{len(new)} lines against {len(ref)} in the reference (timing lines excluded)')
    for i, (ln_new, ln_ref) in enumerate(zip(new, ref), 1):
        if not line_matches(ln_new, ln_ref, kind):
            problems.append(f'line {i} differs\n      new:       {ln_new}\n      reference: {ln_ref}')
        if len(problems) >= 8:
            problems.append('(further differences not listed)')
            break
    return problems


def status_problems(status, expect):
    return [] if status == expect else [f'exit status {status}, expected {expect}']


# ---------------------------------------------------------------------------------------------------
# Self-test.  Part 1: synthetic lines.  Part 2: the reference outputs of this package, each altered in
# one place (a printed threshold or parameter moved by one unit in its last digit, a verdict flipped);
# every altered copy must be reported as a mismatch, and the unaltered copy as a match.
SELFTEST = [  # (run kind, new line, reference line, should match)
    ('cert', 'k >= 75: energy bound, (75 alpha)^2 = [5858.53366637 +/- 4.25e-9] > R on the interval: True',
             'k >= 75: energy bound, (75 alpha)^2 = [5858.53366637 +/- 4.25e-9] > R on the interval: True', True),
    ('cert', 'k >= 74: energy bound, (75 alpha)^2 = [5858.53366637 +/- 4.25e-9] > R on the interval: True',
             'k >= 75: energy bound, (75 alpha)^2 = [5858.53366637 +/- 4.25e-9] > R on the interval: True', False),  # weakened threshold
    ('cert', 'k >= 75: energy bound, (75 alpha)^2 = [5858.53366637 +/- 4.25e-9] > R on the interval: False',
             'k >= 75: energy bound, (75 alpha)^2 = [5858.53366637 +/- 4.25e-9] > R on the interval: True', False),  # verdict
    ('cert', 'Krawczyk box: |R-R0| <= 2^-159*4096, |w-w0| <= 2^-160 : PASS (unique zero in box)',
             'Krawczyk box: |R-R0| <= 2^-160*4096, |w-w0| <= 2^-160 : PASS (unique zero in box)', False),  # parameter
    ('cert', 'R*     = [5772.2218162099677978 +/- 1.42e-68]', 'R*     = [5772.2218162099677979 +/- 1.42e-68]', False),  # no tolerance
    ('cert', 'theta <= 0.992898', 'theta <= 0.992897', False),
    ('control', 'FAIL: tail lemma (ii) fails', 'FAIL: tail lemma (ii) fails', True),
    ('control', 'FAIL: tail lemma (i) fails', 'FAIL: tail lemma (ii) fails', False),                # message
    ('float', '    pg   2.50e-07  R = 5767.828359     -17573678.090     280.34323   3  9.9e-14  1.1e-13',
              '    pg   2.50e-07  R = 5767.828358     -17573678.086     280.34323   3  5.2e-14  6.7e-14', True),
    ('float', '    pg   2.50e-07  R = 5767.828358     -17573678.086     280.34323   4  5.2e-14  6.7e-14',
              '    pg   2.50e-07  R = 5767.828358     -17573678.086     280.34323   3  5.2e-14  6.7e-14', False),  # count
    ('float', '    pg   2.50e-07  R = 5770.828358     -17573678.086     280.34323   3  5.2e-14  6.7e-14',
              '    pg   2.50e-07  R = 5767.828358     -17573678.086     280.34323   3  5.2e-14  6.7e-14', True),   # 5.2e-4 relative: within 1e-3
    ('float', '    pg   2.50e-07  R = 5767.828358     -17673678.086     280.34323   3  5.2e-14  6.7e-14',
              '    pg   2.50e-07  R = 5767.828358     -17573678.086     280.34323   3  5.2e-14  6.7e-14', False),  # 0.6 %
    ('float', 'N = 64, K = 3, alpha = 1.0205474', 'N = 72, K = 3, alpha = 1.0205474', False),         # parameter
    ('float', '    four eigenvalues nearest 0: -3.1e-10+0.0e+00i', '    four eigenvalues nearest 0: +2.4830e-10+0.0e+00i', True),
]

TIMING_SELFTEST = [  # (line, is a timing line that is ignored)
    ('elapsed 7.1 s', True),
    ('CPU seconds: 64.6', True),
    ('   CPU seconds so far: 11.8', True),
    ('elapsed 7.1 s; Re Lambda > 0', False),
    ('CPU seconds: 64.6 ALL CHECKS PASSED', False),
]

# (folder, reference name, kind, original text, altered text): the altered copy must not match
REAL_CONTROLS = [
    ('certificate', 'nonres_p4000', 'cert',
     'analytic bound: (k alpha0)^2 > R*/sqrt(2) certified for k = 63 ', 'analytic bound: (k alpha0)^2 > R*/sqrt(2) certified for k = 62 '),
    ('certificate', 'landau_p3000_N1400', 'cert',
     'Krawczyk box: |R-R0| <= 2^-160*4096, |w-w0| <= 2^-160 : PASS', 'Krawczyk box: |R-R0| <= 2^-159*4096, |w-w0| <= 2^-160 : PASS'),
    ('certificate', 'landau_p3000_N1400', 'cert', '(R_2 < 0 certified: subcritical)', '(R_2 < 1 certified: subcritical)'),
    ('second_implementation', 'nose_main', 'cert', 'k >= 75: energy bound', 'k >= 74: energy bound'),
    ('second_implementation', 'nose_main', 'cert', '|Re s| <= 2^-128,', '|Re s| <= 2^-127,'),
    ('second_implementation', 'nose_main', 'cert', '> 0 certified: True', '> 0 certified: False'),
    ('second_implementation', 'nc3_nose_offset', 'control', 'Re > 0 certified: False', 'Re > 0 certified: True'),
    ('nonrigorous', 'float_wave_N72_K3', 'float', 'N = 72, K = 3', 'N = 72, K = 2'),
]


def selftest():
    bad, n = 0, 0
    for i, (kind, new, ref, want) in enumerate(SELFTEST, 1):
        ok = line_matches(new, ref, kind) == want
        bad += not ok
        n += 1
        print('selftest %2d (%s, should %s): %s' % (n, kind, 'match' if want else 'not match', 'PASS' if ok else 'FAIL'))
    for line, want in TIMING_SELFTEST:
        ok = is_timing(line) == want
        bad += not ok
        n += 1
        print('selftest %2d (timing line, should %s): %s' % (n, 'be ignored' if want else 'be compared', 'PASS' if ok else 'FAIL'))
    here = os.path.dirname(os.path.abspath(__file__))
    for folder, name, kind, old, new in REAL_CONTROLS:
        n += 1
        path = os.path.join(here, folder, 'expected', name + '.out')
        try:
            ref = read_lines(path)
        except OSError as e:
            print('selftest %2d (reference %s/%s): FAIL (%s)' % (n, folder, name, e))
            bad += 1
            continue
        hits = [i for i, ln in enumerate(ref) if old in ln]
        if not hits:
            print('selftest %2d (%s/%s: text to alter not found): FAIL' % (n, folder, name))
            bad += 1
            continue
        altered = list(ref)
        altered[hits[0]] = altered[hits[0]].replace(old, new, 1)
        same_ok = not compare_lines(kind, ref, ref)
        diff_found = bool(compare_lines(kind, altered, ref))
        ok = same_ok and diff_found
        bad += not ok
        print('selftest %2d (%s/%s, line %d altered "%s" -> "%s": unaltered matches %s, altered rejected %s): %s'
              % (n, folder, name, hits[0] + 1, old.strip(), new.strip(), same_ok, diff_found, 'PASS' if ok else 'FAIL'))
    n += 1
    ok = status_problems('0', '2') != [] and status_problems('2', '2') == [] and status_problems('1', '2') != []
    bad += not ok
    print('selftest %2d (exit status of a control must equal the expected code): %s' % (n, 'PASS' if ok else 'FAIL'))
    print('OVERALL selftest: %s (%d cases)' % ('PASS' if bad == 0 else 'FAIL', n))
    return 0 if bad == 0 else 1


def main():
    if sys.argv[1:] == ['--selftest']:
        return selftest()
    ap = argparse.ArgumentParser()
    ap.add_argument('--bundle', required=True)
    ap.add_argument('--work', required=True)
    ap.add_argument('--mode', required=True, choices=('quick', 'full'))
    args = ap.parse_args()
    runs = []
    try:
        with open(os.path.join(args.bundle, 'verify_runs.txt'), encoding='utf-8') as f:
            for ln in f:
                parts = ln.split()
                if not parts or parts[0].startswith('#'):
                    continue
                name, folder, kind, expect, modes = parts[:5]
                if kind not in ('cert', 'control', 'float'):
                    print(f'setup error: unknown kind {kind} for {name}')
                    return 2
                if args.mode in modes.split(','):
                    runs.append((name, folder, kind, expect))
    except OSError as e:
        print(f'setup error: {e}')
        return 2
    if not runs:
        print('setup error: no runs selected')
        return 2
    bad = 0
    print(f'comparison ({args.mode}): {len(runs)} runs')
    for name, folder, kind, expect in runs:
        new_path = os.path.join(args.work, folder, 'logs', name + '.out')
        ref_path = os.path.join(args.bundle, folder, 'expected', name + '.out')
        st_path = os.path.join(args.work, 'status', name + '.status')
        if not (os.path.isfile(new_path) and os.path.isfile(ref_path) and os.path.isfile(st_path)):
            print(f'MISMATCH {name}: missing output, reference or status file')
            bad += 1
            continue
        with open(st_path, encoding='utf-8') as f:
            status = f.read().strip()
        problems = status_problems(status, expect)
        problems += compare_lines(kind, read_lines(new_path), read_lines(ref_path))
        if problems:
            bad += 1
            print(f'MISMATCH {name} ({kind}, exit {status}):')
            for pr in problems:
                print('   ', pr)
        else:
            print(f'MATCH {name} ({kind}, exit {status}, {len(read_lines(ref_path))} lines)')
    if bad:
        print(f'OVERALL verify: FAIL ({bad} of {len(runs)} runs do not match)')
        return 1
    print(f'OVERALL verify: PASS ({len(runs)} of {len(runs)} runs match)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
