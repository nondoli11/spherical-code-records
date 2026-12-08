#!/usr/bin/env python3
"""
Standalone zero-dependency 100-digit Decimal verifier for spherical codes.

Uses the Python 3 standard library only (no NumPy or SciPy). For every file
`sc_<d>_<N>.txt`, verifies:
  1. Filename and format: 3 <= d <= 32, 2*d < N <= 1024, pure ASCII with
     Unix LF newlines only (no CR, no tabs), exact N lines of d comma-separated
     finite decimal coordinates (at most 128 characters per coordinate, matching
     https://spherical-codes.org/upload-code).
  2. Exact 100-digit spherical normalization:
       max_i | ||x_i||_2 - 1 | <= 1e-18   (raw decimal coordinates)
       max_i | ||x_i||_2 - 1 | <= 1e-14   (after IEEE-754 float64 round-trip)
  3. Exact 100-digit all-pairs maximum cosine M_raw over all N*(N-1)/2 pairs
     and IEEE-754 float64 round-trip maximum cosine M_fp64, checking:
       ceil12(M_raw) == ceil12(M_fp64)
     where ceil12 rounds up to 12 decimal places (ROUND_CEILING).
  4. Exact agreement with RESULTS.csv (when available): new_ceil12,
     new_exact_30dp, contacts_1e12, improvement_delta, and >= 1e-5 margin
     below live_cos_2026_12_08.
  5. Strict monotonicity within every dimension d represented in the verified
     set (both M_raw and ceil12 strictly increasing with N).

Usage:
  python3 verify.py codes/
  python3 verify.py codes/sc_18_123.txt
  python3 verify.py --selftest codes/
"""
import collections
import csv
from decimal import Decimal, InvalidOperation, ROUND_CEILING, getcontext
import math
import operator
import os
import re
import sys
import time

getcontext().prec = 100

QUANT12 = Decimal("0.000000000001")
MAX_RAW_NORM_ERR = Decimal("1e-18")
MAX_FP64_NORM_ERR = Decimal("1e-14")
MIN_IMPROVEMENT = Decimal("0.00001")
MAX_COORD_CHARS = 128
FILENAME_RE = re.compile(r"^sc_(\d+)_(\d+)\.txt$")
_MUL = operator.mul


def ceil12(val):
    return val.quantize(QUANT12, rounding=ROUND_CEILING)


def parse_filename(path):
    base = os.path.basename(path)
    m = FILENAME_RE.match(base)
    if not m:
        raise ValueError(f"{path}: filename must match sc_<d>_<N>.txt")
    d = int(m.group(1))
    n = int(m.group(2))
    if not (3 <= d <= 32):
        raise ValueError(f"{path}: dimension d={d} outside [3, 32]")
    if not (2 * d < n <= 1024):
        raise ValueError(f"{path}: point count N={n} outside ({2 * d}, 1024]")
    return d, n


def parse_code_bytes(raw_bytes, expected_d, expected_n, label="<memory>"):
    if b"\r" in raw_bytes:
        raise ValueError(f"{label}: carriage return (CR) found; Unix LF required")
    if b"\t" in raw_bytes:
        raise ValueError(f"{label}: tab character found")
    try:
        text = raw_bytes.decode("ascii")
    except UnicodeDecodeError as exc:
        raise ValueError(f"{label}: non-ASCII byte found: {exc}") from exc
    if not text.endswith("\n"):
        raise ValueError(f"{label}: missing trailing Unix newline")

    lines = text[:-1].split("\n")
    if len(lines) != expected_n:
        raise ValueError(f"{label}: expected {expected_n} lines, got {len(lines)}")

    pts_raw = []
    pts_fp64 = []
    for li, ln in enumerate(lines, 1):
        if not ln:
            raise ValueError(f"{label}: empty line at line {li}")
        toks = ln.split(",")
        if len(toks) != expected_d:
            raise ValueError(
                f"{label} line {li}: expected {expected_d} comma-separated coordinates, got {len(toks)}"
            )
        row_raw = []
        row_fp64 = []
        for ci, tok in enumerate(toks, 1):
            if not tok or tok != tok.strip() or any(ch.isspace() for ch in tok):
                raise ValueError(f"{label} line {li} col {ci}: invalid whitespace in token {tok!r}")
            if len(tok) > MAX_COORD_CHARS:
                raise ValueError(
                    f"{label} line {li} col {ci}: token length {len(tok)} exceeds {MAX_COORD_CHARS}"
                )
            try:
                fv = float(tok)
            except ValueError as exc:
                raise ValueError(f"{label} line {li} col {ci}: unparseable float {tok!r}") from exc
            if not math.isfinite(fv):
                raise ValueError(f"{label} line {li} col {ci}: non-finite float {tok!r}")
            try:
                dv = Decimal(tok)
            except InvalidOperation as exc:
                raise ValueError(f"{label} line {li} col {ci}: unparseable Decimal {tok!r}") from exc
            if not dv.is_finite():
                raise ValueError(f"{label} line {li} col {ci}: non-finite Decimal {tok!r}")
            row_raw.append(dv)
            row_fp64.append(Decimal.from_float(fv))
        pts_raw.append(row_raw)
        pts_fp64.append(row_fp64)

    return pts_raw, pts_fp64


def evaluate_points(pts):
    n = len(pts)
    one = Decimal(1)
    max_norm_err = Decimal(0)
    unit = []
    for v in pts:
        nrm_sq = sum(map(_MUL, v, v))
        if nrm_sq <= 0:
            raise ValueError("zero vector encountered")
        nrm = nrm_sq.sqrt()
        err = abs(nrm - one)
        if err > max_norm_err:
            max_norm_err = err
        inv = one / nrm
        unit.append([x * inv for x in v])

    max_cos = Decimal(-2)
    tight_pair = (0, 1)
    cos_vals = []
    for i in range(n):
        ui = unit[i]
        for j in range(i + 1, n):
            c = sum(map(_MUL, ui, unit[j]))
            cos_vals.append(c)
            if c > max_cos:
                max_cos = c
                tight_pair = (i, j)

    thresh12 = max_cos - QUANT12
    contacts_1e12 = sum(1 for c in cos_vals if c >= thresh12)
    return max_norm_err, max_cos, tight_pair, contacts_1e12


def verify_points(pts_raw, pts_fp64, d, n, expected_row=None, label="<memory>"):
    if len(pts_raw) != n or len(pts_fp64) != n:
        raise ValueError(f"{label}: expected {n} points")
    for idx, (vr, vf) in enumerate(zip(pts_raw, pts_fp64), 1):
        if len(vr) != d or len(vf) != d:
            raise ValueError(f"{label}: point {idx} does not have dimension {d}")

    raw_norm_err, raw_cos, tight_pair, contacts_raw = evaluate_points(pts_raw)
    fp64_norm_err, fp64_cos, _, contacts_fp64 = evaluate_points(pts_fp64)

    if raw_norm_err > MAX_RAW_NORM_ERR:
        raise ValueError(
            f"{label}: raw normalization error {raw_norm_err:.3e} exceeds {MAX_RAW_NORM_ERR:.1e}"
        )
    if fp64_norm_err > MAX_FP64_NORM_ERR:
        raise ValueError(
            f"{label}: float64 normalization error {fp64_norm_err:.3e} exceeds {MAX_FP64_NORM_ERR:.1e}"
        )

    raw_c12 = ceil12(raw_cos)
    fp64_c12 = ceil12(fp64_cos)
    if raw_c12 != fp64_c12:
        raise ValueError(
            f"{label}: ceil12 mismatch between raw ({raw_c12}) and float64 ({fp64_c12})"
        )

    exact_30dp = f"{raw_cos:.30f}"
    if expected_row is not None:
        exp_ceil12 = Decimal(expected_row["new_ceil12"])
        if raw_c12 != exp_ceil12:
            raise ValueError(
                f"{label}: ceil12 {raw_c12} != RESULTS.csv new_ceil12 {exp_ceil12}"
            )
        if exact_30dp != expected_row["new_exact_30dp"]:
            raise ValueError(
                f"{label}: exact 30dp {exact_30dp} != RESULTS.csv {expected_row['new_exact_30dp']}"
            )
        exp_contacts = int(expected_row["contacts_1e12"])
        if contacts_raw != exp_contacts:
            raise ValueError(
                f"{label}: contacts_1e12 {contacts_raw} != RESULTS.csv {exp_contacts}"
            )
        live_cos = Decimal(expected_row["live_cos_2026_12_08"])
        exp_delta = Decimal(expected_row["improvement_delta"])
        if raw_c12 - live_cos != exp_delta:
            raise ValueError(
                f"{label}: delta {raw_c12 - live_cos} != RESULTS.csv {exp_delta}"
            )
        if live_cos - raw_c12 < MIN_IMPROVEMENT:
            raise ValueError(
                f"{label}: improvement {live_cos - raw_c12} below minimum threshold {MIN_IMPROVEMENT}"
            )

    return {
        "d": d,
        "N": n,
        "raw_norm_err": raw_norm_err,
        "fp64_norm_err": fp64_norm_err,
        "raw_cos": raw_cos,
        "fp64_cos": fp64_cos,
        "raw_ceil12": raw_c12,
        "fp64_ceil12": fp64_c12,
        "exact_30dp": exact_30dp,
        "tight_pair": tight_pair,
        "contacts_raw": contacts_raw,
        "contacts_fp64": contacts_fp64,
    }


def verify_file(path, csv_map=None):
    d, n = parse_filename(path)
    with open(path, "rb") as fb:
        raw_bytes = fb.read()
    pts_raw, pts_fp64 = parse_code_bytes(raw_bytes, d, n, label=path)
    expected_row = csv_map.get((d, n)) if csv_map else None
    res = verify_points(pts_raw, pts_fp64, d, n, expected_row=expected_row, label=path)
    res["path"] = path
    return res, pts_raw, raw_bytes


def load_results_csv(csv_path):
    rows = {}
    with open(csv_path, "r", encoding="ascii", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            key = (int(row["d"]), int(row["N"]))
            if key in rows:
                raise ValueError(f"{csv_path}: duplicate key {key}")
            rows[key] = row
    return rows


def find_default_csv(paths):
    candidates = [
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "RESULTS.csv"),
    ]
    if paths:
        first_dir = os.path.dirname(os.path.abspath(paths[0]))
        candidates.append(os.path.join(first_dir, "RESULTS.csv"))
        candidates.append(os.path.join(os.path.dirname(first_dir), "RESULTS.csv"))
    for cand in candidates:
        if os.path.isfile(cand):
            return cand
    return None


def _sort_key(path):
    m = FILENAME_RE.match(os.path.basename(path))
    if m:
        return (0, int(m.group(1)), int(m.group(2)), path)
    return (1, 0, 0, path)


def collect_paths(args):
    if not args:
        args = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "codes")]
    paths = []
    for arg in args:
        if os.path.isdir(arg):
            for fn in sorted(os.listdir(arg)):
                if fn.endswith(".txt"):
                    paths.append(os.path.join(arg, fn))
        else:
            paths.append(arg)
    return sorted(paths, key=_sort_key)


def check_monotonicity(results):
    by_dim = collections.defaultdict(list)
    for r in results:
        by_dim[r["d"]].append(r)
    checked_pairs = 0
    for d in sorted(by_dim):
        rows = sorted(by_dim[d], key=lambda r: r["N"])
        for a, b in zip(rows, rows[1:]):
            if not (a["raw_cos"] < b["raw_cos"] and a["raw_ceil12"] < b["raw_ceil12"]):
                raise ValueError(
                    f"Monotonicity violation in d={d}: "
                    f"N={a['N']} ({a['raw_ceil12']}) >= N={b['N']} ({b['raw_ceil12']})"
                )
            checked_pairs += 1
    return checked_pairs


def run_selftest(paths, csv_map):
    # Choose the smallest valid file so the selftest completes quickly.
    chosen = min(paths, key=lambda p: os.path.getsize(p))
    d, n = parse_filename(chosen)
    base_name = os.path.basename(chosen)
    print(f"Running selftest using {base_name} (d={d}, N={n})...")

    passed = 0
    total = 0

    # 1. Positive control: unmodified code passes all checks.
    total += 1
    res, pts_raw, raw_bytes = verify_file(chosen, csv_map=csv_map)
    print(
        f"  [PASS {total}] positive control: {base_name} "
        f"ceil12={res['raw_ceil12']} raw_norm_err={res['raw_norm_err']:.2e}"
    )
    passed += 1

    # 2. Negative control: perturb tightest contact pair toward each other.
    total += 1
    i, j = res["tight_pair"]
    eps = Decimal("0.00001")
    pts_mod = [list(row) for row in pts_raw]
    for r in range(d):
        pts_mod[i][r] = pts_mod[i][r] + eps * pts_mod[j][r]
    nrm = sum(map(_MUL, pts_mod[i], pts_mod[i])).sqrt()
    pts_mod[i] = [v / nrm for v in pts_mod[i]]
    _, mod_cos, _, _ = evaluate_points(pts_mod)
    diff = mod_cos - res["raw_cos"]
    if diff <= Decimal("1e-7"):
        raise AssertionError(f"Perturbed tightest pair failed to increase cosine: diff={diff}")
    # Also confirm RESULTS.csv cross-check rejects the perturbed code when CSV is loaded.
    if csv_map and (d, n) in csv_map:
        pts_mod_fp64 = [[Decimal.from_float(float(v)) for v in row] for row in pts_mod]
        try:
            verify_points(pts_mod, pts_mod_fp64, d, n, expected_row=csv_map[(d, n)], label="perturbed")
            raise AssertionError("Perturbed code unexpectedly matched RESULTS.csv")
        except ValueError:
            pass
    print(
        f"  [PASS {total}] negative control (perturbed tightest pair {list(res['tight_pair'])}): "
        f"cosine increased by {diff:+.12f} and rejected against RESULTS.csv"
    )
    passed += 1

    # 3. Negative control: non-unit vector rejected.
    total += 1
    pts_bad_norm = [list(row) for row in pts_raw]
    scale = Decimal("1.000000000001")
    pts_bad_norm[0] = [v * scale for v in pts_bad_norm[0]]
    pts_bad_norm_f64 = [[Decimal.from_float(float(v)) for v in row] for row in pts_bad_norm]
    try:
        verify_points(pts_bad_norm, pts_bad_norm_f64, d, n, expected_row=None, label="bad_norm")
        raise AssertionError("Non-unit vector was not rejected")
    except ValueError as exc:
        print(f"  [PASS {total}] negative control (non-unit vector): rejected ({exc})")
        passed += 1

    # 4. Negative control: wrong point count rejected.
    total += 1
    lines = raw_bytes.decode("ascii")[:-1].split("\n")
    short_bytes = ("\n".join(lines[:-1]) + "\n").encode("ascii")
    try:
        parse_code_bytes(short_bytes, d, n, label="short_file")
        raise AssertionError("Wrong point count was not rejected")
    except ValueError as exc:
        print(f"  [PASS {total}] negative control (wrong point count): rejected ({exc})")
        passed += 1

    # 5. Negative control: non-finite token (NaN) rejected.
    total += 1
    bad_toks = lines[0].split(",")
    bad_toks[0] = "NaN"
    nan_bytes = ("\n".join([",".join(bad_toks)] + lines[1:]) + "\n").encode("ascii")
    try:
        parse_code_bytes(nan_bytes, d, n, label="nan_token")
        raise AssertionError("NaN token was not rejected")
    except ValueError as exc:
        print(f"  [PASS {total}] negative control (NaN token): rejected ({exc})")
        passed += 1

    # 6. Negative control: non-finite token (Inf) rejected.
    total += 1
    bad_toks[0] = "Inf"
    inf_bytes = ("\n".join([",".join(bad_toks)] + lines[1:]) + "\n").encode("ascii")
    try:
        parse_code_bytes(inf_bytes, d, n, label="inf_token")
        raise AssertionError("Inf token was not rejected")
    except ValueError as exc:
        print(f"  [PASS {total}] negative control (Inf token): rejected ({exc})")
        passed += 1

    # 7. Negative control: wrong coordinate count rejected.
    total += 1
    short_row = ",".join(lines[0].split(",")[:-1])
    bad_dim_bytes = ("\n".join([short_row] + lines[1:]) + "\n").encode("ascii")
    try:
        parse_code_bytes(bad_dim_bytes, d, n, label="bad_dim")
        raise AssertionError("Wrong coordinate count was not rejected")
    except ValueError as exc:
        print(f"  [PASS {total}] negative control (wrong coordinate count): rejected ({exc})")
        passed += 1

    # 8. Negative control: CRLF / tab formatting rejected.
    total += 1
    crlf_bytes = raw_bytes.replace(b"\n", b"\r\n", 1)
    try:
        parse_code_bytes(crlf_bytes, d, n, label="crlf_file")
        raise AssertionError("CRLF line ending was not rejected")
    except ValueError as exc:
        print(f"  [PASS {total}] negative control (CRLF line ending): rejected ({exc})")
        passed += 1

    print(
        f"\nSELFTEST SUMMARY: {passed}/{total} PASS "
        f"(1 positive + {total - 1} negative controls)"
    )


def main(argv):
    args = list(argv[1:])
    selftest = False
    csv_override = None
    no_csv = False
    positional = []

    i = 0
    while i < len(args):
        tok = args[i]
        if tok == "--selftest":
            selftest = True
            i += 1
        elif tok == "--no-csv":
            no_csv = True
            i += 1
        elif tok == "--csv":
            if i + 1 >= len(args):
                print("ERROR: --csv requires a file path", file=sys.stderr)
                return 2
            csv_override = args[i + 1]
            i += 2
        elif tok in ("-h", "--help"):
            print(__doc__.strip())
            return 0
        else:
            positional.append(tok)
            i += 1

    paths = collect_paths(positional)
    if not paths:
        print("ERROR: no spherical code .txt files found.", file=sys.stderr)
        return 1

    csv_map = None
    csv_path = None
    if not no_csv:
        csv_path = csv_override or find_default_csv(paths)
        if csv_path is not None:
            csv_map = load_results_csv(csv_path)

    if selftest:
        run_selftest(paths, csv_map)
        return 0

    t0 = time.time()
    results = []
    failed = 0
    total = len(paths)
    csv_matched = 0

    for idx, path in enumerate(paths, 1):
        rel = os.path.basename(path)
        try:
            res, _, _ = verify_file(path, csv_map=csv_map)
            results.append(res)
            in_csv = csv_map is not None and (res["d"], res["N"]) in csv_map
            if in_csv:
                csv_matched += 1
            tag = "csv=OK" if in_csv else "csv=skip"
            print(
                f"[PASS {idx:2d}/{total}] {rel:14s} "
                f"d={res['d']:2d} N={res['N']:3d} "
                f"ceil12={res['raw_ceil12']} "
                f"raw_err={res['raw_norm_err']:.2e} "
                f"fp64_err={res['fp64_norm_err']:.2e} "
                f"c12={res['contacts_raw']:4d} {tag}",
                flush=True,
            )
        except Exception as exc:
            failed += 1
            print(f"[FAIL {idx:2d}/{total}] {rel}: {exc}", file=sys.stderr, flush=True)

    mono_pairs = 0
    if failed == 0:
        try:
            mono_pairs = check_monotonicity(results)
        except Exception as exc:
            failed += 1
            print(f"[FAIL] Monotonicity check: {exc}", file=sys.stderr, flush=True)

    # If a full directory was checked against RESULTS.csv, ensure no CSV entry is missing.
    if failed == 0 and csv_map is not None and len(positional) <= 1:
        is_dir_mode = (not positional) or os.path.isdir(positional[0])
        if is_dir_mode and csv_matched != len(csv_map):
            failed += 1
            print(
                f"[FAIL] RESULTS.csv has {len(csv_map)} rows, but directory matched {csv_matched}",
                file=sys.stderr,
                flush=True,
            )

    elapsed = time.time() - t0
    worst_raw = max((r["raw_norm_err"] for r in results), default=Decimal(0))
    worst_fp64 = max((r["fp64_norm_err"] for r in results), default=Decimal(0))
    print(
        f"\nSUMMARY: {len(results)}/{total} PASS, {failed} FAIL | "
        f"monotonicity={mono_pairs} pairs OK | "
        f"worst_raw_norm_err={worst_raw:.2e} | worst_fp64_norm_err={worst_fp64:.2e} | "
        f"elapsed={elapsed:.2f}s"
    )
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
