"""Replay the Python result receipts and compare them with the tracked files.

The Node spectral chain already has this gate (omega/replay.mjs plus
omega/r32_verify_receipt.mjs): it regenerates every receipt in a temporary
directory and refuses to accept one whose counts or decisions moved. The
Python receipts had no equivalent, so a tracked result could drift from the
code that produced it without any check noticing.

Three kinds of generator are replayed, always inside a throwaway copy of the
repository and never over the tracked files:

  * run_rNN.py scripts that write their artifacts to disk;
  * run_rNN.py scripts that print one JSON document, whose tracked receipt was
    made by redirecting that output (STDOUT_RECEIPTS);
  * modules run with ``python -m`` that print one JSON document
    (MODULE_RECEIPTS).

Comparison rule. Integers, booleans, strings, null and key sets are compared
exactly: a changed count, verdict or structure is a failure. Floating point is
compared RELATIVELY, tol = 1e-9 * |expected|, with no blanket absolute floor.

That last point is deliberate. The Node verifier used to compare with
tol = 1e-10 + 1e-9*|expected|, and an early draft of this gate copied it. A
flat floor leaves every value smaller than the floor unchecked, and this
repository reports results far below 1e-10: the R32 acceleration bound is
8.25e-21, so that rule admits any change at all to the headline figure. A
tampered bound passed that draft. Both verifiers now use the rule below.

An absolute floor is correct only where a quantity is meant to be zero, so it
is granted in two narrow ways and never to a result:

  * by field name, to residual-style diagnostics (NEAR_ZERO_FIELD);
  * by declaration in receipt_policy.json, to a named value that is zero in
    exact arithmetic and prints as roundoff noise (structural_zeros).

A looser relative tolerance is granted only by declaration, with its reason
(relative_tolerances): to one value, or with * and ? to a family of values
that share the reason, such as every number that comes out of a least-squares
fit. It is capped at one percent, beyond which nothing is being compared.

Usage:
    python verify_receipts.py                 # everything
    python verify_receipts.py 32 37           # only run_r32.py and run_r37.py
    python verify_receipts.py omega.r34       # only that module receipt
"""
from fnmatch import fnmatchcase
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
ARTIFACT_SUFFIXES = (".json", ".txt", ".csv")

# Scripts that print their receipt instead of writing it. The tracked file was
# produced by redirecting stdout, so the replay has to compare stdout with it.
STDOUT_RECEIPTS = {
    "run_r04.py": "results.json",
    "run_r05.py": "results_r05.json",
    "run_r06.py": "results_r06.json",
    "run_r08.py": "results_r08.json",
    "run_r09.py": "results_r09.json",
    "run_r10.py": "results_r10.json",
}
# Modules whose ``python -m`` output is tracked as a receipt.
MODULE_RECEIPTS = {
    "omega.r34": "omega/r34_results.json",
    "omega.priority_bounds": "omega/priority_bounds_results.json",
    "omega.max_sphere": "omega/max_sphere_results.json",
    "omega.max_cone": "omega/max_cone_results.json",
}

EMPTY_POLICY = {"provenance_paths": {}, "relative_tolerances": {},
                "structural_zeros": {}}
RELATIVE_TOLERANCE = 1e-9
WIDEST_DECLARED_TOLERANCE = 1e-2
# Fields a run asserts are zero: conservation residuals, ledger errors, drift.
# These carry a huge relative spread at a negligible magnitude, so they get an
# absolute floor. Nothing that reports a result may match this pattern, and a
# name is weak evidence: "standard_error" is a statistic and "difference" is
# as often a physical result as a convergence check, so the first is excluded
# and the second is not matched at all. A difference that really is a
# diagnostic is declared by path in receipt_policy.json instead.
NEAR_ZERO_FIELD = re.compile(
    r"residual|(?<!standard_)(?<!standard)error|drift|discrepancy|mismatch"
    r"|imbalance|deviation|constraint|violation",
    re.IGNORECASE)
NEAR_ZERO_FLOOR = 1e-9
LIST_INDEX = re.compile(r"\[\d+\]")


def load_policy(announce=True):
    """Declared concessions; absent file means the strict default everywhere."""
    path = ROOT / "receipt_policy.json"
    if not path.exists():
        return EMPTY_POLICY
    raw = json.loads(path.read_text())
    policy = {key: raw.get(key, {}) for key in EMPTY_POLICY}
    for target, entry in policy["structural_zeros"].items():
        floor = entry.get("floor")
        if isinstance(floor, bool) or not isinstance(floor, (int, float)) \
                or not 0 < floor <= NEAR_ZERO_FLOOR:
            raise SystemExit(f"policy: structural zero {target} needs a floor "
                             f"in (0, {NEAR_ZERO_FLOOR:g}]")
    for target, entry in policy["relative_tolerances"].items():
        tolerance = entry.get("tolerance")
        if isinstance(tolerance, bool) or not isinstance(tolerance, (int, float)) \
                or not RELATIVE_TOLERANCE < tolerance <= WIDEST_DECLARED_TOLERANCE \
                or not str(entry.get("reason", "")).strip():
            raise SystemExit(f"policy: tolerance for {target} needs a reason and a "
                             f"value in ({RELATIVE_TOLERANCE:g}, "
                             f"{WIDEST_DECLARED_TOLERANCE:g}]")
    if announce:
        for name, key in (("provenance", "provenance_paths"),
                          ("tolerance", "relative_tolerances"),
                          ("structural zero", "structural_zeros")):
            for target in policy[key]:
                print(f"policy: {name} concession declared for {target}")
    return policy


class Mismatch(Exception):
    pass


def structural_floor(label, policy):
    """Declared floor for a value that is zero in exact arithmetic, else 0."""
    plain = LIST_INDEX.sub("", label)
    for pattern, entry in policy["structural_zeros"].items():
        if fnmatchcase(plain, pattern):
            return entry["floor"]
    return 0.0


def declared_tolerance(label, policy):
    """Declared relative tolerance for a value, else the strict default.

    A declaration names one value or, with * and ?, a family of them. List
    indices are ignored, as for structural zeros. Where several declarations
    match, the widest applies.
    """
    plain = LIST_INDEX.sub("", label)
    return max((entry["tolerance"]
                for pattern, entry in policy["relative_tolerances"].items()
                if fnmatchcase(plain, pattern)), default=RELATIVE_TOLERANCE)


def compare(expected, actual, label="receipt", policy=None):
    """Raise Mismatch unless actual matches expected under the rules above."""
    policy = policy or EMPTY_POLICY
    if label in policy["provenance_paths"]:
        if set(actual or {}) != set(expected or {}):
            raise Mismatch(f"{label}: provenance key set differs")
        return
    if isinstance(expected, bool) or expected is None:
        if actual is not expected:
            raise Mismatch(f"{label}: expected {expected!r}, got {actual!r}")
    elif isinstance(expected, int):
        if isinstance(actual, bool) or not isinstance(actual, int) or actual != expected:
            raise Mismatch(f"{label}: expected integer {expected}, got {actual!r}")
    elif isinstance(expected, float):
        if isinstance(actual, bool) or not isinstance(actual, (int, float)):
            raise Mismatch(f"{label}: expected a number, got {actual!r}")
        tol = declared_tolerance(label, policy) * abs(expected)
        if NEAR_ZERO_FIELD.search(label.rsplit(".", 1)[-1]):
            tol = max(tol, NEAR_ZERO_FLOOR)
        tol = max(tol, structural_floor(label, policy))
        if not abs(actual - expected) <= tol:
            raise Mismatch(f"{label}: {actual!r} differs from {expected!r} "
                           f"by more than {tol:g}")
    elif isinstance(expected, str):
        if actual != expected:
            raise Mismatch(f"{label}: expected {expected!r}, got {actual!r}")
    elif isinstance(expected, list):
        if not isinstance(actual, list):
            raise Mismatch(f"{label}: expected a list, got {type(actual).__name__}")
        if len(actual) != len(expected):
            raise Mismatch(f"{label}: length {len(actual)}, expected {len(expected)}")
        for i, (e, a) in enumerate(zip(expected, actual)):
            compare(e, a, f"{label}[{i}]", policy)
    elif isinstance(expected, dict):
        if not isinstance(actual, dict):
            raise Mismatch(f"{label}: expected an object, got {type(actual).__name__}")
        if set(actual) != set(expected):
            missing = sorted(set(expected) - set(actual))
            added = sorted(set(actual) - set(expected))
            raise Mismatch(f"{label}: keys differ (missing {missing}, added {added})")
        for key in sorted(expected):
            compare(expected[key], actual[key], f"{label}.{key}", policy)
    else:
        raise Mismatch(f"{label}: unsupported type {type(expected).__name__}")


def rejects(expected, actual, label="receipt", policy=None):
    try:
        compare(expected, actual, label, policy)
    except Mismatch:
        return True
    return False


def controls():
    """The verifier must reject near-misses, not merely accept matches."""
    base = {"values": [0.254, 1], "count": 12, "physicalSuccess": False,
            "note": "conditional"}
    compare(base, {"values": [0.254000000001, 1], "count": 12,
                   "physicalSuccess": False, "note": "conditional"})
    # A residual-named field tolerates roundoff spread at negligible magnitude.
    compare(1.33e-14, 3.56e-14, "run.max_energy_residual")
    # A result of the same magnitude does NOT: this is the regression that let
    # a tampered R32 acceleration bound through an absolute-floor rule.
    for label in ("run.bound_m_s2", "run.scalar_acceleration_outward_m_s2"):
        if not rejects(8.251289188999069e-21, 8.252114317888958e-21, label):
            raise SystemExit(f"control failed: verifier accepted a 1e-4 relative "
                             f"change to {label}, a result below any absolute floor")
    for candidate in (
            {"values": [0.25, 1], "count": 12, "physicalSuccess": False,
             "note": "conditional"},                                # value moved
            {"values": [0.254, 1], "count": 13, "physicalSuccess": False,
             "note": "conditional"},                                # count moved
            {"values": [0.254, 1], "count": 12, "physicalSuccess": True,
             "note": "conditional"},                                # verdict flipped
            {"values": [0.254, 1], "count": 12, "physicalSuccess": False,
             "note": "established"},                                # wording changed
            {"values": [0.254, 1], "count": 12, "physicalSuccess": False},  # key dropped
            {"values": [0.254], "count": 12, "physicalSuccess": False,
             "note": "conditional"}):                               # length changed
        if not rejects(base, candidate):
            raise SystemExit(f"control failed: verifier accepted {candidate!r}")
    for expected, actual in ((1.0, 1.1), (5, 5.0), (0.0, 1e-9), (False, 0)):
        if not rejects(expected, actual):
            raise SystemExit(f"control failed: verifier accepted {actual!r} "
                             f"for {expected!r}")
    # A name is not enough to earn the floor: a standard error and a physical
    # difference are results, however small.
    for label in ("run.fit.standard_error", "run.fit.standardError",
                  "run.difference_N", "run.axisToEquatorialAccelerationDifference"):
        if not rejects(5.7735e-10, 5.9e-10, label):
            raise SystemExit(f"control failed: {label} was floored as a residual")
    # A declared structural zero tolerates roundoff, on list elements too, but
    # only on the declared path and only below its declared floor.
    declared = {**EMPTY_POLICY, "structural_zeros": {
        "run.*.chi_squared": {"floor": 1e-20},
        "run.populations": {"floor": 1e-30}}}
    compare(4.36e-29, 5.31e-29, "run.fit.chi_squared", declared)
    compare([0.5, 5.4e-38], [0.5, 9.2e-318], "run.populations", declared)
    for expected, actual, label in (
            (4.36e-29, 5.31e-29, "run.fit.other"),           # undeclared path
            (4.36e-29, 5.31e-19, "run.fit.chi_squared"),     # above the floor
            ([0.5, 5.2e-19], [0.5, 5.3e-19], "run.populations")):  # real value
        if not rejects(expected, actual, label, declared):
            raise SystemExit(f"control failed: structural-zero policy accepted "
                             f"{actual!r} for {expected!r} at {label}")
    # A declared relative tolerance loosens the declared family only, list
    # elements included, takes the widest matching declaration, and still
    # rejects a change beyond what was declared.
    loosened = {**EMPTY_POLICY, "relative_tolerances": {
        "run.fitted.*": {"tolerance": 1e-6},
        "run.fitted.*.at_*": {"tolerance": 1e-5}}}
    compare(0.533135, 0.533135 * (1 + 5e-7), "run.fitted.cone.coefficient", loosened)
    compare([0.04], [0.04 * (1 + 5e-6)], "run.fitted.cone.at_rho", loosened)
    for expected, actual, label in (
            (0.533135, 0.533135 * (1 + 5e-7), "run.exact.cone.coefficient"),   # undeclared
            (0.533135, 0.533135 * (1 + 5e-6), "run.fitted.cone.coefficient"),  # too far
            ([0.04], [0.04 * (1 + 5e-5)], "run.fitted.cone.at_rho")):          # too far
        if not rejects(expected, actual, label, loosened):
            raise SystemExit(f"control failed: tolerance policy accepted "
                             f"{actual!r} for {expected!r} at {label}")
    print("controls: verifier rejects value, count, verdict, wording, key, "
          "length and type changes, and confines every absolute floor and "
          "every declared tolerance")


def snapshot(directory):
    return {p.name: p.stat().st_mtime_ns
            for p in directory.iterdir()
            if p.is_file() and p.suffix in ARTIFACT_SUFFIXES}


def check_json(tracked, fresh_text, name, policy, failures):
    """Compare one regenerated JSON document; return True when it matches."""
    if not tracked.exists():
        failures.append(f"{name}: regenerated but not tracked in the repository")
        return False
    try:
        compare(json.loads(tracked.read_text()), json.loads(fresh_text),
                name, policy)
    except Mismatch as exc:
        failures.append(str(exc))
        return False
    except json.JSONDecodeError as exc:
        failures.append(f"{name}: invalid JSON ({exc})")
        return False
    return True


def main(argv):
    controls()
    policy = load_policy()
    scripts = sorted(ROOT.glob("run_r[0-9][0-9].py"))
    modules = sorted(MODULE_RECEIPTS)
    if argv:
        rounds = {a.zfill(2) for a in argv if a.isdigit()}
        named = {a for a in argv if not a.isdigit()}
        unknown = named - set(MODULE_RECEIPTS)
        scripts = [s for s in scripts if s.stem[-2:] in rounds]
        modules = [m for m in modules if m in named]
        if unknown or len(scripts) != len(rounds):
            raise SystemExit(f"no generator matches some of {sorted(argv)}")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    failures, checked, silent = [], 0, []
    with tempfile.TemporaryDirectory(prefix="magrav-receipts-") as tmp:
        work = Path(tmp) / "repo"
        shutil.copytree(ROOT, work,
                        ignore=shutil.ignore_patterns(".git", "__pycache__",
                                                      ".pytest_cache"))
        jobs = [(s.name, [sys.executable, s.name], STDOUT_RECEIPTS.get(s.name))
                for s in scripts]
        jobs += [(m, [sys.executable, "-m", m], MODULE_RECEIPTS[m]) for m in modules]
        for name, command, stdout_receipt in jobs:
            before = snapshot(work)
            start = time.monotonic()
            run = subprocess.run(command, cwd=work, env=env,
                                 capture_output=True, text=True)
            elapsed = time.monotonic() - start
            if run.returncode != 0:
                tail = (run.stderr or run.stdout).strip().splitlines()
                failures.append(f"{name}: exited {run.returncode}: "
                                f"{tail[-1] if tail else 'no output'}")
                continue
            after = snapshot(work)
            written = sorted(n for n, m in after.items() if before.get(n) != m)
            for artifact in written:
                tracked = ROOT / artifact
                if artifact.endswith(".json"):
                    ok = check_json(tracked, (work / artifact).read_text(),
                                    artifact, policy, failures)
                elif not tracked.exists():
                    failures.append(f"{artifact}: written by {name} but not "
                                    f"tracked in the repository")
                    ok = False
                else:
                    ok = (work / artifact).read_text() == tracked.read_text()
                    if not ok:
                        failures.append(f"{artifact}: text artifact differs "
                                        f"from the tracked file")
                checked += ok
            if stdout_receipt:
                checked += check_json(ROOT / stdout_receipt, run.stdout,
                                      stdout_receipt, policy, failures)
                written.append(f"{stdout_receipt} (stdout)")
            if not written:
                silent.append(name)
            print(f"{name}: {', '.join(written) or 'no artifact'} ({elapsed:.1f}s)")
    print()
    if silent:
        failures.append(f"{len(silent)} generator(s) produced nothing to "
                        f"check: {', '.join(silent)}")
    if failures:
        print(f"{checked} receipts match; {len(failures)} finding(s):")
        for f in failures:
            print(f"  {f}")
        return 1
    print(f"all {checked} regenerated receipts match the tracked files")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
