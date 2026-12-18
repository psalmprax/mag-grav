"""Replay the Python result receipts and compare them with the tracked files.

The Node spectral chain already has this gate (omega/replay.mjs plus
omega/r32_verify_receipt.mjs): it regenerates every receipt in a temporary
directory and refuses to accept one whose counts or decisions moved. The
Python receipts had no equivalent, so results_r*.json could drift from the
code that produced them without any check noticing.

Each run_rNN.py is executed inside a throwaway copy of the repository, never
over the tracked files, and whatever artifacts it writes there are compared
with the committed originals.

Floating point gets the same tolerance rule the Node verifier uses,
tol = 1e-10 + 1e-9*|expected|, which absorbs libm and library differences
while the absolute floor covers roundoff-level residual diagnostics that
carry a large relative spread at a negligible magnitude (1.3e-14 against
3.6e-14 is agreement, not drift). Integers, booleans, strings, null and the
key sets are compared exactly: a changed count, verdict or structure is a
failure, which is the property worth protecting.

Usage:
    python verify_receipts.py            # every run_r*.py
    python verify_receipts.py 32 37      # only those rounds
"""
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
ARTIFACT_SUFFIXES = (".json", ".txt")
EMPTY_POLICY = {"provenance_paths": {}, "relative_tolerances": {}}
RELATIVE_TOLERANCE = 1e-9
# Fields a run asserts are zero: conservation residuals, ledger errors, drift.
# These carry a huge relative spread at a negligible magnitude, so they get an
# absolute floor. Nothing that reports a result may match this pattern.
NEAR_ZERO_FIELD = re.compile(
    r"residual|error|drift|discrepancy|mismatch|imbalance|deviation"
    r"|difference|constraint|violation",
    re.IGNORECASE)
NEAR_ZERO_FLOOR = 1e-9


def load_policy():
    """Declared concessions; absent file means the strict default everywhere."""
    path = ROOT / "receipt_policy.json"
    if not path.exists():
        return EMPTY_POLICY
    raw = json.loads(path.read_text())
    policy = {"provenance_paths": raw.get("provenance_paths", {}),
              "relative_tolerances": raw.get("relative_tolerances", {})}
    for name, entries in (("provenance", policy["provenance_paths"]),
                          ("tolerance", policy["relative_tolerances"])):
        for target in entries:
            print(f"policy: {name} concession declared for {target}")
    return policy


class Mismatch(Exception):
    pass


def compare(expected, actual, label="receipt", policy=None):
    """Raise Mismatch unless actual matches expected under the rules above."""
    policy = policy or EMPTY_POLICY
    if label in policy["provenance_paths"]:
        if set(actual or {}) != set(expected or {}):
            raise Mismatch(f"{label}: provenance key set differs")
        return
    override = policy["relative_tolerances"].get(label)
    if override is not None and isinstance(expected, (int, float)) \
            and not isinstance(expected, bool):
        tol = override["tolerance"] * max(abs(expected), 1.0)
        if not abs(actual - expected) <= tol:
            raise Mismatch(f"{label}: {actual!r} differs from {expected!r} by "
                           f"more than the declared {override['tolerance']:g}")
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
        # Relative only, with NO blanket absolute floor. A fixed floor of the
        # kind the Node verifier uses (1e-10 + 1e-9*|expected|) leaves every
        # value smaller than the floor unchecked, and this repository is full
        # of them: the R32 acceleration bound is 8.25e-21, so a floor of 1e-10
        # admits any change at all to the headline result. An absolute floor is
        # correct only where the quantity is meant to be zero, so it is applied
        # to residual-style fields alone, by name, and never to a result.
        tol = RELATIVE_TOLERANCE * abs(expected)
        if NEAR_ZERO_FIELD.search(label.rsplit(".", 1)[-1]):
            tol = max(tol, NEAR_ZERO_FLOOR)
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
        try:
            compare(8.251289188999069e-21, 8.252114317888958e-21, label)
        except Mismatch:
            continue
        raise SystemExit(f"control failed: verifier accepted a 1e-4 relative "
                         f"change to {label}, a result below any absolute floor")
    rejected = [
        {"values": [0.25, 1], "count": 12, "physicalSuccess": False,
         "note": "conditional"},                                    # value moved
        {"values": [0.254, 1], "count": 13, "physicalSuccess": False,
         "note": "conditional"},                                    # count moved
        {"values": [0.254, 1], "count": 12, "physicalSuccess": True,
         "note": "conditional"},                                    # verdict flipped
        {"values": [0.254, 1], "count": 12, "physicalSuccess": False,
         "note": "established"},                                    # wording changed
        {"values": [0.254, 1], "count": 12, "physicalSuccess": False},  # key dropped
        {"values": [0.254], "count": 12, "physicalSuccess": False,
         "note": "conditional"},                                    # length changed
    ]
    for candidate in rejected:
        try:
            compare(base, candidate)
        except Mismatch:
            continue
        raise SystemExit(f"control failed: verifier accepted {candidate!r}")
    for expected, actual in ((1.0, 1.1), (5, 5.0), (0.0, 1e-9), (False, 0)):
        try:
            compare(expected, actual)
        except Mismatch:
            continue
        raise SystemExit(f"control failed: verifier accepted {actual!r} "
                         f"for {expected!r}")
    print("controls: verifier rejects value, count, verdict, wording, key, "
          "length and type changes")


def snapshot(directory):
    return {p.name: p.stat().st_mtime_ns
            for p in directory.iterdir()
            if p.is_file() and p.suffix in ARTIFACT_SUFFIXES}


def main(argv):
    controls()
    policy = load_policy()
    scripts = sorted(ROOT.glob("run_r[0-9][0-9].py"))
    if argv:
        wanted = {a.zfill(2) for a in argv}
        scripts = [s for s in scripts if s.stem[-2:] in wanted]
        if not scripts:
            raise SystemExit(f"no run_r*.py matches {sorted(wanted)}")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    failures, checked, skipped = [], 0, []
    with tempfile.TemporaryDirectory(prefix="magrav-receipts-") as tmp:
        work = Path(tmp) / "repo"
        shutil.copytree(ROOT, work,
                        ignore=shutil.ignore_patterns(".git", "__pycache__",
                                                      ".pytest_cache"))
        for script in scripts:
            before = snapshot(work)
            start = time.monotonic()
            run = subprocess.run([sys.executable, script.name], cwd=work,
                                 env=env, capture_output=True, text=True)
            elapsed = time.monotonic() - start
            if run.returncode != 0:
                tail = (run.stderr or run.stdout).strip().splitlines()
                failures.append(f"{script.name}: exited {run.returncode}: "
                                f"{tail[-1] if tail else 'no output'}")
                continue
            after = snapshot(work)
            written = sorted(n for n, m in after.items() if before.get(n) != m)
            if not written:
                skipped.append(script.name)
                print(f"{script.name}: wrote no artifact ({elapsed:.1f}s)")
                continue
            for name in written:
                tracked = ROOT / name
                if not tracked.exists():
                    failures.append(f"{name}: written by {script.name} "
                                    f"but not tracked in the repository")
                    continue
                if name.endswith(".json"):
                    try:
                        compare(json.loads(tracked.read_text()),
                                json.loads((work / name).read_text()),
                                name, policy)
                    except Mismatch as exc:
                        failures.append(str(exc))
                        continue
                    except json.JSONDecodeError as exc:
                        failures.append(f"{name}: invalid JSON ({exc})")
                        continue
                elif (work / name).read_text() != tracked.read_text():
                    failures.append(f"{name}: text artifact differs from the "
                                    f"tracked file")
                    continue
                checked += 1
            print(f"{script.name}: {', '.join(written)} ({elapsed:.1f}s)")
    print()
    if skipped:
        print(f"{len(skipped)} script(s) wrote no artifact: "
              f"{', '.join(skipped)}")
    if failures:
        print(f"{len(failures)} receipt mismatch(es):")
        for f in failures:
            print(f"  {f}")
        return 1
    print(f"all {checked} regenerated receipts match the tracked files")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
