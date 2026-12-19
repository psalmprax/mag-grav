"""Check the preserved verification logs against log_manifest.json.

The README says the historical verification logs are preserved. Nothing
enforced that: a log could be edited or dropped and no gate would notice. The
manifest records the size and SHA-256 of every tracked file whose path starts
with ``verification`` or ``baseline``, and this script checks them.

It also records what the logs are, because several of them read as copies of
one another and are not. A pair such as verification_r14.txt and
baseline_r15.txt has the same size and the same lines except one: the elapsed
time. They are two separate runs of the same suite, the verification run of
one round and the baseline run of the next, so each is the only record of its
run. The manifest lists those sets under "reruns" so that nobody removes one
as a duplicate of the other. The only byte-identical logs are the two-byte
exit-status files, listed under "identical".

Hashes are taken after converting CRLF to LF, so a checkout that rewrites line
endings still passes.

Usage:
    python verify_logs.py            # check; exit 1 on any finding
    python verify_logs.py --write    # rebuild the manifest from the logs present
"""
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parent
MANIFEST = "log_manifest.json"
PREFIXES = ("verification", "baseline")
ELAPSED = re.compile(rb"^Ran (\d+) tests? in [0-9.]+s$", re.MULTILINE)


def log_paths(root=ROOT):
    """Repository-relative paths of the log files present, sorted."""
    found = []
    for entry in sorted(root.iterdir()):
        if not entry.name.startswith(PREFIXES):
            continue
        files = [entry] if entry.is_file() else sorted(p for p in entry.rglob("*") if p.is_file())
        found += [p.relative_to(root).as_posix() for p in files if p.suffix != ".py"]
    return sorted(found)


def content(path):
    """File bytes with CRLF folded to LF."""
    return Path(path).read_bytes().replace(b"\r\n", b"\n")


def without_elapsed_time(data):
    """The log with the unittest elapsed time blanked; the test count stays."""
    return ELAPSED.sub(lambda match: b"Ran " + match.group(1) + b" tests in <elapsed>", data)


def _groups(keyed):
    groups = {}
    for path, key in keyed:
        groups.setdefault(key, []).append(path)
    return sorted(sorted(paths) for paths in groups.values() if len(paths) > 1)


def build(root=ROOT):
    """The manifest for the logs now present under root."""
    paths = log_paths(root)
    data = {path: content(root / path) for path in paths}
    identical = _groups((path, raw) for path, raw in data.items())
    copies = {path for group in identical for path in group}
    reruns = [group for group in _groups((path, without_elapsed_time(raw)) for path, raw in data.items())
              if not set(group) <= copies]
    return dict(
        comment=["Size and SHA-256 (after CRLF to LF) of every preserved verification log.",
                 "reruns: logs equal apart from the elapsed-time line. Each is a separate run of the same",
                 "suite, not a copy. identical: byte-identical logs. Rebuild with python verify_logs.py --write."],
        files={path: dict(bytes=len(raw), sha256=sha256(raw).hexdigest()) for path, raw in data.items()},
        identical=identical,
        reruns=reruns)


def check(root=ROOT, manifest=None):
    """Findings as a list of strings; empty when every recorded log is intact."""
    if manifest is None:
        manifest = json.loads((root / MANIFEST).read_text())
    findings, data = [], {}
    for path, recorded in sorted(manifest["files"].items()):
        target = root / path
        if not target.is_file():
            findings.append(f"{path}: recorded in the manifest but missing")
            continue
        data[path] = raw = content(target)
        if len(raw) != recorded["bytes"] or sha256(raw).hexdigest() != recorded["sha256"]:
            findings.append(f"{path}: differs from the recorded log")
    for group in manifest["identical"]:
        present = [data[path] for path in group if path in data]
        if len(set(present)) > 1:
            findings.append(f"{', '.join(group)}: recorded as identical but differ")
    for group in manifest["reruns"]:
        present = [path for path in group if path in data]
        if len({without_elapsed_time(data[path]) for path in present}) > 1:
            findings.append(f"{', '.join(group)}: recorded as reruns but differ beyond the elapsed time")
        if len(present) > 1 and len({data[path] for path in present}) == 1:
            findings.append(f"{', '.join(group)}: recorded as separate runs but are byte-identical")
    return findings


def unlisted(root=ROOT, manifest=None):
    """Logs present but not yet in the manifest. Reported, not failed."""
    if manifest is None:
        manifest = json.loads((root / MANIFEST).read_text())
    return [path for path in log_paths(root) if path not in manifest["files"]]


def main(argv):
    if argv == ["--write"]:
        manifest = build()
        (ROOT / MANIFEST).write_text(json.dumps(manifest, indent=1) + "\n")
        print(f"wrote {MANIFEST}: {len(manifest['files'])} logs, {len(manifest['reruns'])} sets of reruns, "
              f"{len(manifest['identical'])} sets of identical files")
        return 0
    if argv:
        raise SystemExit("usage: python verify_logs.py [--write]")
    manifest = json.loads((ROOT / MANIFEST).read_text())
    findings = check(ROOT, manifest)
    extra = unlisted(ROOT, manifest)
    if extra:
        print(f"note: {len(extra)} log(s) not in the manifest yet (python verify_logs.py --write): "
              f"{', '.join(extra)}")
    if findings:
        print(f"{len(findings)} finding(s):")
        for finding in findings:
            print(f"  {finding}")
        return 1
    print(f"all {len(manifest['files'])} preserved logs match the manifest")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
