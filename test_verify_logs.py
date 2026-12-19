"""Checks of verify_logs.py and of what log_manifest.json says about the logs."""
import json
from pathlib import Path
import tempfile
import unittest

import verify_logs as v


class Manifest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manifest = json.loads((v.ROOT / v.MANIFEST).read_text())

    def test_every_recorded_log_is_intact(self):
        self.assertEqual(v.check(), [])
        # 107 logs and 1,527,766 bytes when the manifest was first written; later rounds add to it.
        self.assertGreaterEqual(len(self.manifest["files"]), 107)
        self.assertGreaterEqual(sum(entry["bytes"] for entry in self.manifest["files"].values()), 1527766)

    def test_manifest_is_what_the_logs_give(self):
        # Logs added later are reported by the tool, not failed, so compare
        # only what the manifest claims to cover.
        built = v.build()
        for key in ("identical", "reruns"):
            listed = [group for group in built[key] if set(group) <= set(self.manifest["files"])]
            self.assertEqual(listed, self.manifest[key], key)
        for path, entry in self.manifest["files"].items():
            self.assertEqual(built["files"][path], entry, path)

    def test_only_the_exit_status_files_are_copies(self):
        # No log of any length is a byte copy of another: the only identical
        # files are the two-byte exit statuses, 22 of them at first writing.
        self.assertEqual(len(self.manifest["identical"]), 1)
        (group,) = self.manifest["identical"]
        self.assertGreaterEqual(len(group), 22)
        for path in group:
            self.assertEqual(v.content(v.ROOT / path), b"0\n", path)

    def test_reruns_are_separate_runs_that_differ_in_the_elapsed_time_only(self):
        self.assertGreaterEqual(len(self.manifest["reruns"]), 12)
        repeated = 0
        for group in self.manifest["reruns"]:
            self.assertEqual(len(group), 2)
            first, second = (v.content(v.ROOT / path) for path in group)
            self.assertNotEqual(first, second, group)
            differing = [(a, b) for a, b in zip(first.split(b"\n"), second.split(b"\n")) if a != b]
            self.assertEqual(len(differing), 1, group)
            for line in differing[0]:
                self.assertRegex(line, rb"^Ran \d+ tests in [0-9.]+s$")
            # Same suite: the same number of tests ran.
            self.assertEqual(differing[0][0].split()[1], differing[0][1].split()[1])
            repeated += self.manifest["files"][group[1]]["bytes"]
        self.assertGreaterEqual(repeated, 355906)                         # bytes in the second log of each pair


class Tool(unittest.TestCase):
    def test_elapsed_time_is_the_only_thing_blanked(self):
        log = b"test_a ... ok\nRan 334 tests in 10.936s\n\nOK\n"
        self.assertEqual(v.without_elapsed_time(log), b"test_a ... ok\nRan 334 tests in <elapsed>\n\nOK\n")
        self.assertEqual(v.without_elapsed_time(b"Ran 1 test in 0.001s"), b"Ran 1 tests in <elapsed>")
        # A different test count is a different log.
        self.assertNotEqual(v.without_elapsed_time(b"Ran 334 tests in 1.0s"),
                            v.without_elapsed_time(b"Ran 335 tests in 1.0s"))
        # Text that merely mentions a time is left alone.
        for other in (b"finished in 10.936s", b"  Ran 3 tests in 1.0s", b"Ran 3 tests in 1.0s and more"):
            self.assertEqual(v.without_elapsed_time(other), other)

    def test_a_changed_missing_or_miscalled_log_is_found(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "verification_r01.txt").write_bytes(b"test_a ... ok\nRan 2 tests in 1.000s\n\nOK\n")
            (root / "baseline_r02.txt").write_bytes(b"test_a ... ok\nRan 2 tests in 1.500s\n\nOK\n")
            (root / "verification_r01.exit").write_bytes(b"0\n")
            (root / "baseline_r02.exit").write_bytes(b"0\n")
            (root / "verification_dir").mkdir()
            (root / "verification_dir" / "shard.txt").write_bytes(b"line\r\n")
            (root / "other.txt").write_bytes(b"not a log\n")
            (root / "verification_tool.py").write_bytes(b"# code, not a log\n")
            manifest = v.build(root)
            self.assertEqual(sorted(manifest["files"]),
                             ["baseline_r02.exit", "baseline_r02.txt", "verification_dir/shard.txt",
                              "verification_r01.exit", "verification_r01.txt"])
            self.assertEqual(manifest["reruns"], [["baseline_r02.txt", "verification_r01.txt"]])
            self.assertEqual(manifest["identical"], [["baseline_r02.exit", "verification_r01.exit"]])
            self.assertEqual(v.check(root, manifest), [])
            self.assertEqual(v.unlisted(root, manifest), [])
            # A checkout that rewrites line endings hashes the same.
            self.assertEqual(manifest["files"]["verification_dir/shard.txt"]["bytes"], 5)
            (root / "verification_dir" / "shard.txt").write_bytes(b"line\n")
            self.assertEqual(v.check(root, manifest), [])
            # Two runs recorded as separate must not be the same bytes.
            wrong = dict(manifest, reruns=[["baseline_r02.exit", "verification_r01.exit"]], identical=[])
            self.assertTrue(any("byte-identical" in finding for finding in v.check(root, wrong)))
            # An edited log is found, and so is its departure from its rerun.
            (root / "verification_r01.txt").write_bytes(b"test_a ... FAIL\nRan 2 tests in 1.000s\n\nOK\n")
            findings = v.check(root, manifest)
            self.assertTrue(any(finding.startswith("verification_r01.txt: differs") for finding in findings))
            self.assertTrue(any("beyond the elapsed time" in finding for finding in findings))
            # A removed log is found.
            (root / "baseline_r02.exit").unlink()
            self.assertIn("baseline_r02.exit: recorded in the manifest but missing", v.check(root, manifest))
            # A new log is reported as unlisted, not as a finding.
            before = len(v.check(root, manifest))
            (root / "verification_r03.txt").write_bytes(b"new\n")
            self.assertEqual(v.unlisted(root, manifest), ["verification_r03.txt"])
            self.assertEqual(len(v.check(root, manifest)), before)


if __name__ == "__main__":
    unittest.main()
