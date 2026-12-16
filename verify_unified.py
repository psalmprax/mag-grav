"""Run both research suites; fail if either fails or metrology discovers no tests."""
import os
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parent


def main():
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1")
    print("=== Physics regression suite ===", flush=True)
    subprocess.run([sys.executable, str(ROOT / "verify_all.py")], cwd=ROOT,
                   env=env, check=True)
    print("=== Bounded-force metrology suite ===", flush=True)
    metrology = ROOT / "metrology"
    sys.path.insert(0, str(metrology))
    suite = unittest.defaultTestLoader.discover(str(metrology), pattern="test_*.py")
    if not suite.countTestCases():
        raise RuntimeError("No metrology tests discovered")
    return 0 if unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful() else 1


if __name__ == "__main__":
    sys.exit(main())
