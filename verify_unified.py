"""Run all research suites; fail on failures or absent metrology tests."""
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
    if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
        return 1
    print("=== SELF-LIFT inverse benchmark ===", flush=True)
    subprocess.run([sys.executable, "-m", "unittest", "self_lift.test_model", "self_lift.test_autonomous", "self_lift.test_field_exchange", "self_lift.test_material_response", "self_lift.test_certified_response", "self_lift.test_hermitian_response", "-v"],
                   cwd=ROOT, env=env, check=True)
    print("=== EDFI reference models ===", flush=True)
    subprocess.run([sys.executable, "-m", "unittest", "edfi.test_induction", "edfi.test_arrays", "edfi.test_multilayer", "edfi.test_stack_search", "edfi.test_material_screen", "edfi.test_external_force", "edfi.test_dmce", "-v"],
                   cwd=ROOT, env=env, check=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
