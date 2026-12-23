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
    # Discover as the metrology package, not via a sys.path insert of its
    # directory: the flat form shadowed intra-package names and left
    # `import metrology.replication` broken outside this runner.
    sys.path.insert(0, str(ROOT))
    suite = unittest.defaultTestLoader.discover(str(ROOT / "metrology"),
                                                pattern="test_*.py",
                                                top_level_dir=str(ROOT))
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
    print("=== Preserved verification logs ===", flush=True)
    subprocess.run([sys.executable, "-m", "unittest", "test_verify_logs", "-v"],
                   cwd=ROOT, env=env, check=True)
    print("=== OMEGA integrated discovery foundation ===", flush=True)
    subprocess.run([sys.executable, "-m", "unittest", "omega.test_core", "omega.test_discovery", "omega.test_advanced", "omega.test_r3", "omega.test_r4", "omega.test_r5", "omega.test_r5_integration", "omega.test_autonomous", "omega.test_action", "omega.test_r8", "omega.test_r9", "omega.test_r10", "omega.test_r11", "omega.test_r12", "omega.test_r13", "omega.test_r14", "omega.test_r15", "omega.test_r16", "omega.test_r34", "omega.test_priority_bounds", "omega.test_priority_specs", "omega.test_max_sphere", "omega.test_max_sphere_reference", "omega.test_max_cone", "omega.test_max_cone_reference",
                    "omega.test_phase_design", "omega.test_phase_policy", "omega.test_phase_robustness",
                    "omega.test_drive_off_calibration", "omega.test_joint_calibration", "omega.test_continuous_energy", "omega.test_trace_enclosure", "omega.test_validated_diamond", "omega.test_joint_diamond", "-v"],
                   cwd=ROOT, env=env, check=True)
    subprocess.run([sys.executable, "-c", "from omega.discovery import live_dynamic_controls; import math; r=live_dynamic_controls(); assert all(math.isfinite(x) for x in r.values()); assert r['loaded_force_per_W'] > 0 and r['dynamic_power_W'] > 0 and abs(r['dynamic_residual_W']) < 1e-10; print(r)"],
                   cwd=ROOT, env=env, check=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
