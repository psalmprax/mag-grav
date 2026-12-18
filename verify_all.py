"""Portable regression runner; no shell glob or non-existent tests directory."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import pathlib, sys, unittest, platform
import numpy, scipy, sympy
if __name__ == '__main__':
    print(f'Python {platform.python_version()}, NumPy {numpy.__version__}, SciPy {scipy.__version__}, SymPy {sympy.__version__}',flush=True)
    mods=[p.stem for p in sorted(pathlib.Path(__file__).parent.glob('r[0-9][0-9]_*.py'))]
    suite=unittest.defaultTestLoader.loadTestsFromNames(mods)
    if not suite.countTestCases(): raise RuntimeError('No tests discovered')
    sys.exit(not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful())
