"""Reproducible, separately scoped generic metrology verification entry point."""
import json
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parent

def cases(suite):
    for item in suite:
        if isinstance(item,unittest.TestSuite): yield from cases(item)
        else: yield item.id()

def main():
    loader=unittest.TestLoader()
    suite=loader.discover(str(ROOT/"metrology"),pattern="test_*.py",top_level_dir=str(ROOT))
    ids=list(cases(suite))
    if not ids or loader.errors or len(set(ids))!=len(ids) or not all(i.startswith("metrology.") for i in ids):
        raise RuntimeError("empty, duplicate, failed or unexpected scoped discovery")
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    summary={"scope":"metrology only","discovered":len(ids),"run":result.testsRun,
             "passed":result.testsRun-len(result.failures)-len(result.errors)-len(result.skipped)-len(result.expectedFailures)-len(result.unexpectedSuccesses),
             "failures":len(result.failures),"errors":len(result.errors),"skipped":len(result.skipped),
             "expected_failures":len(result.expectedFailures),"unexpected_successes":len(result.unexpectedSuccesses),"cases":ids}
    print(json.dumps(summary,indent=2))
    return 0 if result.wasSuccessful() and summary["passed"]==len(ids) else 1

if __name__=="__main__": sys.exit(main())
