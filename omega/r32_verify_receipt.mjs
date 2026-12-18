import { existsSync, readFileSync } from 'node:fs';
import { basename, dirname, join } from 'node:path';
import { fileURLToPath } from 'node:url';
import { isDeepStrictEqual } from 'node:util';
import assert from 'node:assert/strict';

// Enforce the full receipt schema. Counts, decisions and key sets match
// exactly. Floats are compared RELATIVELY, tol = 1e-9*|expected|, with no
// blanket absolute floor.
//
// The earlier rule, 1e-10 + 1e-9*|expected|, left every value below 1e-10
// unchecked, and these receipts hold hundreds: a published equivalence bound
// of 1.5e-15, accelerations of 1e-27, a Newtonian reference of 6.7e-11. A
// tracked value could change tenfold and the replay still passed.
//
// An absolute floor is right only for a quantity meant to be zero. The old
// 1e-10 therefore survives in two confined places: fields named as residuals,
// and paths declared with a reason under structural_zeros in
// ../receipt_policy.json, which verify_receipts.py shares. A declared floor is
// capped at that same 1e-10, so no comparison here is looser than it was.
const RELATIVE = 1e-9;
const FLOOR = 1e-10;
// A name is weak evidence. "standardError" is a statistic and "difference" is
// as often a physical result as a convergence check, so the first is excluded
// and the second is not matched; a difference that is a diagnostic is declared.
const NEAR_ZERO = /residual|(?<!standard_?)error|drift|discrepancy|mismatch|imbalance|deviation|constraint|violation/i;

// fnmatch-style: * spans any characters, ? matches one. Applied to the label
// with list indices removed, so one pattern covers every element of a list.
const glob = pattern => new RegExp('^'
  + pattern.replace(/[.+^${}()|[\]\\]/g, '\\$&').replace(/\*/g, '.*').replace(/\?/g, '.') + '$');

function declaredZeros() {
  const path = join(dirname(fileURLToPath(import.meta.url)), '..', 'receipt_policy.json');
  if (!existsSync(path)) return [];
  const declared = JSON.parse(readFileSync(path, 'utf8')).structural_zeros ?? {};
  return Object.entries(declared).map(([pattern, entry]) => {
    assert.ok(typeof entry.floor === 'number' && entry.floor > 0, `policy: bad floor for ${pattern}`);
    return [glob(pattern), Math.min(entry.floor, FLOOR)];
  });
}

function verify(expected, actual, label, zeros) {
  if (typeof expected === 'number') {
    assert.ok(typeof actual === 'number' && Number.isFinite(actual), `${label}: not a finite number`);
    let tol = 0;
    if (!Number.isSafeInteger(expected)) {
      tol = RELATIVE * Math.abs(expected);
      if (NEAR_ZERO.test(label.slice(label.lastIndexOf('.') + 1))) tol = Math.max(tol, FLOOR);
      const plain = label.replace(/\[\d+\]/g, '');
      for (const [pattern, floor] of zeros) if (pattern.test(plain)) tol = Math.max(tol, floor);
    }
    assert.ok(Math.abs(actual - expected) <= tol,
      `${label}: ${actual} differs from ${expected} by more than ${tol}`);
  } else if (Array.isArray(expected)) {
    assert.ok(Array.isArray(actual), `${label}: type mismatch`);
    assert.equal(actual.length, expected.length, `${label}: length differs`);
    expected.forEach((value, i) => verify(value, actual[i], `${label}[${i}]`, zeros));
  } else if (expected !== null && typeof expected === 'object') {
    assert.ok(actual !== null && typeof actual === 'object' && !Array.isArray(actual),
      `${label}: type mismatch`);
    const keys = Object.keys(expected).sort();
    assert.ok(isDeepStrictEqual(keys, Object.keys(actual).sort()), `${label}: keys differ`);
    for (const key of keys) verify(expected[key], actual[key], `${label}.${key}`, zeros);
  } else {
    assert.strictEqual(actual, expected, `${label}: value mismatch`);
  }
}

function controls() {
  const none = [];
  const x = { values: [0.254, 1], physicalSuccess: false };
  verify(x, { values: [0.254000000001, 1], physicalSuccess: false }, 'c', none);
  for (const y of [
    { values: [0.25, 1], physicalSuccess: false },
    { values: [0.254, 1.00000000001], physicalSuccess: false },
    { values: [0.254, 1] },
    { values: [0.254, 1], physicalSuccess: true },
    { values: [0.254], physicalSuccess: false },
    { values: { 0: 0.254, 1: 1 }, physicalSuccess: false },
  ]) assert.throws(() => verify(x, y, 'c', none));
  // A result far below the old floor is compared: a tenfold change to a
  // published 1.5e-15 bound and a 1e-4 change to an 8e-21 bound both fail.
  assert.throws(() => verify({ reportedCentral: -1.5e-15 }, { reportedCentral: -1.5e-14 }, 'c', none));
  assert.throws(() => verify({ bound: 8.251289188999069e-21 }, { bound: 8.252114317888958e-21 }, 'c', none));
  verify({ bound: 8.251289188999069e-21 }, { bound: 8.251289188999071e-21 }, 'c', none);
  // A residual-named field keeps the old floor and nothing more.
  verify({ maxResidual: 1.3e-12 }, { maxResidual: 3.5e-12 }, 'c', none);
  assert.throws(() => verify({ maxResidual: 1.3e-12 }, { maxResidual: 3.5e-10 }, 'c', none));
  // A standard error and a physical difference are results, however small.
  for (const key of ['standardError', 'standard_error', 'axisToEquatorialAccelerationDifference'])
    assert.throws(() => verify({ [key]: 9.12e-28 }, { [key]: 9.5e-28 }, 'c', none));
  // A declared zero reaches list elements, is capped at the old floor, and
  // does not leak to a neighbouring name or an undeclared path.
  const zeros = [[glob('c.*.maxLedger'), Math.min(1e-9, FLOOR)], [glob('c.oracle.final'), 1e-18]];
  verify({ run: [{ maxLedger: 1.20e-10 }] }, { run: [{ maxLedger: 1.25e-10 }] }, 'c', zeros);
  verify({ oracle: { final: [2.34e-22, 1] } }, { oracle: { final: [2.35e-22, 1] } }, 'c', zeros);
  for (const [e, a] of [
    [{ run: [{ maxLedger: 1.2e-10 }] }, { run: [{ maxLedger: 3.2e-10 }] }],   // beyond the cap
    [{ run: [{ maxLedgerX: 1.20e-10 }] }, { run: [{ maxLedgerX: 1.25e-10 }] }], // neighbouring name
    [{ other: { final: [2.34e-22] } }, { other: { final: [2.35e-22] } }],       // undeclared path
    [{ oracle: { final: [2.34e-22, 1] } }, { oracle: { final: [2.34e-22, 1.001] } }], // real value in the list
  ]) assert.throws(() => verify(e, a, 'c', zeros));
}

controls();
assert.equal(process.argv.length, 3, 'expected path to the tracked receipt');
const expected = JSON.parse(readFileSync(process.argv[2], 'utf8'));
const actual = JSON.parse(readFileSync(0, 'utf8'));
verify(expected, actual, 'omega/' + basename(process.argv[2]), declaredZeros());
console.log('R32 receipt matches tracked values and replay controls');
