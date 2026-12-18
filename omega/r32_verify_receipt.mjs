import { readFileSync } from 'node:fs';
import { isDeepStrictEqual } from 'node:util';
import assert from 'node:assert/strict';

// Enforce the full receipt schema; floating tolerances account for libm
// and Node platform differences, while counts and decisions match exactly.
function verify(expected, actual, label = 'R32') {
  if (typeof expected === 'number') {
    const tol = Number.isSafeInteger(expected) ? 0 : 1e-10 + 1e-9 * Math.abs(expected);
    assert.ok(typeof actual === 'number' && Number.isFinite(actual)
      && Math.abs(actual - expected) <= tol, `${label}: numeric mismatch`);
  } else if (expected !== null && typeof expected === 'object') {
    assert.ok(actual !== null && typeof actual === 'object'
      && Array.isArray(expected) === Array.isArray(actual), `${label}: type mismatch`);
    const keys = Object.keys(expected).sort();
    assert.ok(isDeepStrictEqual(keys, Object.keys(actual).sort()), `${label}: keys differ`);
    for (const key of keys) verify(expected[key], actual[key], `${label}.${key}`);
  } else {
    assert.strictEqual(actual, expected, `${label}: value mismatch`);
  }
}
function controls() {
  const x = { values: [0.254, 1], physicalSuccess: false };
  verify(x, { values: [0.254000000001, 1], physicalSuccess: false });
  for (const y of [
    { values: [0.25, 1], physicalSuccess: false },
    { values: [0.254, 1.00000000001], physicalSuccess: false },
    { values: [0.254, 1] },
    { values: [0.254, 1], physicalSuccess: true },
  ]) assert.throws(() => verify(x, y));
}
controls();
assert.equal(process.argv.length, 3, 'expected path to tracked R32 receipt');
const expected = JSON.parse(readFileSync(process.argv[2], 'utf8'));
const actual = JSON.parse(readFileSync(0, 'utf8'));
verify(expected, actual);
console.log('R32 receipt matches tracked values and replay controls');
