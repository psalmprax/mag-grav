"""PRIORITY_SPECS.md must cover the active table and quote numbers that exist.

A specification document drifts in three ways: the table gains or loses a row,
a field is dropped, or a quoted number stops matching the receipt it names.
Each is checked here, and the number comparison has its own negative controls.
Result documents that cite receipts in the same form, MAX_SPHERE.md and
MAX_CONE.md so far, have their numbers checked by the same rule.
"""
import json
import re
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
SPECS = (HERE / 'PRIORITY_SPECS.md').read_text(encoding='utf-8')
MAX_SPHERE = (HERE / 'MAX_SPHERE.md').read_text(encoding='utf-8')
MAX_CONE = (HERE / 'MAX_CONE.md').read_text(encoding='utf-8')
# Every document whose receipt citations are checked, with the fewest it may hold.
CITING = {'PRIORITY_SPECS.md': (SPECS, 30), 'MAX_SPHERE.md': (MAX_SPHERE, 30), 'MAX_CONE.md': (MAX_CONE, 30)}
TODO = (HERE / 'CONSOLIDATED_RESEARCH_TODO.md').read_text(encoding='utf-8')
ARCHIVE = (HERE / 'RESEARCH_ARCHIVE.md').read_text(encoding='utf-8')

FIELDS = ('Claim under test', 'Baseline', 'Task', 'Blocking input',
          'Acceptance', 'Falsification', 'Stop rule', 'First bound')
CLASSES = ('in-repo', 'public-record', 'archival', 'laboratory')
HEADING = re.compile(r'^## (\w+) · (P\d)$', re.M)
TOKEN = re.compile(r'\[receipt: (\S+) :: (\S+) = ([^\]\s]+)\]')


def sections():
    """Map row ID to (priority, body) in document order."""
    marks = list(HEADING.finditer(SPECS))
    ends = [m.start() for m in marks[1:]] + [SPECS.index('\n## Shared deliverables')]
    return {m.group(1): (m.group(2), SPECS[m.end():end]) for m, end in zip(marks, ends)}


def field(body, name):
    found = re.findall(rf'^- \*\*{re.escape(name)}\.\*\* (.+)$', body, re.M)
    if len(found) != 1:
        raise AssertionError(f'{name}: expected one entry, found {len(found)}')
    return found[0].strip()


def resolve(document, key):
    """Follow a dotted key; digits index lists."""
    value = document
    for part in key.split('.'):
        value = value[int(part)] if isinstance(value, list) else value[part]
    return value


def agrees(quoted, actual):
    """True when actual, rounded to the digits quoted, is the quoted value."""
    if quoted in ('true', 'false'):
        return actual is (quoted == 'true')
    if isinstance(actual, bool) or not isinstance(actual, (int, float)):
        return False
    if isinstance(actual, int):
        return re.fullmatch(r'[+-]?\d+', quoted) is not None and int(quoted) == actual
    mantissa = re.split('[eE]', quoted)[0].lstrip('+-')
    digits = len(mantissa.replace('.', '').lstrip('0')) or 1
    return float(f'{actual:.{digits - 1}e}') == float(quoted)


class PrioritySpecs(unittest.TestCase):
    def test_every_active_row_has_exactly_one_specification(self):
        table = re.findall(r'^\| (P\d) \| (\w+) \|', TODO, re.M)
        specified = [(priority, row) for row, (priority, _) in sections().items()]
        self.assertEqual(specified, table)
        self.assertEqual(len(set(row for _, row in table)), len(table))
        # Every archive group is represented, so no proposal prefix is orphaned.
        groups = set(re.findall(r'^## (\w+)$', ARCHIVE, re.M))
        self.assertEqual(groups, {row for _, row in table})
        prefixes = set(re.findall(r'^- ([A-Z]+\d*)-\d+ ', ARCHIVE, re.M))
        self.assertEqual(prefixes, groups)

    def test_every_specification_states_every_field(self):
        for row, (_, body) in sections().items():
            with self.subTest(row=row):
                for name in FIELDS:
                    text = field(body, name)
                    if name == 'Blocking input':
                        self.assertIn(text, CLASSES)
                    else:
                        # A sentence, not a placeholder.
                        self.assertGreaterEqual(len(text.split()), 4, name)
                # The eight fields appear once each, in the declared order.
                order = re.findall(r'^- \*\*([^*]+)\.\*\* ', body, re.M)
                self.assertEqual(tuple(order), FIELDS)

    def test_summary_tables_match_the_specifications(self):
        blocking = {row: field(body, 'Blocking input') for row, (_, body) in sections().items()}
        priority = {row: p for row, (p, _) in sections().items()}
        rows = re.findall(r'^\| (\w+) \| (P\d) \| ([\w-]+) \| [^|]+ \|$', SPECS, re.M)
        self.assertEqual([(r, p, c) for r, p, c in rows],
                         [(r, priority[r], blocking[r]) for r in blocking])
        counts = dict(re.findall(r'^\| ([\w-]+) \| [^|]+ \| (\d+) \|$', SPECS, re.M))
        self.assertEqual({c: int(n) for c, n in counts.items()},
                         {c: list(blocking.values()).count(c) for c in CLASSES})
        self.assertEqual(sum(map(int, counts.values())), len(blocking))

    def test_every_quoted_number_matches_its_receipt(self):
        cache = {}
        for name, (text, fewest) in CITING.items():
            tokens = TOKEN.findall(text)
            self.assertGreaterEqual(len(tokens), fewest, name)
            for path, key, quoted in tokens:
                with self.subTest(document=name, receipt=path, key=key):
                    target = (ROOT / path).resolve()
                    self.assertTrue(target.is_relative_to(ROOT) and target.is_file(), path)
                    if path not in cache:
                        cache[path] = json.loads(target.read_text(encoding='utf-8'))
                    actual = resolve(cache[path], key)
                    self.assertTrue(agrees(quoted, actual), f'{quoted} against {actual!r}')
            # Anything shaped like a citation must parse as one.
            self.assertEqual(text.count('[receipt:'), len(tokens), name)

    def test_number_comparison_rejects_near_misses(self):
        value = 8.251289188999069e-21
        self.assertTrue(agrees('8.2513e-21', value))
        self.assertTrue(agrees('8.25e-21', value))
        for wrong in ('8.2512e-21',      # truncated, not rounded
                      '8.2514e-21',      # last digit off
                      '8.2513e-20',      # exponent off
                      '-8.2513e-21',     # sign off
                      '8.25130e-21',     # more digits claimed than are right
                      'true'):
            self.assertFalse(agrees(wrong, value), wrong)
        self.assertTrue(agrees('-13.001', -13.001257732443655))
        self.assertFalse(agrees('13.001', -13.001257732443655))
        self.assertTrue(agrees('0.0048260', 0.0048260144238465325))
        self.assertFalse(agrees('0.0048261', 0.0048260144238465325))
        # Integers and booleans are exact and never coerced.
        self.assertTrue(agrees('62000', 62000))
        self.assertFalse(agrees('62001', 62000))
        self.assertFalse(agrees('6.2e4', 62000))
        self.assertTrue(agrees('63960', 63960.21490668313))
        self.assertTrue(agrees('false', False))
        self.assertFalse(agrees('false', 0))
        self.assertFalse(agrees('1', True))
        self.assertFalse(agrees('0.5', 'half'))

    def test_key_resolution_fails_closed(self):
        document = {'a': [{'b': 1.5}], 'c': 2}
        self.assertEqual(resolve(document, 'a.0.b'), 1.5)
        for bad in ('a.1.b', 'a.0.z', 'missing', 'c.d'):
            with self.assertRaises((KeyError, IndexError, TypeError)):
                resolve(document, bad)

    def test_document_is_linked_and_claims_no_result(self):
        self.assertIn('(PRIORITY_SPECS.md)', TODO)
        self.assertIn('No physical success.', SPECS)
        for name in ('priority_bounds.py', 'CONSOLIDATED_RESEARCH_TODO.md',
                     'RESEARCH_ARCHIVE.md', 'R34.md', 'R33_IMPULSE.md', 'MAX_SPHERE.md', 'MAX_CONE.md'):
            self.assertTrue((HERE / name).is_file(), name)
            self.assertIn(name, SPECS)

    def test_max_result_documents_are_linked_and_claim_no_result(self):
        self.assertIn('No physical success.', MAX_SPHERE)
        for name in ('PRIORITY_SPECS.md', 'max_sphere.py', 'max_sphere_results.json',
                     'test_max_sphere.py', 'test_max_sphere_reference.py', 'R34.md', 'MAX_CONE.md'):
            self.assertTrue((HERE / name).is_file(), name)
            self.assertIn(f'({name})', MAX_SPHERE)
        self.assertIn('No physical success.', MAX_CONE)
        for name in ('PRIORITY_SPECS.md', 'MAX_SPHERE.md', 'max_cone.py', 'max_cone_results.json',
                     'max_cone_scan.json', 'test_max_cone.py', 'test_max_cone_reference.py'):
            self.assertTrue((HERE / name).is_file(), name)
            self.assertIn(f'({name})', MAX_CONE)
        # Every relative link in the three documents points at a file that exists.
        for text in (SPECS, MAX_SPHERE, MAX_CONE):
            for target in re.findall(r'\]\(([^)#:]+)\)', text):
                self.assertTrue((HERE / target).is_file(), target)

    def test_recorded_outcome_agrees_with_the_receipt(self):
        # The outcome is prose, so a receipt that moved could leave it stale.
        # These are the three verdicts and the one status the prose states.
        receipt = json.loads((HERE / 'max_sphere_results.json').read_text(encoding='utf-8'))
        self.assertIs(receipt['physical_success'], False)
        self.assertIs(receipt['conductor']['ten_orders_met_everywhere'], True)
        self.assertIs(receipt['rigid']['ten_orders_met'], True)
        self.assertIs(receipt['bound']['ten_orders_met_everywhere'], False)
        self.assertIs(receipt['bound']['ten_orders_met_at_surface'], True)
        outcomes = SPECS[SPECS.index('\n## Recorded outcomes'):SPECS.index('\n## Sources')]
        for phrase in ('Not retired.', 'ten_orders_met_everywhere = true',
                       'bound.ten_orders_met_everywhere = false'):
            self.assertIn(phrase, outcomes)
        # The cone outcome: below the sphere, and the sphere not the best shape.
        cone = json.loads((HERE / 'max_cone_results.json').read_text(encoding='utf-8'))
        self.assertIs(cone['physical_success'], False)
        self.assertIs(cone['fitted']['cones_below_sphere'], True)
        self.assertGreater(cone['closed_form']['oblate_supremum_over_sphere'], 1)
        for phrase in ('The cone is solved as well', 'The sphere is not the most favourable shape.',
                       'No bound on the spin part of an arbitrary body is proven.'):
            self.assertIn(phrase, outcomes)
        # The row is still in the active table, as "not retired" says.
        self.assertIn('MAX', sections())


if __name__ == '__main__':
    unittest.main()
