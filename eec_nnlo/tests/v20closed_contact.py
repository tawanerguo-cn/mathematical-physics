"""Exact regression tests for the closed forward delta coefficients.

Run from the eec_nnlo root with build/lib and src on PYTHONPATH.
This test only reads the archived jet data. No partial bulk sum is evaluated.
"""
from collections import Counter
import gzip
import json
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import sympy as s
import v20analytic as api
import v20endface_FAf as af
import v20endface_FFf as ff
from endpoints import CF, CA, F, _read
from v20endface_contact import table, matching
from v20jetjoin import read, results

CANONICAL = ('FFF', 'FFA', 'FAA', 'FFf', 'FAf', 'Fff', 'S')
# Independent literals for the Born projection at mu=Q, a=alpha_s/(2*pi).
FIXED = {
    'FFf': _read('-77218751029/466560000 + 3760597*pi**2/518400 + 337877*zeta(3)/3600'
                 ' + 152*pi**4/225 - 20*zeta(5) - 16*pi**2*zeta(3)/3'),
    'FAf': _read('60930021719/777600000 - 125299*pi**2/40500 + 114541*zeta(3)/10800'
                 ' - 2341*pi**4/4050 + 28*zeta(5)/3 + 8*pi**2*zeta(3)/3'),
    'Fff': _read('7738451/1215000 + 2257*pi**2/16200 - 742*zeta(3)/45'),
    'S': _read('-15257/23328 - 673*pi**2/15552 + pi**4/1440 + 115*zeta(3)/108'
               ' - 43*zeta(5)/12 + 19*pi**2*zeta(3)/72'),
}
X_AF = _read('-31728594324463/291600000 + 1538219263*pi**2/324000 + 12810649*zeta(3)/675'
             ' + 5663431*pi**4/32400 - 3344*pi**2*zeta(3)/9 - 8672*zeta(5)/3')
J_AF = _read('291824854001/43740000 - 111584771*pi**2/486000 - 6706439*zeta(3)/4050'
             ' - 20581*pi**4/2430 + 1472*zeta(5)/9 + 896*pi**2*zeta(3)/27')
POWERS = tuple(range(-5, 2))


def coefficient(data, power):
    if isinstance(data, list):
        return _read(data[POWERS.index(power)])
    return _read(data.get(str(power), '0'))


def unit(row):
    return tuple(row['I']), tuple(row['edges']), tuple(row['J'])


class TestClosedContact(unittest.TestCase):
    def equal(self, u, v):
        self.assertEqual(s.expand(u - v), 0)

    def test_known_colours_and_intercepts(self):
        self.assertEqual(tuple(api.colors), CANONICAL)
        # The first three channels may acquire closed forms independently.
        self.assertTrue(set(api.forward_unresolved) <= set(CANONICAL[:3]))
        for label in CANONICAL:
            with self.subTest(label=label):
                value = api.forward_offset(label)
                self.assertFalse(value.free_symbols)
                if label in FIXED:
                    self.equal(value, FIXED[label])
                if label in api.forward_unresolved:
                    self.equal(value, _read(table()[label]['V0_before_X']))
                else:
                    # A closed label must stop before opening any Mellin stream.
                    with patch.object(api, 'stream3', side_effect=AssertionError('double counting')):
                        self.assertEqual(list(api.forward_terms(label)), [])
        for label, mod in [('FAf', af), ('FFf', ff)]:
            values = mod.closed()
            self.equal(mod.endpoints()['v0'], FIXED[label])
            self.equal(values['V0'], FIXED[label])
            self.equal(values['V0'] + values['X']/48, _read(table()[label]['V0_before_X']))
            self.equal(values['J3q'] + values['X']/3, _read(table()[label]['J3q_before_X']))
            self.equal(matching(label, full_cut=values['X'])['W'], values['W'])
        self.equal(af.closed()['X'], X_AF)
        self.equal(af.closed()['J3q'], J_AF)
        self.equal(matching('FAf', remainder=X_AF)['V0'], FIXED['FAf'])

    def test_nf5_weights_and_stream_filter(self):
        cf, ca, f = s.Rational(4, 3), s.Integer(3), s.Rational(5, 2)
        charge = (2, -1, -1, 2, -1)
        singlet = (ca-1/ca)*(ca-4/ca)*sum(charge)**2 / sum(e*e for e in charge)
        expected = (cf**3, cf**2*ca, cf*ca**2, cf**2*f, cf*ca*f, cf*f**2, singlet)
        self.assertEqual(tuple(s.Rational(str(v)) for v in api.weights('nf5')), expected)
        self.equal(singlet, s.Rational(40, 99))
        self.equal(api.forward_offset('nf5'), sum(w*api.forward_offset(c)
                    for c, w in zip(CANONICAL, expected)))

        # The finite fixture covers all labels on both cuts, including the
        # no-collinear-splitting channel S. It checks dispatch, not amplitudes.
        def fixture(name, family, *, sector_ids, term_ids):
            self.assertEqual((family, sector_ids, term_ids), (12, (3,), (4,)))
            for j in range(7):
                yield 3, 4, j, SimpleNamespace(color=j)
        with patch.object(api, 'stream3', fixture):
            for label in (*CANONICAL, 'nf5'):
                with self.subTest(label=label):
                    rows = list(api.forward_terms(label, indices=(12,), cones=(3,), rows=(4,)))
                    ids = [i for i, c in enumerate(CANONICAL)
                           if c in api.forward_unresolved and label in ('nf5', c)]
                    self.assertEqual([r.key for r in rows],
                        [(cut, 12, 3, 4, i) for cut in ('RR', 'RV') for i in ids])
                    for r in rows:
                        self.assertTrue(r.face)
                        self.assertEqual(r.order, 1)
                        self.equal(s.Rational(str(r.multiplier)),
                                   (expected[r.block.color] if label == 'nf5' else s.S.One)/3)

    def test_faf_disjoint_coverage(self):
        document = read('endface_FAf')
        self.assertEqual(af.assemble(rebuild=True), document)
        ledger = read('jetjoin_FAf')
        self.assertEqual(ledger['powers'], list(POWERS))
        self.assertEqual(ledger['rows_left'], 0)
        self.assertEqual(ledger['uncovered'], [])
        self.assertTrue(ledger['rg_ok'])
        base = Counter()
        with gzip.open(results/'v20jet4_rows.jsonl.gz', 'rt', encoding='utf-8') as source:
            for line in source:
                I, J, terms = json.loads(line)
                for colour, _, _, angles, _, _ in terms:
                    if colour == 4:
                        p = tuple(i for i, k in enumerate(angles) if k < 0)
                        base[tuple(I), p, tuple(J)] += 1
        self.assertEqual((len(base), sum(base.values())), (241, 15844))
        for label, part in ledger['parts'].items():
            count = 0
            for h in part['units']:
                key = tuple(map(tuple, h))
                self.assertIn(key, base, (label, key))
                count += base.pop(key)
            self.assertEqual(part['count'], count, label)
        self.assertFalse(base)
        rv = read('rvjet_exact_FAf')
        families = [tuple((name, tuple(ext), tuple(loop))) for group in rv['families_by_class'].values()
                    for name, ext, loop in group]
        self.assertEqual((len(families), len(set(families))), (52, 52))
        required = read('end_match')['K3_three_four_required']['q']
        for k in POWERS:
            # Recover both cuts from b rather than accepting the signs of the epsilon tables.
            sign = -1 if k % 2 else 1
            tree = sign*sum(coefficient(p['b'], k) for p in ledger['parts'].values())
            loop = sign*16*coefficient(rv['A3_RV_b'], k)
            self.equal(tree, coefficient(document['K3q4_epsilon'], k))
            self.equal(loop, coefficient(document['K3q3_epsilon'], k))
            self.equal(tree+loop, coefficient(document['K3q34_epsilon'], k))
            if k <= 0:
                target = coefficient(required, k).expand().coeff(CF, 1).coeff(CA, 1).coeff(F, 1)
                self.equal(tree+loop, target)
            else:
                self.equal(tree+loop, X_AF)

    def test_mixed_and_missing_mass_faces(self):
        parts = read('jetjoin_FAf')['parts']
        mixed = read('jaf_matched')
        rows = [r for r in mixed['rows'] if r['possible_faces']]
        pairs = [((7, 15), (3,)), ((7, 15), (7,)), ((7, 15, 15), ())]
        self.assertEqual(len(rows), 6)
        self.assertEqual({unit(r) for r in rows},
                         {(I, p, J) for I, J in pairs for p in [(4,), (2, 4)]})
        for row in rows:
            info = row['face_match']
            self.assertTrue(info['zero'])
            self.assertFalse(info['residue'])
            self.assertFalse(info['audit']['bad'])
            self.assertEqual(len(row['possible_faces']), 1)
            self.assertEqual(row['possible_faces'][0][1:], [0, -1])
            for k in POWERS:
                self.equal(coefficient(row['b'], k)-coefficient(row['before_match'], k),
                           coefficient(info['correction'], k))
        unscaled = [r for r in read('jthirteen_contact')['rows'] if r['color'] == 4]
        self.assertEqual(len(unscaled), 2)
        self.assertEqual({(r['id'], unit(r), r['count']) for r in unscaled},
                  {(26, ((7,), (4,), (3, 7)), 52), (26, ((7,), (2, 4), (3, 7)), 8)})
        registered = {tuple(map(tuple, t)) for t in parts['jetone_answer']['units']}
        self.assertTrue(all(unit(r) in registered for r in unscaled))
        self.assertEqual(parts['jthirteen_contact']['units'], [])
        for k in POWERS:
            self.equal(sum(coefficient(r['face_match']['correction'], k) for r in rows),
                       coefficient(mixed['correction'], k))
            self.equal(sum(coefficient(r['b'], k) for r in mixed['rows']),
                       coefficient(parts['jaf_matched']['b'], k))
            self.equal(sum(coefficient(r['b'], k) for r in unscaled),
                       coefficient(parts['jthirteen_contact']['b'], k))
            for idx in (114, 124, 126):
                data = (read('cycleeuler_114_4')['b'] if idx == 114 else
                        read(f'cycleface_{idx}_4')['corrected'])
                self.equal(coefficient(data, k), coefficient(parts[f'cycle_{idx}']['b'], k))
        self.equal(coefficient(mixed['correction'], -3), -s.Rational(17, 36))
        self.equal(coefficient(parts['jthirteen_contact']['b'], -3), s.Rational(1, 45))


if __name__ == '__main__':
    unittest.main()
