"""Polynomial double-soft identity and exact next soft coefficients."""
from pathlib import Path
import os,sys,unittest,json
from fractions import Fraction as Q
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'build/lib')]
import v5ds as ds
import v5ds_jet as jet
class Soft(unittest.TestCase):
    def test_proof(self):
        data=json.loads((ROOT/'results/v5ds.json').read_text())
        actual=json.loads(json.dumps(ds.proof()))
        self.assertEqual(actual,data)
        self.assertEqual(actual['cdr']['residual'],0)
        self.assertEqual(actual['cdr']['orders']['-4'],17)
        self.assertEqual(actual['leading_residual'],'0')
    def test_exact_jet(self):
        rows=json.loads((ROOT/'results/v5ds_jet.json').read_text())
        self.assertEqual(len(rows),3)
        for r in rows:
            current=jet.jet(r['invariants'])
            self.assertEqual(current,r['exact'])
            self.assertEqual(current['residual'][0],'0')
            self.assertLess(Q(current['residual'][1]),0)
            self.assertLess(r['comparison'][-1]['error'],2e-12)
        self.assertEqual(rows[0]['exact']['residual'][1],'-1/90')
        self.assertEqual(rows[0]['exact']['RR'][0],'1/12')
    @unittest.skipUnless(os.getenv('V5DS_FULL'),'V5DS_FULL=1')
    def test_fortran(self):
        import v5ad4,v5ad_limits
        old=v5ad4.WORK
        try:
            v5ad4.WORK=ROOT/'build/v5ds'
            rows=jet.check(v5ad_limits.build(True))
        finally:
            v5ad4.WORK=old
        self.assertEqual(len(rows),3)
        for r in rows:self.assertLess(r['comparison'][-1]['error'],2e-12)
if __name__=='__main__':unittest.main()
