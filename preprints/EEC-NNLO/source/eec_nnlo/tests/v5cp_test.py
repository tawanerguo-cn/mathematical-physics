"""Run python tests/v5cp_test.py -v. V5CP_FULL=1 also rebuilds EERAD3."""
import sys,os,json,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'build/lib')]
import v5cp as p
def stored(stem):
    return json.loads((ROOT/'results'/('v5cp'+stem+'.json')).read_text())
def ser(a):
    return json.loads(json.dumps(a,default=str))

class CP(unittest.TestCase):
    def test_three(self):
        rows=p.three()
        self.assertEqual(ser(rows),stored('')['three'])
        for k in 'ABCF':
            self.assertEqual(rows[k]['sum'][:-1],[0]*4)
        for k in ('scale13_minus_scale12_B','scale13_minus_scale12_C','literal_eq531_B'):
            self.assertTrue(any(rows[k][:-1]))
    def test_four(self):
        self.assertEqual(ser(p.symbolic_four()),stored('')['four'])
        self.assertEqual(ser(p.ibp_four()),stored('')['ibp'])
        rows=stored('_finite')['points']
        self.assertEqual(len(rows),3)
        for r in rows:
            for k in ('X','Y','qq','gg','F_over_2'):
                self.assertLess(r[k]['max_scaled_error'],1e-26)
    def test_mapped(self):
        x=p.mapped()
        self.assertEqual(ser(x),stored('')['mapped'])
        self.assertTrue(all(x['without_large_angle_soft_single'].values()))
        for q in p.soft_check():
            self.assertLess(q['absolute_error'],1e-36)
    @unittest.skipUnless(os.getenv('V5CP_FULL'),'V5CP_FULL=1')
    def test_fortran(self):
        from v5cp_finite import run
        for r,ref in zip(run()['points'],stored('_finite')['points']):
            for k in ('X','Y','qq','gg','F_over_2'):
                self.assertLess(r[k]['max_scaled_error'],1e-26)
                self.assertEqual(ref[k]['cdr'],r[k]['cdr'])
if __name__=='__main__':unittest.main()
