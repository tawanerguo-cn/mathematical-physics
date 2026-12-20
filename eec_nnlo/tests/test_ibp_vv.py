"""Separate tests for the CDR double virtual and matched insertion operators."""
from pathlib import Path
import json, sys, unittest
import mpmath as mp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from ibp_insertions import antenna_qq,antenna_gg,twolegs,operators
from ibp_vv import hard,antenna_h0,box,box_direct,OUT
from ibp_raw import box2_direct,generator


class UnsubtractedVV(unittest.TestCase):
    def test_poles(self):
        self.assertFalse(any(twolegs(2,0,antenna_qq())['residual']))
        self.assertFalse(any(twolegs(0,2,antenna_gg())['residual']))
        d=operators()
        self.assertFalse(any(d['Hg_0112081_and_common_prefactor_residual']))
        self.assertNotEqual(d['literal_1606_residual'][-1],0)
        self.assertEqual(len(d['J2_matched']),4)

    def test_box_hard(self):
        with mp.workdps(30):
            y,z,w=map(mp.mpf,('.27','.14','.59'))
            b=box(y,z,w,True)
            direct=box_direct(y,z,w)+(box2_direct(y,z,w),)
            self.assertLess(max(abs(u-v) for u,v in zip(b,direct)),mp.mpf('1e-23'))
            a=hard(y,z,w,second=True)
            self.assertLess(max(abs(x[0]-u) for x,u in zip(a,antenna_h0(y,z,w))),mp.mpf('1e-24'))
            alt=hard(z,y,w,second=True)
            self.assertLess(max(abs(x[i]-q[i]) for i in range(3) for x,q in zip(a,alt)),mp.mpf('1e-24'))

    def test_raw_f2(self):
        self.assertTrue(callable(generator())) # includes an exact nf^2 identity
        d=json.loads((OUT/'ibp_raw.json').read_text())
        self.assertEqual(len(d['points']),9)
        with mp.workdps(28):
            for row in d['points'].values():
                self.assertLess(abs(mp.mpf(row['nf2_expected'])-mp.mpf(row['total'][-1])),mp.mpf('1e-10'))


if __name__=='__main__':
    unittest.main()
