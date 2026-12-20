"""D5 34 physical pole, optional full-antenna rays."""
import os, json, sys, unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'build/lib')]
import v8ds, v8ds_check

class Project(unittest.TestCase):
    def test_exact(self):
        ref=json.loads((ROOT/'results/v8ds.json').read_text())
        self.assertEqual(v8ds.verify(),ref)

    def test_M0(self):
        for row in v8ds_check.direct():
            self.assertLess(row[-1],1.e-12)
        self.assertLess(abs(v8ds_check.integrate(192)[-1]),2.e-11)

    def test_angular_pair(self):
        out=(v8ds_check.run() if os.getenv('V8DS_FULL') else
             json.loads((ROOT/'results/v8ds_check.json').read_text()))
        probes={}
        for key,h,x,t,j,r,raw,first,paired in out['rows']:
            self.assertGreater(r,1)
            self.assertLess(abs(paired),2)
            probes[key,h]=raw,first,paired
        raw,first,paired=probes['transition',5]
        self.assertGreater(abs(raw),1.e9)
        self.assertGreater(abs(first),5000)
        self.assertAlmostEqual(paired,1.0525,places=3)
        for key in ('ordered','low_b','fraction','soft_end'):
            self.assertLess(abs(probes[key,5][2]-probes[key,4][2]),.002)
if __name__=='__main__':
    unittest.main()
