"""Exact residues, saved outer rays, optional full REAL*16 rerun."""
import os,json,sys,unittest
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'build/lib')]
import v9ds,v9ds_check

class D5(unittest.TestCase):
    def test_exact(self):
        self.assertEqual(v9ds.run(),json.loads((ROOT/'results/v9ds.json').read_text()))
    def test_outer(self):
        result=v9ds_check.run() if os.getenv('V9DS_FULL') else json.loads((ROOT/'results/v9ds_check.json').read_text())
        from math import cos,pi
        from fractions import Fraction
        self.assertAlmostEqual(result["boundary"]["center"],float(Fraction(v9ds.center())),places=14)
        for H,d,mean,ratio,v0 in result['boundary']['rows']:
            if H!=8:continue
            expected=(1-d*cos(pi/64))/(1+d*d-2*d*cos(pi/64))
            self.assertLess(abs(v0-expected),5.e-5)
            self.assertLess(abs(mean-result['boundary']['center']*(d<1)),5.e-6)
        data={}
        for region,k,U,x,t,cut,raw,four,eight in result['rows']:
            self.assertGreater(cut,1)
            data[region,k]=[raw,four,eight]
        for reg in ['ordered','slow','transition','smallX','smallU','134','inside']:
            self.assertLess(abs(data[reg,7][-1]-data[reg,6][-1]),.025)
        self.assertGreater(abs(data['ordered',7][1]),200)
        self.assertGreater(abs(data['234edge',7][-1]),60000)
        for H,L,cut,raw,four,sixteen in result['proj345']['rows']:
            self.assertGreater(cut,1)
            self.assertLess(abs(sixteen),1.6)
            if L==8:
                self.assertGreater(abs(four),.0006)
                self.assertLess(abs(sixteen),1.5)
if __name__=='__main__':unittest.main()
