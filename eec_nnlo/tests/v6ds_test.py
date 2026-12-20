"""Mapped pole algebra, joint RR residue, angular integral, real-kernel scaling."""
from pathlib import Path
import json,os,sys,unittest
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'build/lib')]
import v6ds
import v6ds_check as probe

class Overlap(unittest.TestCase):
    def test_exact(self):
        old=json.loads((ROOT/'results/v6ds.json').read_text())
        self.assertEqual(old,json.loads(json.dumps(v6ds.proof())))
        self.assertEqual(old['CDR']['cross_terms'],[748,748])
        self.assertEqual(old['projection']['angular_factor'],'-5*pi**2/16')
    def test_angles(self):
        self.assertLess(abs(probe.project(96)+5*probe.np.pi**2/16),1e-8)
    def test_rays(self):
        if os.getenv('V6DS_FULL'):
            r=probe.run()
        else:
            r=json.loads((ROOT/'results/v6ds_check.json').read_text())
        self.assertAlmostEqual(probe.cut(64),-12.3110194699591,places=8)
        self.assertAlmostEqual(r['shell']['ordered_coefficient'],-.7694387168724,places=8)
        shift=r['matching']['asymptotic_rotated_shift']
        self.assertAlmostEqual(shift,-8.8469962091,places=8)
        for L,a,b,E,raw,rot in r['matching']['rows']:
            if L!=15:continue
            if b==1.2:
                self.assertGreater(E,1e3)
                self.assertLess(abs(raw-1),.001)
                self.assertLess(abs(rot-1),.001)
            if b==1.85:
                self.assertLess(E,.1)
                self.assertLess(abs(raw),.001)
                self.assertLess(abs(rot-raw-shift),.005)
        self.assertEqual(len(r['mapped']),18)
        self.assertGreater(max(abs(k) for _,_,k,_,_ in r['mapped']),2e6)
        for _,_,raw,pole,rest in r['mapped']:
            self.assertLess(abs(rest),1)
            self.assertLess(abs(raw-pole-rest),1e-8)
        self.assertEqual(str(probe.target()),r['hard_target'])
        for i,x in enumerate(r['hard_b_times_exact_jet']):
            self.assertLess(abs(r['hard'][2*i+1][2]-x),1e-6*10**(-i))
            self.assertLess(abs(r['hard'][2*i][2]-x),1e-2*10**(-i))
            self.assertLess(abs(x-r['hard_limit']),.13*10**(-i))

if __name__=='__main__':unittest.main()
