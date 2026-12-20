import unittest,json,math
import numpy as np
from v9a_cert import run
from v9a_join import R,summary
from v9a_poles import setup,cancellation
class Variance(unittest.TestCase):
    def test_witness(self):
        z=run()
        self.assertEqual(z['original']['poles'],[[1,3,4,5,2,'m']])
        self.assertTrue(z['original']['minimum']['original']>.006)
        self.assertFalse(z['half_turn']['pair13'])
    def test_local(self):
        d=json.loads((R/'v9a_poles.json').read_text())
        for key in ('m','n'):
            c=cancellation(setup(np.arctan2(.8,.6)),.37,key)
            self.assertTrue(0<c[-1]['active']<c[-1]['n'])
            self.assertLess(max(v['max']for v in c),1.e-9)
            a=d[key]['approach']
            self.assertLess(abs(a[-1]['stable']/a[-1]['raw']),1.e-4)
            self.assertLess(abs(a[-1]['stable']/a[-2]['stable']-1),.01)
    def test_density(self):
        rows=json.loads((R/'v9a_replay.json').read_text())
        self.assertIsNone(rows[0]['nominal'])
        for row in rows[1:-1]:
            self.assertAlmostEqual(row['corrected'],row['nominal'],places=7)
        self.assertGreater(rows[-1]['orbit_minimum'],1.e-6)
        self.assertLess(abs(rows[-1]['after']/rows[-1]['raw']),.005)
    def test_assembly(self):
        z=summary();ref=json.loads((R/'v9a.json').read_text())
        self.assertAlmostEqual(z['old']['mixed'],3479.600764713399,places=6)
        self.assertAlmostEqual(z['direct']['mixed'],ref['direct']['mixed'],places=8)
        self.assertAlmostEqual(z['equal_pool']['mixed'],ref['equal_pool']['mixed'],places=8)
        self.assertFalse(z['raw_second_moment_finite'])
        for b in z['batches']:
            self.assertLess(abs(b['phase'][0][-1]-1/144),4*b['phase'][1][-1])
if __name__=='__main__':unittest.main()
