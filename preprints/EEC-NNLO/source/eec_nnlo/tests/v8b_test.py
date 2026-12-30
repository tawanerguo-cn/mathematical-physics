"""No Fortran compiler, remote reference or resampling required."""
import json,unittest,math
import numpy as np
from v8b_join import evaluate,table,bounds,R
from v8b_az import example,azimuth,soft_arc
from v8b_caps import setup,theory,rings
from v7rv_shell import volume_bounds
class BChecks(unittest.TestCase):
    def test_arcs(self):
        for r in json.loads((R/'v8b_az.json').read_text()):
            tri,spec,h,d,S=example(r['t'],r['X'],r['ang'])
            v,_=azimuth(tri,spec,h,d,r['lo'],r['hi'])
            self.assertAlmostEqual(v,r['direct'],places=10)
            split=(r['lo']+r['hi'])/2
            self.assertAlmostEqual(v,azimuth(tri,spec,h,d,r['lo'],split)[0]+azimuth(tri,spec,h,d,split,r['hi'])[0],places=10)
        g=json.loads((R/'v8b_group.json').read_text())
        self.assertEqual(g['collinear_residual'],'0')
        self.assertLess(max(r['scaled_error'] for r in g['group']),1.e-10)
    def test_caps(self):
        for r in json.loads((R/'v8b_caps.json').read_text()):
            d=setup(r['lz'],r['phi']);val,k=theory(d)
            self.assertAlmostEqual(val,r['by_arcs'],places=10)
            f=lambda h:(rings(d,1.e-7,h)-rings(d,1.e-7,-h))/(2*h)
            np.testing.assert_allclose((4*f(.001)-f(.002))/3,k,atol=1.e-5)
    def test_archives(self):
        for n,t in table().items():
            cov=np.array(t['covariance'])
            np.testing.assert_allclose(cov.diagonal(),np.array(t['se']).ravel()**2)
            np.testing.assert_allclose(cov[:10]+cov[10:20],cov[20:],atol=1.e-8)
            bound=volume_bounds if n==4 else bounds
            for i,(a,b) in enumerate([(1.e-7,1.e-6),(1.e-8,1.e-7),(1.e-8,1.e-6)]):
                low,high=bound(a,b)
                self.assertLess(max(0,low-t['phase'][i],t['phase'][i]-high),4*t['phase_se'][i])
    def test_assembly(self):
        t=json.loads((R/'v8b.json').read_text())
        r=evaluate(obs='I0')
        self.assertAlmostEqual(t['mixed_Born_Cpar'],3*r['probe'],places=8)
        self.assertAlmostEqual(t['stat'],3*r['stat_quadrature'],places=8)
        self.assertAlmostEqual(t['Born_Cpar_shift'],8*sum(a['mean'][2][0] for a in table().values()))
        for obs in t['columns']:
            r=evaluate(obs=obs,N=4,nf=3,charges=(2,-1,-1))
            self.assertEqual(r['C_point'],'INCOMPLETE')
        self.assertRaises(ValueError,evaluate,obs=.133)
if __name__=='__main__':unittest.main()
