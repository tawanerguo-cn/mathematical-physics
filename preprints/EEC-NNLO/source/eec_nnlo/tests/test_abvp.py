"""Checks for the Abelian radiated-line correlator and PP projection."""
from pathlib import Path
import sys
import unittest
import mpmath as mp
import sympy as s

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from abvp import pp, ratios, symbolic
from abvp_check import dispersion, cut_sum
from ibp_pp import coefficients


class AbelianSecondary(unittest.TestCase):
    def test_poles(self):
        obj=symbolic()
        self.assertEqual(s.expand(obj['delta']-4*s.zeta(3)+s.Rational(55,12)),0)
        self.assertTrue(all(obj['PP_Laurent']['sum'][str(i)]==0 for i in range(-4,0)))
        self.assertEqual(obj['PP_Laurent']['RV']['-3'],2*s.Symbol('A')/3)

    def test_massless_ratio_and_dispersion(self):
        with mp.workdps(56):
            eps=mp.mpf('-1e-13')
            r,v,h=ratios(eps)
            self.assertLess(abs((r*(v+h)-1)/eps-(mp.mpf(55)/6-8*mp.zeta(3))),mp.mpf('1e-11'))
            self.assertLess(dispersion('1.7')['absolute_deviation'],mp.mpf('1e-47'))

    def test_nonzero_eps(self):
        with mp.workdps(36):
            val=sum(cut_sum('.63','-1e-7'))
            self.assertLess(abs(val-pp('.63')),mp.mpf('1e-5'))

    def test_endpoints_and_scale(self):
        with mp.workdps(30):
            z='1e-20'
            self.assertLess(abs(pp(z)-(-77+40*mp.zeta(3))/200),mp.mpf('1e-18'))
            lt=-60*mp.log(10)
            c=pp('0.'+'9'*60)*mp.mpf('1e-60')
            target=-lt**2+(mp.mpf(7)/4-4*mp.zeta(3))*lt-34*mp.zeta(3)/3-mp.pi**2/2+mp.mpf(1093)/72
            self.assertLess(abs(c-target),mp.mpf('1e-23'))
            a=coefficients('.33')[0]
            self.assertLess(abs(pp('.33','1.7')-pp('.33')+mp.mpf('1.7')*a),mp.mpf('1e-25'))


if __name__=='__main__':
    unittest.main()
