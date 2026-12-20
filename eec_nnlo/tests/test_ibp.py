"""Quick regressions for the double-primary contribution and measured IBP."""
from pathlib import Path
import json
import sys
import unittest
import mpmath as mp

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from ibp_pp import pp,OUT
from ibp_de import integrate,pole_audit
from ibp_three import tree
from ibp_check import direct
from ibp_poles import antenna_checks,catani_check,basis,direct as pole_direct,color_table


class MeasuredIBP(unittest.TestCase):
    def test_extreme_pp_input(self):
        with mp.workdps(25):
            x='0.'+'9'*66
            c=pp(x)[2]
            with mp.workdps(101):
                self.assertLess(abs(c/pp(mp.mpf(x))[2]-1),mp.mpf('1e-24'))

    def test_pole_antennae(self):
        self.assertFalse(any(catani_check()))
        self.assertFalse(any(any(row) for row in antenna_checks().values()))
        expr=color_table()
        self.assertEqual(str(expr['RR']['CA**2*CF'][0]),'3*A/4')

    def test_pole_angles(self):
        with mp.workdps(28):
            self.assertLess(max(abs(x-y) for x,y in zip(basis('.67'),pole_direct('.67'))),mp.mpf('1e-23'))

    def test_saved_PP_moment(self):
        with mp.workdps(36):
            table=json.loads((OUT/'ibp_moments.json').read_text())
            value=mp.mpf(table['6z^(1+0)(1-z)*C_pp']['value'])
            self.assertLess(abs(value-(mp.mpf(19589)/972-14*mp.pi**2/81+4*mp.zeta(3)/3)),mp.mpf('1e-32'))

    def test_direct_pp(self):
        with mp.workdps(25):
            x,y,w=direct('.5')
            target=mp.mpf(4)/9*((mp.mpf(25)/9-mp.pi**2/3)*x+mp.mpf(10)/3*y+2*w)
            self.assertLess(abs(pp('.5')[2]-target),mp.mpf('1e-20'))

    def test_endpoint(self):
        with mp.workdps(37):
            z=mp.mpf('1e-18')
            target=mp.mpf(549)/1000-mp.pi**2/135
            self.assertLess(abs(pp(z)[2]-target),mp.mpf('1e-16'))
            z=mp.mpf(1)-mp.mpf('1e-20')
            l=mp.log1p(-z)
            target=(-4*l**3/9+2*l**2/9+(mp.mpf(398)/81-4*mp.pi**2/9)*l
                    -mp.mpf(2077)/243+8*mp.zeta(3)/9+20*mp.pi**2/27)
            self.assertLess(abs((1-z)*pp(z)[2]-target),mp.mpf('1e-13'))

    def test_three(self):
        with mp.workdps(26):
            p,q=tree('.5')
            self.assertLess(abs(p+2*q-64*(mp.mpf('.75')-mp.log(2))),mp.mpf('1e-23'))
            p,q=tree('.39','-0.13')
            ref=integrate(3,'.39','-0.13')
            self.assertLess(max(abs(x-y) for x,y in zip((p,q),ref)),mp.mpf('1e-22'))

    def test_pp_residue(self):
        with mp.workdps(26):
            p,_=tree('.375',mp.mpf('-.07'))
            self.assertLess(abs(p-integrate(4,'.375','-.07',0)[0]),mp.mpf('1e-22'))
        self.assertTrue(all(pole_audit()['sum'][str(i)]=='0' for i in range(-4,0)))

if __name__=='__main__':
    unittest.main()
