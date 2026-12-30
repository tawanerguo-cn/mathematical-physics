"""Regression checks for the non-singlet exchange VP insertion only."""
import json,sys,unittest
from pathlib import Path
import mpmath as mp
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from exch import OUT, points
from exch_kernel import c40
from exch_dual import routing,average,one_dimensional,moments,quadrature
from exch_reduce import integrate_branch,w
from exch_validate import trace,sample,invariants,symbolic

class ExchangeVP(unittest.TestCase):
    def test_interference(self):
        p=sample(33)
        x=trace(p)
        self.assertLess(x[1],1e-12)
        self.assertLess(abs(c40(*invariants(p))-x[0]),1e-10*(1+abs(x[0])))

    def test_poles(self):
        self.assertEqual(symbolic()['sum']['-1'],0)

    def test_angle_dilog(self):
        with mp.workdps(32):
            r=(3+2*w)/(1+2*w+3*w*w)**2
            h=w*(1-w)/(2-w)
            plain,mixed=integrate_branch(r,h)
            f=s.lambdify(w,r,'mpmath')
            self.assertLess(abs(plain-mp.quad(f,[0,1])),mp.mpf('1e-26'))
            self.assertLess(abs(mixed-mp.quad(lambda x:f(x)*mp.log(x*(1-x)/(2-x)),[0,1])),mp.mpf('1e-26'))

    def test_routing(self):
        values=routing()['rho2_limit']
        self.assertEqual(values,{'1234':0,'2143':0,'dual':s.Rational(1,4)})
        self.assertIn('mean',average())

    def test_mellin(self):
        self.assertEqual(len(one_dimensional()),4)
        p,q=moments()
        exact=[p,q,s.expand(-20*p/9+4*q/3)]
        num=quadrature(32)
        for a,b in zip(exact,num):
            self.assertLess(abs(float(a)-float(b)),1e-10)
        self.assertLess(abs(float(exact[2])+0.10593514170223637),1e-15)

    def test_small_angle(self):
        from exch_small import angular,simplex
        with mp.workdps(32):
            values=angular(mp.mpf('.2'),mp.mpf('.3'))
            self.assertLess(max(values['phi_dev'],values['integrated_dev']),mp.mpf('1e-25'))
        ref=json.loads((OUT/'exch_small.json').read_text())
        vals=simplex(40)
        for h in ('b','c'):
            self.assertLess(abs(vals[h]-float(ref['decimal'][h])),1e-9)

    def test_back(self):
        from exch_back import angular,simplex
        with mp.workdps(32):
            values=angular(mp.mpf('.2'),mp.mpf('.3'))
            self.assertLess(values['integrated_dev'],mp.mpf('1e-25'))
        ref=json.loads((OUT/'exch_back.json').read_text())
        vals=simplex(48)
        for h in ('b','c'):
            self.assertLess(abs(vals[h]-float(ref['decimal'][h])),1e-8)

    def test_linear(self):
        from exch_linear import angular
        with mp.workdps(42):
            inputs,roots,result=angular('1/2','1/3','2/5')
            ref=json.loads((OUT/'exch_linear.json').read_text())['points']['1/2,1/3,2/5']
            self.assertTrue(all(u<=0 or u>=1 for u in roots))
            for a,b in zip(result,ref['direct']):
                self.assertLess(max(abs(x-mp.mpf(y)) for x,y in zip(a,b)),mp.mpf('1e-28'))

    def test_grid(self):
        with mp.workdps(30):
            row=points(['0.5'],16,4)['0.5']
            self.assertLess(row['B_abs_dev'],mp.mpf('4e-6'))
            self.assertLess(abs(row['C']-mp.mpf('2.83377779')),mp.mpf('7e-5'))
            data=json.loads((OUT/'exch.json').read_text())['runs']['n52_p5']
            self.assertEqual(len(data),9)
            self.assertLess(max(mp.mpf(x['B_abs_dev']) for x in data.values()),mp.mpf('1e-6'))

if __name__=='__main__':
    unittest.main()
