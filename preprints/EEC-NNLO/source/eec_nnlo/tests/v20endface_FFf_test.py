"""New FFf forward closure and its independent numerical projections."""
import unittest
import sympy as s
from v20endface_FFf import assemble,closed,endpoints
from v20endface import read,e
from v20endface_contact import matching
from endpoints import _read

class TestFFfClosure(unittest.TestCase):
    def test_full(self):
        self.assertEqual(assemble(),read('results/v20endface_FFf.json'))
        a=closed()
        self.assertEqual(endpoints()['v0'],a['V0'])
        self.assertEqual(matching('FFf',remainder=a['R_FFf'])['V0'],a['V0'])
        self.assertFalse(endpoints(normalized_total=True)['v0'].free_symbols)
        self.assertLess(abs(float(a['V0'])-0.7015524450071083),2.e-15)

    def test_exchange_symmetry(self):
        U,V,W,S,R,T,r=s.symbols('U V W S R T r')
        raw=read('results/v20endface_primary33.json')['rows']
        self.assertEqual(len(raw),33)
        v=sum(_read(f)*U**a*V**b*W**c*S**(-k)*R**i*T**j for (a,b,c,k,i,j),f in raw)
        self.assertEqual(s.cancel(v-v.xreplace({r:1-r,R:V-W-R,T:S-U-V-T})),0)

    def test_independent_projections(self):
        self.assertLess(read('results/v20endface_radial.json')['18']['maxdiff'],1.e-24)
        for v in read('results/v20endface_pp_check.json').values():
            self.assertLess(v[-1]['scaled_difference'],1.e-12)
        for v in read('results/v20endface_pscheck.json').values():
            self.assertLess(v[-1]['scaled_error'],1.e-9)
        self.assertEqual(s.expand(_read(read('results/v20endface_psexact.json')['GS']['value'])).coeff(e,-3),0)

if __name__=='__main__':unittest.main()
