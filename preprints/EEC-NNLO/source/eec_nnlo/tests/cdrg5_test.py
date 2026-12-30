"""Quick tests from eec_nnlo; regenerate tables separately with src/cdrg5.py."""
import sys,os,json,unittest
from pathlib import Path
sys.path[:0]=[str(Path(__file__).resolve().parents[1]/q) for q in ('build/lib','src')]
from cdrg5 import poly,regulated,BASE,C,F,load1
from cdrg5_exact import invariants,sij
import numpy as np
def read(f):
    return json.loads((BASE/f).read_text())
class CDR(unittest.TestCase):
    def test_event(self):
        case=read('pure5_rational.json')
        out=read('cdrg5_exact.json')
        self.assertEqual(out['total'],case['exact'])
        for r,g,t in zip(out['raw'],out['ghost'],out['total']):
            self.assertEqual(F(r)+F(g),F(t))
        s=[F(int(c),case['denominator']**2) for c in sij(np.array(case['integers'],int))]
        for d in (4,F(7,2)):
            P=poly(d)
            self.assertEqual([str(f(*s)) for f in P],out['finite_J1'][str(d)])
            self.assertEqual([len(f) for f in P],[478,478,612 if d==4 else 615])
    def test_tables(self):
        data=read('cdrg5_poly.json')
        T=load1()
        for i in range(3):
            for d in range(5):
                q=C.from_dict({tuple(h):v for h,v in data['total'][i][d]})
                self.assertEqual(q,T['raw'][i][d]+T['ghost'][i][d])
        for d,row in read('cdrg5_eval.json').items():
            self.assertLess(max(row['max_scaled_error'].values()),1e-10)
            self.assertGreater(max(abs(r['ghost'][2]) for r in row['tests']),.01)
    def test_symmetries(self):
        h=load1()
        for tag in ('raw','ghost'):
            for row in h[tag]:
                for q in row:
                    self.assertTrue(all(2<=sum(t)<=4 for t,v in q.terms()))
        self.assertFalse(any(h['ghost'][0]))
        self.assertRaises(AssertionError,regulated,4,0)
    @unittest.skipUnless(os.environ.get('CDRG5_SLOW'),'set CDRG5_SLOW=1 to repeat polynomial identity checks')
    def test_exact_abelian(self):invariants()
if __name__=='__main__':unittest.main()
