"""Run python tests/v5dp_test.py -v. Set V5DP_FULL=1 for the Fortran finite check."""
from pathlib import Path
import sys,json,unittest,os
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'build/lib')]
import v5dp as d
import v5dp_exchange as x

class DP(unittest.TestCase):
    def test_insertions(self):
        got=json.loads(json.dumps(d.run(),default=str))
        self.assertEqual(got,json.loads((ROOT/'results/v5dp.json').read_text()))
        for layer in ('DR','ER'):
            a=got['three'][layer]
            self.assertEqual(a['sum'][:-1],['0']*4)
            self.assertNotEqual(a['without_A21'][1],'0')
        self.assertNotEqual(got['four']['q_ordered'][1][-1],'0')
    def test_exchange(self):
        data=json.loads((ROOT/'results/v5dp_exchange.json').read_text())
        self.assertEqual(x.tree_proof(),data['exact_denominators'])
        with x.mp.workdps(55):
            for j,(P,row) in enumerate(zip(x.POINTS,data['points'])):
                got=x.average(x.point(P),j==0)
                for value,key in zip(got,('cdr','literal','relabelled','cdr_minus_literal')):
                    self.assertEqual(x.mp.nstr(value,35),row['exchange_S4'][key])
                self.assertLess(row['direct']['scaled_error'],1.e-27)
    @unittest.skipUnless(os.getenv('V5DP_FULL'),'V5DP_FULL=1')
    def test_fortran(self):
        data=x.run()
        self.assertEqual(len(data['points']),3)
        for row in data['points']:
            self.assertLess(row['direct']['scaled_error'],1.e-27)
if __name__=='__main__':unittest.main()
