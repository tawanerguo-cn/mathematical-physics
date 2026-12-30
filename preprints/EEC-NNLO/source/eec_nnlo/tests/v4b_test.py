"""Run from eec_nnlo. Optional V4B_SLOW=1 reruns EERAD3 and the angular grid."""
from pathlib import Path
import json,sys,os,unittest
sys.path[:0]=[str(Path(__file__).resolve().parents[1]/q) for q in ('build/lib','src')]
from v4b_tree import *
from v4b_codegen import regular,invariant
from v4b_bound import bound
from v4b_check import matrix,sample,symbolic
from v4b_uv import counterterm
def data(name):
    return json.loads((ROOT/'results'/('v4b_'+name+'.json')).read_text())
class V4B(unittest.TestCase):
    def test_rows(self):
        expected=json.loads((ROOT/'data/v4b_tree.json').read_text())
        self.assertEqual(json.loads(json.dumps(archive())),expected)
        self.assertEqual(len(rows()),196)
        for pol in regular():
            for q in pol:
                self.assertTrue(all((4*v).q==1 for h,v in invariant(q).terms()))
    def test_prop(self):
        S=[F(i,21) for i in range(1,7)]
        t=at(S)
        self.assertEqual((t[0],t[-1]),(F(2794141,45375),F(112,165)))
        for D in [4,F(7,2)]:
            for J in [1,2]:
                P=poly(D,J)
                self.assertEqual(tuple(q(*S) for q in P),numeric(S,D,J))
                for g in ((0,1,3,2),(1,0,2,3)):
                    t1=raw(S,D,J);t2=raw(relabel(S,g),D,J)
                    self.assertEqual(t1[:3],t2[:3])
                self.assertEqual(t1[-1],raw(relabel(S,(2,1,0,3)),D,J)[-1])
                self.assertEqual(uv(P)[-1],4*P[-1]/3)
        self.assertRaises(ValueError,poly,4,0)
    def test_physical(self):
        for D in (4,6):
            s,reference=matrix(sample(11),D)
            for x,y in zip(raw(s,D),reference):
                self.assertLess(abs(x-y)/(1+abs(y)),1e-11)
    def test_bound(self):
        self.assertEqual(bound(),data('bound'))
        self.assertTrue(data('check')['exact_D4_identity'])
    def test_uv(self):
        U=data('uv')['points']
        self.assertEqual(len(U),9)
        for z,k in U.items():
            a=k['tree4']
            self.assertEqual(k['UV'],[list(q) for q in counterterm(a)])
            for row,err in zip(a,k['direct_minus_matching']):
                self.assertLess(max(abs(d)/(1+abs(r)) for r,d in zip(row,err)),5e-7)
        self.assertAlmostEqual(U['.5']['UV'][-1][-1],-221.25648327051252,places=7)
    @unittest.skipUnless(os.getenv('V4B_SLOW'),'V4B_SLOW=1')
    def test_slow(self):
        self.assertTrue(symbolic())
        from v4b_grid import build,gg
        build()
        for a,b in zip(gg('.5',14),data('gg')['points']['.5']['n14']):
            for x,y in zip(a,b):
                self.assertLess(abs(x-y)/(1+abs(y)),1e-8)
if __name__=='__main__':unittest.main()
