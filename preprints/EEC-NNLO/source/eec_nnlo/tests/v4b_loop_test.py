"""Compare the full s34 sector calculation with independent closed-form and PP answers."""
from pathlib import Path
import json,sys,os,unittest
sys.path[:0]=[str(Path(__file__).resolve().parents[1]/q) for q in ('build/lib','src')]
from v4b_loop import coeff,build,R,CF,CW,CY
from v4b_leading import leading
from v4b_branch import terms,bound
def load(stem):
    return json.loads((R/(stem+'.json')).read_text())
class Branch(unittest.TestCase):
    def test_numerators(self):
        self.assertEqual(bound(*terms()),load('v4b_loop')['powers'])
        self.assertEqual(leading(),load('v4b_leading'))
    def test_external(self):
        data=load('v4b_loop')['points']
        self.assertEqual(len(data),9)
        pp=load('v4g_pp_integral')['points']
        ref=load('ca3_laurent')['points']
        for z,out in data.items():
            x=out['n28'];q=x['all']
            a,b=[float(t) for t in ref[str(float(z))]]
            self.assertLess(abs(q['FAA'][0]+3*a/4)/(1+a),1e-8)
            self.assertLess(abs(q['FAf'][-2]-a)/(1+a),4e-7)
            self.assertLess(abs(q['FAf'][-1]-b)/(1+b),1.3e-6)
            for k in ('FAA','FAf','W','Y'):
                for t,u in zip(x['PP'][k],pp[z]['n96'][k]):
                    self.assertLess(abs(t-u)/(1+abs(u)),1.1e-6)
    @unittest.skipUnless(os.getenv('V4B_SLOW'),'V4B_SLOW=1')
    def test_source(self):
        build()
        y=coeff('.5',14)
        ref=load('v4b_loop')['points']['.5']['n14']
        for k in ('PP','SS','PS','all'):
            for c in ('FAA','FAf'):
                for a,b in zip(y[k][c],ref[k][c]):
                    self.assertLess(abs(a-b)/(1+abs(b)),1e-7)
if __name__=='__main__':unittest.main()
