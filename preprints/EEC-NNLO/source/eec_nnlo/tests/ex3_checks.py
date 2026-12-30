"""Run as python tests/ex3_checks.py -v. Set EX3_SLOW=1 to rerun full endpoint transport."""
import json
import sys
import os
import unittest
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
sys.path.insert(0,str(ROOT/'build/lib'))
from ex3_solve import *
import nlo

def data(name):return json.loads((ROOT/'results'/name).read_text())
class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        precision.dps=85
        mp.mp.dps=85

    def test_angle(self):
        V,*_=bundle()
        rows=load()
        for key,ref in data('exch_linear.json')['points'].items():
            z,P,R=map(Q,key.split(','))
            Y=(1-P)/(1-z*P)
            seed=angular_seed(V,P,Y,R)
            for row,targets in zip(rows,ref['direct'],strict=True):
                for d,want in zip(row,targets,strict=True):
                    got=sum(arb(h.val(P,Y,R,0))*seed[V.index(k)] for k,h in d.items())
                    self.assertTrue(abs(got-arb(want))<arb('5e-38'))

    def test_hermite(self):
        V,M,W,N,T=bundle()
        self.assertEqual([len(V),len(W)],[65,394])
        for z in ('1/2','4/9','7/12'):
            S=System(z,W,N,T)
            pts,mat=S.numerical()
            self.assertTrue(all(j<i for i,row in enumerate(mat) for j,k,h in row))
            self.assertTrue(all(t.is_finite() for t in pts))
            self.assertEqual(S.D.degree(),len(pts))
            self.assertEqual(S.D.gcd(S.D.derivative()).degree(),0)

    def test_majorant(self):
        # F=(1, log x, -Li2(1-x)). Its last derivative is -log(x)/(1-x).
        # For x in (0,1), d Li2(1-x) / dx=log x/(1-x).
        P=fmpq(1,2)
        pts=[acb(0),acb(1)]
        mat=[[],[(0,0,1)],[(1,1,1)]]
        init=[acb(1),acb(P).log(),-acb(P).polylog(2)]
        for e in [0,1]:
            rows,_=reach(pts,mat,P,init,e,34,.36)
            for v,x in zip(rows,[1,0,(-arb(2).zeta() if e==0 else 0)],strict=True):
                self.assertTrue(v[0][0].overlaps(acb(x)))
                self.assertTrue(v[0][0].rad()<arb('1e-13'))

    def test_grid(self):
        cert=data('ex3_cert.json')['points']
        self.assertEqual(len(cert),9)
        for arg,rows in cert.items():
            row=rows[0]
            for key in ('B','log_integral','C'):
                r=row[key]
                self.assertLess(abs(mp.mpf(r['imag_center'])),mp.mpf(r['radius']))
                self.assertLess(mp.mpf(r['radius']),mp.mpf('1e-30'))
            b=mp.mpf(row['B']['real_center'])
            self.assertLess(abs(b-nlo.identical(mp.mpf(arg))),mp.mpf(row['B']['radius']))
            self.assertLess(abs(mp.mpf(row['C_minus_direct'])),mp.mpf('1.1e-6'))

    def test_direct_angular_quadrature(self):
        exact=mp.mpf(data('ex3_cert.json')['points']['0.5'][0]['C']['real_center'])
        rows=data('ex3_direct.json')['points']+data('ex3_direct_fine.json')['points']
        last=mp.mpf('1e-7')
        for row in rows:
            x=arb(row['C'])
            d=abs(mp.mpf(x.mid().str(60,radius=False))-exact)
            self.assertLess(d,last)
            last=d
        self.assertLess(last,mp.mpf('2e-19'))

    def test_paths(self):
        cert=data('ex3_cert.json')['points']
        other=data('ex3_grid.json')
        self.assertEqual(len(other),5)
        for arg,rows in other.items():
            exact=mp.mpf(cert[arg][0]['C']['real_center'])
            self.assertEqual(len(rows),2)
            a,b=rows
            self.assertLess(abs(mp.mpf(a['C'])-exact),mp.mpf('1e-21'))
            self.assertLess(abs(mp.mpf(b['C'])-exact),mp.mpf('1e-34'))

    @unittest.skipUnless(os.getenv('EX3_SLOW'),'set EX3_SLOW=1 for exact-table transport')
    def test_nonzero_scale(self):
        f,a=evaluate('1/2','3/4',10)
        self.assertTrue((f+2*a).contains(0))
        rec=data('ex3_cert.json')['points']['0.5'][0]
        self.assertTrue(a.contains(arb(rec['C']['real_center'])-arb(rec['B']['real_center'])))
        self.assertTrue(a.rad()<arb('1e-10'))

if __name__=='__main__':unittest.main()
