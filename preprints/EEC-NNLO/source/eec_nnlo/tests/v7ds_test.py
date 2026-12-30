"""D5 transition, optional full REAL*16 rerun and azimuth residue checks."""
from pathlib import Path
import json, os, sys, unittest
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'build/lib')]
import v7ds
import v7ds_check as chk

class Transition(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.full=os.getenv('V7DS_FULL')
        cls.out=chk.run() if cls.full else json.loads((ROOT/'results/v7ds_check.json').read_text())

    def test_exact(self):
        saved=json.loads((ROOT/'results/v7ds.json').read_text())
        self.assertEqual(saved,v7ds.proof())
        self.assertEqual(saved['areas']['total_M0'],'-25*pi**3/384')

    def test_angles(self):
        for t,raw,rot,a,b,err in self.out['azimuth']['rows']:
            self.assertLess(err,1.e-30)
        with chk.mp.workdps(65):
            p,k=chk.inputs()
            p=chk.mp.matrix([-1,2,2,3])/17
            h=chk.mp.norm(p[1:3]*chk.mdot(chk.P,k)/chk.mdot(chk.P,p)-k[1:3])
            d=h*chk.mp.mpf('1.65')
            vals=chk.azimuth(180,p,k,d)
            for j in (0,1):
                self.assertLess(abs(vals[j]-chk.residue(p,k,d,j)),1.e-24)
                self.assertAlmostEqual(float(vals[j]),self.out['azimuth']['rows'][-1][j+1],places=10)

    def test_profile(self):
        for a,v,mode,L,target,profile,computed,err in self.out['layer']['rows']:
            if L<20:continue
            self.assertLess(err,{.25:.00031,.5:5.e-9,.66:8.e-6}[a])
            self.assertLess(abs(computed-target),.007)
        for eps,raw,rot,u,v in self.out['near']['rows']:
            self.assertLess(abs(raw-u),.00002)
            self.assertLess(abs(rot-v),.000004)
        # Saved unmodified comparison is diagnostic, not a requirement for future compilers.
        self.assertAlmostEqual(self.out['shell']['coefficient'],-1.28239786145,places=8)

    def test_riesz(self):
        r=chk.matching()
        self.assertLess(r['max_error'],1e-36)
        self.assertEqual(r['analytic'],self.out['matching']['analytic'])

    def test_fraction(self):
        for L,n,eps,j,x,y,a,b in self.out['fraction']['rows']:
            self.assertLess(abs(j/eps**3-4/15),.001)
            self.assertLess(abs(b),1.7)
            self.assertLess(abs(y),abs(x)/25)

    def test_ordered(self):
        rows=self.out['ordered']['rows']
        for T,L,k,r,s,m in rows:
            self.assertLess(abs(m),12)
            if k>=8:self.assertLess(abs(r-s),.016)
        self.assertAlmostEqual(rows[-1][-1],-11.20717,places=4)

    def test_switch(self):
        w=self.out['windows']
        for L,a,b,x,y,z in w['rows']:
            if L<20:continue
            self.assertLess(abs(z-w['shift']),.002)
            self.assertLess(abs(x),.007)
            if a>.5:self.assertLess(abs(x-y),1.e-6)

if __name__=='__main__':unittest.main()
