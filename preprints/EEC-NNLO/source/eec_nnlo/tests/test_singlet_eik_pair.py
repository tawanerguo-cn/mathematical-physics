"""Pair-preserving mapping, finite insertion, soft-collinear overlap."""
from pathlib import Path
import json,sys,unittest
import itertools
import numpy as np
from mpmath import mp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import singlet_eik as e
import singlet_eik_pair as p
import singlet_eik_tree as t

class PairTests(unittest.TestCase):
    def test_pair(self):
        out=[]
        with mp.workdps(65):
            pt=e.example()
            g=t.Gs(pt)
            for ij in itertools.combinations(range(4),2):
                P2,pairs=p.pairs_P(pt,ij)
                un,M,b,c,s=p.Pframe(pt,ij)
                ell=mp.fsum(sig*mp.log(z) for q,z,sig in pairs)
                self.assertLess(abs(ell-mp.fsum(sig*mp.log(q) for q,z,sig in pairs)),mp.mpf('1e-14'))
                eps=mp.mpf('1e-13')
                plus=p.exact(P2,pairs,eps)
                minus=p.exact(P2,pairs,-eps)
                pole,finite=p.expansion(P2,pairs)
                self.assertLess(abs((plus-minus)*eps/2-pole),mp.mpf('1e-20'))
                self.assertLess(abs((plus+minus)/2-finite),mp.mpf('1e-20'))
                rows=[]
                for x in (1e-2,1e-4,1e-6):
                    n=np.array([2.,3.,6.])/7
                    p5=p.recoil(pt,ij,x,n)
                    self.assertLess(np.max(abs(p5.sum(axis=0)-e.UNIT)),1e-14)
                    self.assertLess(np.max(abs(e.dot(p5,p5))),1e-14)
                    self.assertTrue(np.array_equal(p5[list(ij)],pt[list(ij)]))
                    self.assertLess(np.max(abs(e.dot(p5[-1],p5[:4])-e.dot(p5[-1],pt))),1e-14)
                    v=t.real(p5)
                    approx=g*e.soft(np.vstack([pt,p5[-1]]))
                    rows.append([x,float(v/approx),float(P2*x*(v-approx)/2)])
                self.assertLess(abs(rows[-1][1]-1),1e-3)
                overlap=[]
                axes=e._boost(pt,c,-s,b)
                for i in range(4):
                    n0=axes[i,1:]/axes[i,0]
                    ref=np.cross(n0,[0.,0.,1.]);ref/=np.linalg.norm(ref)
                    line=[]
                    for x in (.01,.001,.0001):
                        n=np.cos(x)*n0+np.sin(x)*ref
                        line.append(float(x*p.local_density(pt,ij,x,n)))
                    self.assertLess(abs(line[-1]-line[-2]),.18*max(1,abs(line[-1])))
                    overlap.append(line)
                out.append(dict(measured=[i+1 for i in ij],P2=float(P2),rr_pole=float(pole),rr_finite=float(finite),
                                x_ratio_subtracted=rows,theta_times_density_at_theta_eq_x=overlap))
        (ROOT/'results/singlet_eik_pair.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':unittest.main()
