"""Real primary channel, colour factors, CDR tensor and primary finite one-loop insertion."""
from pathlib import Path
import sys,unittest,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from abrr_tree import event,tree,inv,sums,dot,ROOT,probe,compare
from abrr_wick import tensor,TAU,generate,load
from abrr_angles import project,integrand
from abrr_checks import direct_ring,soft,color,direct6,born
from abrr_recoil import verify
from abrr_strip import integrate
from abrr_virt import bdk
from abrr_virt_check import massless,transition,sweep,sample

class RealCheck(unittest.TestCase):
    def test_color_and_odd(self):
        for n in (2,3,4):self.assertLess(color(n),1e-13)
        p=event(np.random.default_rng(943))
        d=sums(p)
        for q in [p[[1,0,2,3,4]],p[[0,1,3,2,4]]]:
            a=sums(q)
            for k in ('CF2f','CFCAf'):
                self.assertAlmostEqual((d[k+'_unsym']+a[k+'_unsym'])/(2*d[k]),1.,places=11)
            self.assertLess(abs(a['X']+d['X'])/d['CF2f'],1e-12)
        self.assertGreater(abs(d['X'])/d['CF2f'],1e-4)

    def test_tree(self):
        p=event(np.random.default_rng(381))
        d=sums(p)
        B=probe(p,'python')
        self.assertAlmostEqual(8*B[3]/d['P'],1.,places=11)
        self.assertAlmostEqual(8*B[2]/d['S'],1.,places=11)
        tt1=sum(sum(probe(p[list(o)],'python')[:2]) for o in [(0,1,2,3,4),(1,0,2,3,4),(0,1,3,2,4),(1,0,3,2,4)])/4
        self.assertAlmostEqual(4*(tt1-.5*sum(B[2:]))/d['W'],1.,places=11)
        for q in (tree(p,photon=[p.sum(axis=0)]),tree(p,gluon=[p[4]])):
            self.assertLess(np.linalg.norm(q)/np.linalg.norm(tree(p)),1e-11)
        self.assertLess(max(abs(x) for x in soft(1e-7)),1e-6)

    def test_tensor(self):
        p=event(np.random.default_rng(943))
        K=p[2]+p[3]
        r=np.array([p[0],p[1],p[4],K])
        s=dot(K,K)
        n=(p[2]-p[3])/np.sqrt(s)
        t=dot(r,n)
        g=tensor(r[None,:],6)[0]
        z6=np.r_[n*np.sqrt(.6),np.sqrt(.4),0]
        a,b=direct6(r,z6)
        v=sum(g[j+2]*t[u]*t[w] for j,(u,w) in enumerate(TAU))
        self.assertAlmostEqual(g[0]/a,1.,places=10)
        self.assertAlmostEqual((g[1]+.6*v)/b,1.,places=10)
        z=(1+s/K[0]**2)/2
        direct=direct_ring(r,z)
        _,ss,mix=project(r[None,:],z)
        np.testing.assert_allclose(np.r_[ss,mix[0]],direct,rtol=2e-10)

    def test_angular_poles(self):
        self.assertLess(max(verify().values()),1e-10)
        p=[.37,.84,.24]
        for pg in [False,True]:
            bare=integrate(p,.44,5.35,pg,64,True)
            matched=integrate(p,.44,5.35,pg,64)
            self.assertLess(abs(bare/matched-1),1e-7)
            pole,fin=integrate(p,.44,4,pg,40)
            def ext(t):return integrate(p,.44,4+2*t,pg,54)+pole/t
            self.assertLess(abs((2*ext(2.**-17)-ext(2.**-16))/fin-1),1e-7)

    def test_euler(self):
        from abrr_euler import algebra,numerical,mp
        for pg in (False,True):
            point=[.45,.53,.88,.14]
            pole,corr,ends,fs=algebra(point,pg)
            with mp.workdps(60):
                val=mp.mpf(int(corr.p))/int(corr.q)+sum(numerical(f,a,b) for f,a,b in zip(fs,ends,ends[1:]))
                raw=integrate(point[:3],point[3],4,pg,48)
                self.assertLess(abs(float(val)/raw[1]-1),1e-10)
                self.assertLess(abs(float(pole)/raw[0]-1),1e-10)

    def test_replicates(self):
        from scipy.stats import qmc
        z='0.5'
        for D in [4,6]:
            d=json.loads((ROOT/f'results/abrr_primary_D{D}.json').read_text())
            a=qmc.Sobol(6,scramble=True,seed=d['seed']).random_base2(d['power'])
            x=np.concatenate([integrand(b,float(z),D,d['cut_on_s34_s15_s25']) for b in np.array_split(a,4)]).mean(axis=0)
            np.testing.assert_allclose(x,d['points'][z]['raw'][0][:5],rtol=5e-8)

    def test_mp_rescue(self):
        from abrr_virt_mp import mp,point,amplitude,stable_remainder
        with mp.workdps(55):
            p=point('1e-9','Gram')
            q=np.array(p.tolist(),dtype=float)[None,:]
            exact=float(amplitude(p)[1])
            self.assertLess(abs(stable_remainder(q)[0]/exact-1),2e-7)

    def test_virtual(self):
        p=np.array([sample(i) for i in range(3)])
        b,h=bdk(p)
        for i,q in enumerate(p):
            self.assertAlmostEqual(b[i]/born(q),1.,places=10)
        ref=json.loads((ROOT/'results/abrr_virt.json').read_text())['points']
        np.testing.assert_allclose([row['EERAD'] for row in ref[:3]],h,rtol=1e-10)
        self.assertLess(abs(sweep()[-1]),1e-4)
        x=.71*(1-.46)/2
        self.assertLess(abs(massless(.29,.46,1e-10)-transition(.29,x,.71-x)),1e-6)

if __name__=='__main__':unittest.main()
