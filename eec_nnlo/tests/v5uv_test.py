"""Three-patch UV regression. Does not recompute the full grid."""
from pathlib import Path
from contextlib import redirect_stdout
from itertools import permutations
from math import comb,prod
import json,sys,io,subprocess,unittest
sys.path[:0]=[str(Path(__file__).resolve().parents[1]/q) for q in ('build/lib','src')]
import numpy as np
from mpmath import mp
from v4b_tree import F,ROOT,pairs,relabel,rows
from v4b_uv import counterterm
from v5uvbound import bound
from v5uv import build

def data(name):
    return json.loads((ROOT/'results'/f'{name}.json').read_text())['points']

def exact_weighted(S,W):
    # Direct 196 rows. Summing E0 over all 24 labels already performs
    # the four-term exchange average. No denominator factorization.
    d=10**104
    # The numerator degree is 3, with 4 propagators. Use scaled
    # integers to avoid an unnecessarily large rational evaluation.
    s=[F(int(mp.nint(a*d))) for a in S]
    t=[[F(0) for _ in range(4)] for i in range(5)]
    for p in permutations(range(4)):
        x=relabel(s,p)
        A={m:sum(v for v,(i,j) in zip(x,pairs) if (m>>i)&(m>>j)&1)
           for m in (3,5,6,7,9,10,11,12,13,14)}
        for i,dn,k,P in rows():
            t[i][k]+=P(*x)/prod(A[j] for j in dn)
    out=np.zeros((4,4))
    for i,v in enumerate(t):
        for k,a in enumerate(v):
            for j in range(k+1):
                out[(0,1,1,2,3)[i],j]+=float(a*d)*float(W)*comb(k,j)*4**(k-j)*(-2)**j/4
    return out

def direct(sector,z,X,Y,beta,r):
    # Use unscaled equations, also for axis limits approached with a
    # tiny positive regulator. Exact rational sums for each D^n coefficient.
    with mp.workdps(115):
        z,X,Y,beta,r=map(mp.mpf,map(str,(z,X,Y,beta,r)))
        X=X or mp.mpf('1e-12')
        Y=Y or mp.mpf('1e-12')
        T=mp.sqrt(z)/(1+mp.sqrt(1-z))
        t0,P,a=[(X,X*Y,Y*beta),(X,X*Y*beta,Y),(X*Y,X,beta)][sector]
        t=T*t0
        ang=a*mp.pi/2
        B=mp.sqrt(1-(t*mp.cos(ang))**2)
        p=P*B
        M=mp.sqrt(p*p+t*t)
        q,s=M*mp.cos(ang),p*mp.sin(ang)
        rr=q*q+s*s
        c=(1+t*t)*(1+rr)
        u=((q-t)**2+s*s)/c
        v=((q+t)**2+s*s)/c
        m=4*(1-z)*t*t/z/(1-t*t)**2
        D=mp.sqrt((1-r)**2+4*r*(1-z+z*m))
        x=2*(1-m)/(1+r+D)
        y=r*x
        g=z*x*y
        S=(g,(x-g)*u,(x-g)*(1-u),(y-g)*v,(y-g)*(1-v),m)
        jac=mp.pi/2*T*B*X*(1 if sector==2 else Y)
        dm=2*m/t*(1+t*t)/(1-t*t)
        J=(p*p+(t*mp.sin(ang))**2)/M
        a=X**4*Y**(2 if sector==2 else 4)
        W=2*(x*y)**2*x/D*dm*jac*2*J/mp.pi/(1+rr)**2*X*Y
        L=4*z*(1-z)*m*(x*y)**2*(s/(1+rr))**2/a
        return np.array(S,float),exact_weighted(S,a),np.array([W/a,L],float)

def node(sector,z,X,Y,beta,r):
    s=' '.join(map(str,(sector,z,X,Y,beta,r)))+'\n'
    v=np.fromstring(subprocess.check_output([ROOT/'build/v5uv'],input=s.encode()),sep=' ')
    return v[:6],v[6:22].reshape(4,4),v[-2:]

class PatchTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with redirect_stdout(io.StringIO()): build()
    def test_power(self):
        cert=bound()
        self.assertEqual(len(cert),4)
        for v in cert.values():
            self.assertEqual(v['minima'],[1,0,0,0,0,0])
            self.assertEqual(v['checks'],[11352,13968,1752,3024,24])
    def test_axes(self):
        for i in range(3):
            for x,y in [(.36,.45),(.0,.37),(.71,.0),(.0,.0)]:
                args=i,(.05,.5,.95)[i],x,y,.66,.37
                with self.subTest(args=args):
                    got=node(*args)
                    ref=direct(*args)
                    for a,b in zip(got,ref):
                        np.testing.assert_allclose(a,b,rtol=5e-10,atol=5e-10)
                    self.assertAlmostEqual(sum(got[0]),1.,places=13)
    def test_integrated(self):
        old=data('v4b_uv')
        ref=data('v5uv_grid')
        self.assertEqual({(p['z'][1:],p['n']) for p in ref},{(z,n) for z in old for n in (16,26)})
        for p in ref:
            f,a,d,e=np.asarray(p['parts']).sum(axis=0)
            t=np.array([f+e,a-e/2,d])
            np.testing.assert_allclose(t,p['T'],rtol=2e-13,atol=2e-13)
            u=np.array(counterterm(t.tolist()))
            np.testing.assert_allclose(u,p['U'],rtol=2e-13,atol=2e-13)
            v=np.array(old[p['z'][1:]]['UV'])
            err=abs(u-v)/(1+abs(v))
            np.testing.assert_allclose(err,p['err'],atol=2e-13)
            if p['n']==26:
                self.assertTrue((err.max(axis=0)<[5e-8,3e-7,1.5e-6,8e-6]).all())
        base=data('v5uv_base')
        row=next(p for p in base if p['n']==10)
        g=np.fromstring(subprocess.check_output([ROOT/'build/v5uv','.5','10','-3','4']),sep=' ')
        np.testing.assert_allclose(g.reshape(4,4,4),row['parts'],rtol=1e-8,atol=2e-8)
        u,v=[np.array(p['U']) for p in base if p['n']==16]
        np.testing.assert_allclose(u,v,rtol=2e-10,atol=2e-10)
if __name__=='__main__':unittest.main()
