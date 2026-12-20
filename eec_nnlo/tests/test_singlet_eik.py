"""Pointwise RR soft matching, Catani poles, angular integration and CDR tests."""
import json,unittest,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import numpy as np
import singlet_eik as e
import singlet_eik_tree as t
import singlet_born as b
from singlet_eik_moment import four_body,insertion,C
from mpmath import mp
report={}

def sphere(d):
    return 2*mp.pi**(d/2)/mp.gamma(d/2)

def direct_angle(z,eps):
    # Feynman parameter for the two denominators, then integrate the single
    # squared propagator over the polar angle. v=r^6/2 removes both endpoint powers.
    dim=3-2*eps
    def integrand(r):
        v=r**6/2
        h=4*z*v*(1-v)
        f=mp.hyp2f1(mp.mpf('0.5')-eps,-eps,dim/2,1-h)
        return 6*r**5*h**(-1-eps)*f
    norm=(4*mp.pi)**eps*mp.exp(mp.euler*eps)/(4*mp.pi)*sphere(dim)
    return 2*z*norm*mp.quad(integrand,[0,mp.mpf('.5'),1])

def generators(N):
    g=[]
    for i in range(N):
        for j in range(i):
            X=np.zeros((N,N),complex);X[i,j]=1
            g.extend([(X+X.T)/2,1j*(X-X.T)/2])
        if i:
            h=np.zeros(N)
            h[:i]=1;h[i]=-i
            g.append(np.diag(h)/np.sqrt(2*i*(i+1)))
    return np.asarray(g)

class TestSinglet(unittest.TestCase):
    def test_color(self):
        obs=[]
        for N in (2,3,4):
            T=generators(N)
            self.assertTrue(np.allclose(np.einsum('aij,bji->ab',T,T),np.eye(len(T))/2))
            tri=np.einsum('aij,bjk,cki->abc',T,T,T)
            q=np.sum(tri**2).real
            a=-np.sum(tri*tri.swapaxes(1,2)).real
            sym=(q-a)/2
            ref=(N*N-1)*(N*N-4)/(16*N)
            self.assertAlmostEqual(sym,ref,places=13)
            obs.append(dict(N=N,T13=float(q),T14=float(a),dd_over_16=float(sym),expected=ref))
        report['color']=obs

    def test_map(self):
        rng=np.random.default_rng(35123)
        errs=[]
        for i in range(30):
            pt,jac=four_body(rng.uniform(.05,.95,size=5))
            self.assertGreater(jac,0)
            n=rng.normal(size=3);n/=np.linalg.norm(n)
            x=rng.uniform(.01,.99)
            p=e.recoiled(pt,x,n);k=p[-1]
            ds=lambda a:(a*e.ETA)@a.T
            self.assertTrue((p[:,0]>0).all())
            errors=[np.max(abs(p.sum(axis=0)-e.UNIT)),np.max(abs(e.dot(p,p))),
                    np.max(abs(ds(p[:4])-(1-x)*ds(pt))),
                    np.max(abs(e.dot(k,p[:4])-e.dot(k,pt))),
                    np.max(abs(e.mapped(p)-pt))]
            errs.append(max(errors))
        self.assertLess(max(errs),2e-13)
        report['max_map_error']=float(max(errs))

    def test_angle(self):
        rows=[]
        with mp.workdps(48):
            for zz in ('0.076','0.548','0.913'):
                z=mp.mpf(zz)
                for eps in (-mp.one/3,-mp.one/2):
                    f=direct_angle(z,eps)
                    a=e.angle(z,eps)
                    err=abs(f/a-1)
                    self.assertLess(err,mp.mpf('1e-38'))
                    rows.append(dict(z=zz,eps=mp.nstr(eps,18),angle=mp.nstr(a,34),relative=mp.nstr(err,8)))
        report['independent_angular_integrals']=rows

    def test_local_poles(self):
        rows=[]
        with mp.workdps(80):
            for i in range(6):
                pt=e.example() if i==0 else b.sample(i)
                pairs=e.charge_interference(pt)
                ell=mp.fsum(sign*mp.log(z) for s,z,sign in pairs)
                ins=e.finite_insertions(pairs)
                self.assertLess(abs(2*ell-ins['rr_pole']),mp.mpf('1e-70'))
                self.assertEqual(ins['rr_pole']+ins['rv_pole'],0)
                self.assertLess(abs(ins['sum']-insertion(pt)),mp.mpf('1e-12'))
                self.assertLess(abs(ins['sum']-e.finite_insertions(pairs,mp.log(3))['sum']),mp.mpf('1e-70'))
                # Independently extract the residue and constant of the unexpanded insertion operators.
                eps=mp.mpf('1e-15')
                f=e.exact_insertions(pairs,eps)
                g=e.exact_insertions(pairs,-eps)
                errs=[]
                for idx,key in enumerate(('rr','rv')):
                    residue=(f[idx]-g[idx])*eps/2
                    constant=(f[idx]+g[idx])/2
                    errs.extend([abs(residue-ins[key+'_pole']),abs(constant-ins[key+'_finite'])])
                self.assertLess(max(errs),mp.mpf('1e-25'))
                # CDR continuation: keep D-dependent Born through multiplication,
                # only then take the limit. The derivative multiplying opposite poles cancels.
                inv=[mp.mpf(x) for x in b.invariants(pt)]
                g0=b.Gs(*inv,4)
                drip=(b.Gs(*inv,4-2*eps)*sum(f)+b.Gs(*inv,4+2*eps)*sum(g))/2
                self.assertLess(abs(drip-g0*ins['sum']),mp.mpf('1e-23'))
                rows.append(dict(i=i,Gs=mp.nstr(g0,16),max_expansion_error=mp.nstr(max(errs),6),
                                 **{k:mp.nstr(v,23) for k,v in ins.items()}))
        report['local_insertions_without_kappa_Gs_over_32']=rows

    def test_real_soft(self):
        pt=e.example()
        n=np.array([2.,3.,6.])/7
        g=t.Gs(pt)
        rows=[]
        for x in (.2,.01,1e-3,1e-4,1e-5,1e-6,1e-7,1e-8):
            p=e.recoiled(pt,x,n)
            j=t.currents(p)
            ward=[]
            for v in j.values():
                ward.extend([np.linalg.norm(v[0])/np.linalg.norm(v),
                    np.linalg.norm(np.einsum('r,mr...->m...',p[-1]*e.ETA,v))/(np.linalg.norm(v)*p[-1,0])])
            self.assertLess(max(ward),1e-12)
            a=t.five(j)
            ref=e.soft(p)*g
            if x<=.01:self.assertLess(abs(a/ref-1),5*x)
            rem=x*(1-x)**2/2*t.subtracted(p,C)
            rows.append(dict(x=x,real=float(a),soft=float(ref),ratio=float(a/ref),
                             max_Ward=float(max(ward)),C_weighted_remainder_density=float(rem)))
        self.assertLess(abs(rows[-1]['C_weighted_remainder_density']/rows[-2]['C_weighted_remainder_density']-1),1e-5)
        report['soft_scan']=dict(p4=pt.tolist(),direction=n.tolist(),Gs=float(g),rows=rows)

    def test_collinear(self):
        # A dipole alone is O(theta^-2). The interference is no worse than O(theta^-1).
        pt=e.example()
        rows=[]
        for i in range(4):
            n=pt[i,1:]/pt[i,0]
            a=np.cross(n,[0.,0.,1.]);a/=np.linalg.norm(a)
            vals=[]
            for theta in (1e-2,1e-3,1e-4,1e-5):
                p=e.recoiled(pt,.18,n*np.cos(theta)+a*np.sin(theta))
                vals.append([theta,float(theta*t.real(p)),float(theta*e.soft(p))])
            v=np.asarray(vals)
            self.assertLess(np.max(abs(v[-1,1:]/v[-2,1:]-1)),.1)
            rows.append(dict(leg=i+1,theta_real_times_theta_soft_times_theta=vals))
        report['collinear_scan']=rows

    def test_tree_permutations(self):
        gs_errors=[]
        rr_errors=[]
        for i in range(10):
            pt=b.sample(i)
            q=t.Gs(pt)
            gs_errors.append(abs(q/b.Gs(*b.invariants(pt))-1))
            self.assertAlmostEqual(t.Gs(pt[[1,0,2,3]])/q,-1.,places=11)
            p=e.recoiled(pt,.23,np.array([2.,3.,6.])/7)
            a=t.real(p)
            for perm in ([1,0,2,3,4],[0,1,3,2,4],[2,3,0,1,4]):
                rr_errors.append(abs(t.real(p[perm])/a-1))
        self.assertLess(max(gs_errors),1e-12)
        self.assertLess(max(rr_errors),1e-10)
        report['max_relative_Gs_against_singlet_born']=float(max(gs_errors))
        report['max_relative_real_permutation']=float(max(rr_errors))

    @classmethod
    def tearDownClass(cls):
        (ROOT/'results/singlet_eik.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':unittest.main()
