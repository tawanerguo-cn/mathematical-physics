"""Checks on the DAK finite soft increment. No Fortran compiler required."""
import json,unittest
import numpy as np
from v7rv import ROOT,density,summarize
from v7rv_verify import hmap,hard

class Delta(unittest.TestCase):
    def test_jacobian(self):
        t=np.linspace(.0001,.9999,71)
        p=t*(1-t)
        for X in [.001,.35,.8,.99]:
            k=1-X
            c=X*np.sqrt(k)*(1-4*p)/(k+p*X*X)
            g=2/(c+np.sqrt(4+c*c))
            h=hmap(t,X)
            self.assertTrue(np.all(np.diff(h)>0))
            np.testing.assert_allclose(h*(1-h),p*g*g,rtol=0,atol=3e-15)
        self.assertAlmostEqual(hmap(.35,.8),.29328368575242236,places=14)
        self.assertAlmostEqual(density(.5),3*np.log(2)-2*np.sqrt(2)*np.arcsinh(1.),places=14)
        self.assertAlmostEqual(density(1.e-18)+.5*np.log(1.e-18),-.5,places=7)
    def test_counterexample(self):
        d=hard()
        self.assertLess(abs(d['density_integral']),1.e-10)
        self.assertAlmostEqual(d['angular_correction'],-.35657487739818,places=11)
        np.testing.assert_allclose(d['direct_48_96_192'],d['angular_correction'],atol=3e-11,rtol=0)
    def test_shell(self):
        records=json.loads((ROOT/'results/v7rv_shell.json').read_text())['replicas']
        self.assertEqual(sum(r['n_quad'] for r in records),968)
        # Free-volume validation from independent inclusion-exclusion.
        from v7rv_shell import volume_bounds
        for j,(lo,hi) in enumerate([(7,6),(8,7),(8,6)]):
            a,b=volume_bounds(10.**(-lo),10.**(-hi))
            p=np.array([r['phase'][j] for r in records])
            self.assertLess(max(a-p.mean(),p.mean()-b),4*p.std(ddof=1)/len(p)**.5)
        y=np.array([r['A4'] for r in records])
        np.testing.assert_allclose(y[:,0]+y[:,1],y[:,2],rtol=1e-12,atol=1e-11)
        for r in records:
            np.testing.assert_allclose(np.array(r['raw'])+r['delta'],r['A4'],rtol=1e-12)
            np.testing.assert_allclose(np.array(r['pair_I0']).sum(1),np.array(r['A4'])[:,0],rtol=1e-12)
        self.assertAlmostEqual(y[:,2,0].mean(),-1.05455780618244,places=6)
    def test_edge(self):
        from v7rv_edge import exact,h,edge_integral
        from scipy.stats import qmc
        rec=json.loads((ROOT/'results/v7rv_edge.json').read_text())
        self.assertEqual(rec['exact'],exact())
        self.assertEqual(exact()['A_L3'],'83/1728')
        self.assertEqual(exact()['B_L4'],'-1/48')
        self.assertEqual(exact()['B_L3'],'5/72')
        self.assertEqual(exact()['btb_A_L4'],'-1/48')
        self.assertEqual(exact()['btb_B_L4'],'11/144')
        self.assertEqual(exact()['btb_A_L5'],'1/360')
        self.assertEqual(exact()['btb_B_L5'],'-1/180')
        self.assertEqual(exact()['btb_2A_plus_B_L4'],'5/144')
        np.testing.assert_allclose(edge_integral(),[-17/12,-17/12,2/3],rtol=1e-12)
        x=qmc.Sobol(3,bits=52,seed=7700).random_base2(16)
        r=rec['records'][-3]
        np.testing.assert_allclose(h(x,100,48).mean(1),r['replicas'][0],rtol=1e-11)
        # Independent direct averaging of both angular terms on a smooth slice.
        u=.21;v=.18;k=1-u-v;L=3.;p=1/(1+np.exp(L))
        b=v/(u+v);rho=np.sqrt(1+4*b*(1-b)*u*v/k)
        m2=b*v+k*(1+rho-2*b*v)/(2*(u+k))
        A=b*b*u*v/m2/(1-v);C=m2/(1-u)
        phi=np.arange(2048)/2048
        def inv(a):return a*(1-p)+(1-a)*p-2*np.sqrt(a*(1-a)*p*(1-p))*np.cos(2*np.pi*phi)
        I=inv(A);K=inv(C)
        t=(1-v)*I/((1-v)*I+(1-u)*K)
        ref=np.mean(((A-p)/I+(C-p)/K)*density(t))
        y=np.column_stack((0*phi-np.log(u)/7,0*phi-np.log(v/(1-u))/7,phi))
        self.assertAlmostEqual(h(y,L,4)[0].mean()*L**3/(2*k+u*u+v*v)/49,ref,places=10)
    def test_deep_shell(self):
        obj=json.loads((ROOT/'results/v7rv_low.json').read_text())
        z=np.asarray([r['A4'] for r in obj['replicas']])
        np.testing.assert_allclose(z[:,0]+z[:,1],z[:,2],rtol=0,atol=5e-11)
        np.testing.assert_allclose(z.mean(0),obj['mean'])
        np.testing.assert_allclose(z.std(0,ddof=1)/np.sqrt(len(z)),obj['se'])
        self.assertAlmostEqual(z.mean(0)[2,0],-.24309658542695,places=6)
    def test_archive(self):
        read=lambda f:json.loads((ROOT/'results'/f).read_text())
        main=read('v7rv.json')
        cases=summarize(main)
        self.assertEqual(len(cases),19)
        row=cases[0]
        self.assertTrue(all(max(map(abs,r['min_max_logit']))<main['limit'] for r in main['replicas']))
        self.assertAlmostEqual(row['delta_C_3_5'],38.69013003,places=5)
        self.assertGreater(min(c['delta_A4'] for c in cases),0)
        verify=read('v7rv_verify.json')
        self.assertLess(max(map(abs,verify['tree_I0_residual'])),1.e-9)
        self.assertLess(verify['tree_most_relative'],1.e-7)
        self.assertLess(np.max(abs(np.asarray(verify['coarse_grid_minus_main_7350_7351']))),3e-5)
        for p in verify['fortran']:
            self.assertAlmostEqual(p['h'],p['raw_h'],places=13)
            self.assertAlmostEqual(p['raw_B'],p['expect_B'],places=11)
            self.assertAlmostEqual(p['raw_softfinite'],p['expect_softfinite'],places=11)
        rr=read('v7rv_rr.json')
        for d in [rr,verify['direct_mc']]:
            for i,k in enumerate(('delta_A4','delta_B4')):
                j=i if d is rr else i+2
                self.assertLess(abs(d['mean'][j]-row[k]),4*d['se'][j])
        self.assertAlmostEqual(rr['mean'][2],72*rr['mean'][0]+8*rr['mean'][1],places=10)
        self.assertLess(abs(rr['mean'][2]-3*row['delta_C_3_5']),4*rr['se'][2])
if __name__=='__main__':unittest.main()
