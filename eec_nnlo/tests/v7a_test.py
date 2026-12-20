"""Quick checks using the archived randomized Sobol replicas."""
from pathlib import Path
import unittest,gzip,csv,json
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
class A5(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out=json.loads((ROOT/'results/v7a.json').read_text())
        cls.proof=json.loads((ROOT/'results/v7a_proof.json').read_text())
        cls.data=[json.loads(x) for x in gzip.decompress((ROOT/'data/v7a.jsonl.gz').read_bytes()).splitlines()]
        with (ROOT/'results/v7a_shell.csv').open() as f:
            cls.table=[r for r in csv.DictReader(f) if r['seed']=='all']
    def test_harmonic(self):
        self.assertEqual(self.proof['proof']['residuals'],[0]*4)
        for n in ['S3C45','S3C54','S5C34','S5C43']:
            k,old,new,allr,accepted=self.proof['rays'][n][-1]
            self.assertEqual((k,accepted),(6,4))
            self.assertGreater(abs(old),1e-4)
            self.assertLess(abs(new),5e-8)
            self.assertAlmostEqual(new,allr)
    def test_replicas(self):
        self.assertEqual(len(set(d['seed'] for d in self.data)),208)
        self.assertTrue(all(d['power']==16 for d in self.data))
        t=np.array([d['rows'] for d in self.data])
        self.assertTrue(np.isfinite(t).all())
        x=t[:,5:,1].sum(1)
        B=t[:48,:5,1].sum(1)
        var=sum(z.var(ddof=1)*len(z) for z in (x[:48],x[48:112],x[112:]))/len(x)**2
        np.testing.assert_allclose([x.mean(),var**.5],self.out['delta'])
        np.testing.assert_allclose(72*np.array(self.out['delta']),self.out['delta_SU3_C_parameter'])
        self.assertAlmostEqual(sum(float(r['A5']) for r in self.table if r['entry']=='shell'),x.mean())
        self.assertAlmostEqual(np.cov(B,x[:48])[0,1]/len(x),self.out['base_v7_cov_delta'])
        self.assertLess(abs(self.out['batches'][0]['phase']-1/144),4*self.out['batches'][0]['phase_se'])
        self.assertGreater(max(abs(d['max_change']) for d in self.data),1000)
    def test_combination(self):
        a,v=self.out['base_v6'];b,u=self.out['base_v7']
        d,w=self.out['delta'];c=self.out['base_v7_cov_delta']
        val,err=self.out['equal_plus_delta']
        self.assertAlmostEqual((a+b)/2+d,val)
        self.assertAlmostEqual((v*v+u*u)/4+w*w+c,err**2)
        self.assertTrue(self.out['technical_cut_only'])
    def test_windows(self):
        obj=json.loads((ROOT/'results/v7a_windows.json').read_text())
        self.assertEqual(obj['n'],208)
        self.assertLess(obj['I0_mean_absolute_replay_gap'],1.e-5)
        cov=np.asarray(obj['cov_delta'])
        np.testing.assert_allclose(cov,cov.T)
        self.assertGreater(np.linalg.eigvalsh(cov).min(),0.)
        with (ROOT/'results/v7a_windows.csv').open() as f:tab=list(csv.DictReader(f))
        np.testing.assert_allclose([float(r['delta_A5']) for r in tab],obj['delta'])
        np.testing.assert_allclose([float(r['delta_A5_se']) for r in tab],np.sqrt(np.diag(cov)))
        np.testing.assert_allclose([float(r['A5_se']) for r in tab],np.sqrt(np.diag(obj['cov_A5_B5'])[:10]))
        np.testing.assert_allclose([float(tab[0]['A5']),float(tab[0]['A5_se'])],self.out['v6_plus_delta'])
        p=json.loads((ROOT/'results/v7a_window_probe.json').read_text())
        self.assertLess(max(p['three_body_ratio_error']),1.e-10)
        for x in p['rays'].values():self.assertLess(x[-1][2],5.e-8)
    def test_disk_and_balance(self):
        d=json.loads((ROOT/'results/v7a_disk.json').read_text())
        self.assertLess(d['disk_max_error'],1.e-13)
        self.assertLess(max(abs(r[-1]) for r in d['energy']),1.e-14)
        main=json.loads((ROOT/'results/v7a_windows.json').read_text())
        b=json.loads((ROOT/'results/v7a_balance.json').read_text())
        np.testing.assert_allclose(np.asarray(main['delta'])+b['paired_difference']['mean'],b['common']['mean'])
        self.assertAlmostEqual(sum(b['I0_by_shell']['mean']),b['common']['mean'][0])
        self.assertEqual(b['weights'],[48,64,96])
        self.assertEqual(b['N'],208)
    def test_full_replay(self):
        d=json.loads((ROOT/'results/v7a_precision.json').read_text())
        self.assertEqual(sum(s['active'] for s in d['seeds']),54576)
        r=np.asarray([s['abs_shell_diff'] for s in d['seeds']])
        np.testing.assert_allclose(r.max(0),d['max_shell_difference'])
        self.assertLess(r[:,0].max(),.00052)
        self.assertLess(r[:,4:7].max(),.00157)
        self.assertLess(r.max(),.31)
if __name__=='__main__':unittest.main()
