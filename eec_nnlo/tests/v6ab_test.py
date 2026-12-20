"""Archive replay, covariance, pole, normalization and precision regression."""
import csv,gzip,json,sys,unittest
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
R=ROOT/'results'
D=ROOT/'data'
sys.path.insert(0,str(ROOT/'src'))
def read(name):return json.loads((R/f'v6ab{name}.json').read_text())
def arc(s=''):return json.loads(gzip.decompress((D/f'v6ab{s}.json.gz').read_bytes()))
def rows(s=''):
    with (R/f'v6ab{s}.csv').open() as f:return list(csv.DictReader(f))
def means(d,k,i):
    return np.array([r['mean'][i][:20] for r in d[k]])
def estimate(groups):
    y=np.zeros(20);v=np.zeros((20,20))
    for g,weight in zip(groups,[1,.5,.5]):
        y+=weight*np.mean(g,axis=0)
        v+=weight**2*np.cov(g.T)/len(g)
    return y,v
class TestAB(unittest.TestCase):
    def test_tables(self):
        d=arc();s=arc('_shell')
        self.assertEqual([len(d[k]) for k in ['RV','RR','fold','paired']],[16,24,48,24])
        for k in ('RV','paired','fold'):
            phase=np.array([r['phase'] for r in d[k]])
            self.assertLess(abs(phase.mean()-(1/12 if k=='RV' else 1/144)),4*phase.std(ddof=1)/len(phase)**.5)
            self.assertEqual([r['seed'] for r in d[k]],[r['seed'] for r in s[k]])
        self.assertTrue(np.array_equal(means(d,'RR',0)[:,10:],means(d,'paired',0)[:,10:]))
        self.assertEqual(len(rows()),40)
        self.assertEqual(len(rows('_shell')),10)
        for m in range(5):
            base=[means(d,k,min(m,3)) for k in ('RV','paired','fold')]
            block=rows()[10*m:10*m+10]
            if m==4:
                block=rows('_shell')
                low=[means(s,k,0) for k in ('RV','paired','fold')]
                base=[means(d,k,0)+x for k,x in zip(('RV','paired','fold'),low)]
                dy,dv=estimate(low)
            y,v=estimate(base)
            for j,t in enumerate(block):
                for key,k in [('A',j),('B',j+10)]:
                    self.assertAlmostEqual(float(t[key]),float(t[key+'3'])+y[k],places=8)
                    self.assertAlmostEqual(float(t[key+'_se']),np.sqrt(v[k,k]),places=8)
                    if m==4:
                        self.assertAlmostEqual(float(t['delta_'+key]),dy[k],places=8)
                        self.assertAlmostEqual(float(t['delta_'+key+'_se']),np.sqrt(dv[k,k]),places=8)
                self.assertAlmostEqual(float(t['cov_AB']),v[j,j+10],places=7)
    def test_residues(self):
        p=read('_proof')
        self.assertEqual(set(p),{'S5','C15','C25','C35','C45'})
        for row in p.values():
            self.assertEqual(row['symmetric']['residual_terms'],0)
            self.assertGreater(row['twice_literal_shift']['residual_terms'],0)
            self.assertNotEqual(row['witness'],'0')
    def test_precision(self):
        p=read('_probe')
        self.assertLess(max(p['cdr_scaled_errors']),1e-13)
        for kind,count in [('rays',25),('quad',10)]:
            self.assertEqual(len(p[kind]),count)
        self.assertLess(max(abs(x) for t in p['quad'].values() for x in t[-1]),.002)
        self.assertLess(max(abs(x) for k,t in p['rays'].items() if k.startswith('5') for x in t[-1]),.006)
        self.assertLess(max(p['replay']['peak_corrected']),3e-6)
        for suffix in ('','_shell'):
            q=read(suffix+'_audit')
            flagged={r['seed'] for block in arc(suffix).values() for r in block if r['flags']}
            self.assertEqual(flagged,{r['seed'] for r in q})
            self.assertLess(max(max(r['abs_change_per_replica']) for r in q),1e-7)
        self.assertLess(max(max(t['sum_abs']) for t in read('_shell_quad')),.2)
        for x in p['image'].values():
            self.assertLess(abs(x['folded'][0]),.04*abs(x['original'][0]))
            self.assertLess(max(y[1] for y in x['round_trip']),1e-12)
    def test_vv(self):
        y=np.array(read('_vv')[-1]['h1'])[:,3]
        old=json.loads((R/'v5probe3.json').read_text())['h1']
        self.assertLess(max(abs(y/old-1)),6e-7)
if __name__=='__main__':unittest.main()
