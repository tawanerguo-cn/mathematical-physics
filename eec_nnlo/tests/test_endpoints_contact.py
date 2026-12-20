"""Re-test stored high-precision identities and a fresh phase-space integration."""
from pathlib import Path
import unittest,tempfile,csv,json,sys
from mpmath import mp

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import endpoints_contact as ct

def read_table(name):
    with (ROOT/'results'/name).open() as f:
        return {row['z']:row for row in csv.DictReader(f)}

class ContactCheck(unittest.TestCase):
    def test_local_quadrature(self):
        with tempfile.TemporaryDirectory() as folder,mp.workdps(65):
            exe=str(Path(folder)/'ps')
            ct.cpp(exe)
            vals=[mp.mpf('.01'),mp.mpf('.5'),mp.mpf('.99')]
            obs=ct.mixed(exe,vals,36,6)
            ref=read_table('nf2.csv')
            for z,triple in zip(vals,obs):
                for key,a in zip(['A_ps','B_ps','C_ps'],triple):
                    b=mp.mpf(ref[str(z)][key])
                    self.assertLess(abs(a/b-1),mp.mpf('1e-12'))

    def test_saved_reference(self):
        with mp.workdps(60):
            ps=read_table('endpoints_ps.csv')
            ref=read_table('nf2.csv')
            data={'source':'endpoints_ps.csv independent 2D phase-space quadrature minus nf2.csv GPL evaluations. Absolute errors use rounded exported values.',
                  'PS':{},'contact':{}}
            for z in (ROOT/'data/nine_z.txt').read_text().split():
                data['PS'][z]={}
                for key in ('A_ps','B_ps','C_ps'):
                    a,b=mp.mpf(ps[z][key]),mp.mpf(ref[z][key])
                    data['PS'][z][key]={'absolute':mp.nstr(abs(a-b),15),'relative':mp.nstr(abs(a/b-1),15)}
                    self.assertLess(abs(a/b-1),mp.mpf('1e-21'))
            contacts=json.loads((ROOT/'results/endpoints_contact.json').read_text())['grids']
            exact=json.loads((ROOT/'results/moments_v0.json').read_text())['leading_nf']
            for i in (1,2,3):
                obs=contacts[-1]['coefficients'][str(i)]
                prev=contacts[-2]['coefficients'][str(i)]
                m=mp.mpf(exact[i-1]['delta_decimal'])
                r=mp.mpf(obs['v0'])
                err=r-m
                sig=mp.mpf(obs['v1_delta'])
                cp=mp.mpf(obs['C_parameter_delta'])
                shift=r-mp.mpf(prev['v0'])
                self.assertLess(max(abs(err),abs(sig),abs(cp),abs(shift)),mp.mpf('5e-13'))
                data['contact'][i]=dict(v0_minus_moments=mp.nstr(err,13),v0_grid_change=mp.nstr(shift,12),
                    v1_minus_EMV=mp.nstr(sig,13),C_parameter_difference=mp.nstr(cp,13))
            (ROOT/'results/endpoints_crosscheck.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__': unittest.main()
