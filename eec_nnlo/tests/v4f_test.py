"""Unrenormalized bubble cuts, traces, PP analytic boundary and numerical sums."""
import json,sys,unittest
from pathlib import Path
import mpmath as mp
import sympy as s
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from v4f_run import RES,evaluate,check,GRID
from v4f_hpl import pp_closed
from v4f_pp import pp
from v4f_verify import compare
from v4f_weight4 import smooth_coefficients,seed_terms,Z2,Z3,Z4

class BareBubble(unittest.TestCase):
    def test_d_dimensional_traces(self):
        self.assertEqual(compare(),7)

    def test_pp(self):
        with mp.workdps(30):
            x=pp_closed('0.37')
            y=pp('0.37')
            self.assertLess(max(abs(a-b) for a,b in zip(x,y)),mp.mpf('1e-26'))
            self.assertLess(abs(x[3]+2*x[0]/3),mp.mpf('1e-28'))
            self.assertRaises(ValueError,pp_closed,'1')

    def test_weight_four(self):
        p=seed_terms()
        self.assertEqual(p[3],292*Z2/3-3392*Z3+3360*Z4+s.Rational(20161,72))
        with mp.workdps(30):
            z='0.73'
            x=smooth_coefficients(z)
            y=pp_closed(z)
            b=mp.mpf(2)/3;c=mp.mpf(5)/3;k=mp.mpf(28)/9-7*mp.zeta(2)/2
            for i,v in enumerate((x[0],x[1]+c*x[0],x[2]+c*x[1]+k*x[0])):
                self.assertLess(abs(y[3+i]-b*v),mp.mpf('1e-26'))
            a=smooth_coefficients('0.5')
            self.assertLess(abs(a[3]-mp.mpf('43.69734649086375255846')),mp.mpf('1e-19'))
            check4=json.loads((RES/'v4f_weight4_check.json').read_text())['points']
            self.assertEqual(set(check4),set(GRID))
            self.assertLess(max(mp.mpf(t['relative_shift']) for t in check4.values()),mp.mpf('1e-14'))

    def test_ss(self):
        from v4f_ss import closed
        from v4f_ss_check import boundary,radial_quad
        self.assertEqual(len(boundary()),4)
        with mp.workdps(24):
            u=closed('0.37')
            self.assertLess(abs(u[1]-radial_quad('0.37')),mp.mpf('1e-20'))
            rows=json.loads((RES/'v4f_ss_check.json').read_text())['points']
            self.assertEqual(set(rows),set(GRID))
            self.assertLess(max(mp.mpf(x['radial_abs_dev']) for x in rows.values()),mp.mpf('1e-30'))

    def test_nine_points(self):
        with mp.workdps(36):
            grid=json.loads((RES/'v4f_bare.json').read_text())['runs'][-1]
            rows=[{z:{'sum':list(map(mp.mpf,vals['sum']))} for z,vals in grid[component].items()}
                  for component in ('direct','exchange')]
            residual=check(*rows)
            self.assertEqual(set(residual),set(GRID))
            self.assertLess(max(abs(p['Fff_after_ct']) for p in residual.values()),mp.mpf('1e-8'))
            self.assertLess(max(abs(p['Xf_after_ct']) for p in residual.values()),mp.mpf('1e-6'))
            points=json.loads((RES/'v4f_checks.json').read_text())['azimuth_z_t_r_lambda']
            self.assertLess(max(mp.mpf(pt['max_scaled_abs_dev']) for pt in points.values()),mp.mpf('1e-15'))

    def test_quadrature(self):
        with mp.workdps(30):
            z='0.5'
            d=evaluate('direct',[z],18)[z]
            x=evaluate('exchange',[z],18)[z]
            self.assertLess(max(abs(a-b) for a,b in zip(d['PP'],pp_closed(z))),mp.mpf('1e-6'))
            self.assertLess(abs(d['sum'][-1]-mp.mpf('266.728145')),mp.mpf('0.002'))
            self.assertLess(abs(x['sum'][-1]-mp.mpf('7.558622')),mp.mpf('0.0002'))

if __name__=='__main__':unittest.main()
