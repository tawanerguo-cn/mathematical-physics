"""Contact reconstruction and numerical mixed-pair difference checks."""
from pathlib import Path
import json,sys,unittest
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'src'),str(ROOT/'build/lib')]
import sympy as s
from mpmath import mp
from longps_delta import small_contact,back_contact,open_integral,z,symbols
from longps import longitudinal
from ps_hpl import components as transverse
delta=json.loads((ROOT/'results/longps_delta.json').read_text())
report={}
f=s.Poly(sum(s.sympify(c,locals={'z':z})*s.prod(a**k for a,k in zip(symbols,e)) for e,c in delta['terms']),*symbols)
values=[s.log(z),s.log(1-z),s.zeta(2),s.zeta(3),s.polylog(2,z),s.polylog(3,z),s.polylog(3,1-z)]
fun=s.lambdify(z,f.as_expr().subs(dict(zip(symbols,values))),'mpmath')

class Difference(unittest.TestCase):
    def test_symbolic(self):
        F,a=small_contact()
        _,b=back_contact()
        self.assertEqual(a,s.Rational(39,64))
        self.assertEqual(b,s.Rational(3,2))
        self.assertEqual(open_integral(f,0)+a+b,0)
        self.assertEqual(open_integral(f,1)+b,0)

    def test_delta(self):
        with mp.workdps(70):
            rows=[]
            for x in (ROOT/'data/nine_z.txt').read_text().split():
                A,B,_=transverse(x,digits=29)
                L=longitudinal(x,digits=35)
                lhs=L-3*B/2-5*A/3
                rhs=fun(mp.mpf(x))
                self.assertLess(abs(lhs-rhs),mp.mpf('1e-32'))
                rows.append(dict(z=x,difference=mp.nstr(lhs,35),absolute_error=mp.nstr(abs(lhs-rhs),7)))
            report['angles']=rows

    def test_moments(self):
        rows=[]
        with mp.workdps(182):
            for n,p in [(22,4),(44,6),(53,8)]:
                t,w=mp.gauss_quadrature(n,'legendre')
                vals=[mp.zero]*6
                for x,a in zip(t,w):
                    v=(1+x)/2
                    u=v**p/2
                    for y in (u,1-u):
                        q=a*p*u/(2*v)*fun(y)
                        for k in range(6):vals[k]+=q*y**k
                errors=[]
                for k,obs in enumerate(vals):
                    ref=mp.mpf(str(s.sympify(delta['open_z_powers'][k]).evalf(61)))
                    errors.append(abs(obs-ref))
                rows.append(dict(n=n,p=p,values=[mp.nstr(v,32) for v in vals],absolute_errors=[mp.nstr(v,8) for v in errors]))
            self.assertLess(max(errors),mp.mpf('2e-18'))
        report['moments']=rows

    @classmethod
    def tearDownClass(cls):
        (ROOT/'results/longps_delta_checks.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__':unittest.main()
