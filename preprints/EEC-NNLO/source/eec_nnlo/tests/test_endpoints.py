"""Ten algebraic/numerical checks of LP construction and its limits; no MC fit."""
from pathlib import Path
import json, sys, unittest
from sympy import Rational as R, Symbol, diff, digamma, EulerGamma, expand, zeta, pi, N
from mpmath import mp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import endpoints as ep
from endpoints import CF,CA,F,S

class TestEndpoint(unittest.TestCase):
    def test_timelike_moments_direct(self):
        # Mellin integrals of LO timelike kernels with d/dN inserts log(x).
        t=Symbol('t')
        plus=lambda a: -digamma(t+a)-EulerGamma
        P={'qq':2*CF*(plus(0)+plus(2))+3*CF,
           'gq':2*CF*(2/(t-1)-2/t+1/(t+1)),
           'qg':4*F*(1/t-2/(t+1)+2/(t+2)),
           'gg':4*CA*(plus(1)+1/(t-1)-1/t+1/(t+1)-1/(t+2))+(11*CA-4*F)/3}
        data=json.loads((ep.DATA/'endpoints_dmz.json').read_text())
        for name,p in P.items():
            for k in range(3):
                gamma=-diff(p,t,k).subs(t,3)
                self.assertEqual(expand(gamma-ep._read(data['d'*k+'gT'+name+'0'])),0)
        for i in 'qg':
            self.assertEqual(expand((P['q'+i]+P['g'+i]).subs(t,2)),0)

    def test_emv_tables(self):
        ref=json.loads((ep.DATA/'endpoints_emv.json').read_text())
        count=0
        for key,rows in ref.items():
            for n,row in enumerate(rows):
                if (key,n)==('v0',3): continue
                actual=getattr(ep,key)(n)
                if not isinstance(actual,list):
                    actual,row=[actual],[row]
                self.assertEqual(len(row),len(actual))
                for v,e in zip(actual,row):
                    self.assertEqual(expand(v-ep._read(e)),0)
                    count+=1
        self.assertEqual(count,29)

    def test_dmz_28_printed(self):
        z2,z3,z4,z5=[zeta(k) for k in range(2,6)]
        su3=ep.color_subs(3,5,0)
        obs=[expand(8*v.subs(su3)) for v in ep.small(3)]
        self.assertEqual(expand(obs[0]-(352*z5/27+160*z2*z3/9-8930*z4/81-633376*z3/405
                                          -18994669*z2/36450+R(745211486777,131220000))),0)
        self.assertEqual(expand(obs[1]-(3704*z3/81-343252*z2/1215-R(686702711,1093500))),0)
        self.assertEqual(obs[2],R(20317,450))

    def test_back_kernel(self):
        with mp.workdps(48):
            fun=lambda x:mp.exp(2*mp.euler*x)*mp.gamma(1+x)/mp.gamma(1-x)
            prs=[1,0,0,-4*mp.zeta(3),0,-48*mp.zeta(5),160*mp.zeta(3)**2]
            for j,num in enumerate(prs): self.assertLess(abs(mp.diff(fun,0,j)-num),mp.mpf('1e-40'))

    def test_top_flavor(self):
        self.assertEqual([x.coeff(CF*F**2) for x in ep.small()],
            [R(88031,9000)+pi**2/10,-R(8867,2700),R(23,90)])
        self.assertEqual([x.coeff(CF*F**2) for x in ep.back()],
            [-R(49,27)+28*pi**2/27+8*zeta(3)/9,R(62,81)-4*pi**2/9,R(22,27),-R(4,9),0,0])

    def test_singlet(self):
        self.assertFalse(any(x.has(S) for x in ep.small()+ep.back()))
        self.assertEqual(ep.color_subs(3,5,R(1,11))[S],R(40,99))
        self.assertEqual(ep.color_subs(2,5,R(1,11))[S],0)
        self.assertEqual(expand(ep.total(3).coeff(S)-R(11,24)+zeta(3)),0)

    def test_total_normalization(self):
        ans=ep.coefficients(3, normalized_total=True)
        self.assertEqual(ans['total'],0)
        r1,r2=ep.total(1),ep.total(2)
        for key in ['small','back']:
            get=getattr(ep,key)
            for i,val in enumerate(ans[key]):
                b=get(2)[i] if i<len(get(2)) else 0
                a=get(1)[i] if i<len(get(1)) else 0
                self.assertEqual(expand(val-get(3)[i]+r1*b-(r1**2-r2)*a),0)
        num=[float(N(v.subs(ep.color_subs(3,5,0)))/8) for v in ans['small']]
        # AF Eq. (70) printed precision only, the small-z tower there was an input.
        for a,b in zip(num,[39.568,-15.494,0.70545]): self.assertLess(abs(a-b),.00051)

    def test_scale(self):
        L=Symbol('LR')
        b0=(11*CA-4*F)/3
        b1=34*CA**2/3-20*CA*F/3-4*CF*F
        for norm in [True,False]:
            arr=[ep.coefficients(i,scale_log=L, normalized_total=norm) for i in (1,2,3)]
            for key in ['v1','small','back','m2','total']:
                for k in range({'small':3,'back':6}.get(key,1)):
                    def pick(s):
                        if type(s)==list: return s[k] if len(s)>k else 0
                        return s
                    a,b,c=[pick(d[key]) for d in arr]
                    self.assertEqual(expand(diff(b,L)-b0*a/2),0)
                    self.assertEqual(expand(diff(c,L)-b0*b-b1*a/4),0)

    def test_precision(self):
        for side in ['small','back']:
            x=ep.lp('1e-51',side,dps=30)
            y=ep.lp('1e-51',side,dps=70)
            self.assertLess(abs(x/y-1),1e-28)

    def test_unknown_forward_contact(self):
        with self.assertRaises(NotImplementedError): ep.v0(3)
        self.assertIsNone(ep.coefficients()['v0'])
        with self.assertRaises(ValueError): ep.lp(0,'small')
        with self.assertRaises(NotImplementedError): ep.small(4)

if __name__=='__main__': unittest.main()
