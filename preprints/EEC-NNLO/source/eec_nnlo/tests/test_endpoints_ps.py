"""Independent quadrature in lambda and symbolic check of the PS IBP reduction."""
from pathlib import Path
import sys, unittest, json
from mpmath import mp
import sympy as sy
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from endpoints_ps import integrated, rational, finite

def direct(t,z,r,degree):
    """Unreduced azimuthal average of bubbles.cpp in multiprecision."""
    A,L=1-t,1-z*t
    U,V,y=A*z*t/L,(1-z)*t/L,A*r/L
    W=V+y
    g=mp.mpf(3)/2*(r*r+(1-r)**2)*(U/A+A/U+2*V/(A*U))
    if degree==-1: return g
    def integrand(lam):
        if lam<mp.mpf('1e-52'): return mp.mpf(0)
        u=A*r*lam
        P,Q=2*r*U+u,r*(2-lam)
        Y=A*(Q-1)
        m=U*(1-lam)+lam*W
        f2=4*U*V*(1-r)*lam*(1-lam)
        D=mp.sqrt(m*m-f2)
        d=r*lam*(A+U-(2-lam)*(W-U))
        diff=((d*d+Q*Q*f2)*m+2*d*Q*f2)/D**3-Q*Q*f2/((m+D)*D)
        X2J=P*P/D-2*P+m
        G=mp.mpf(3)/4*(A/D+m/A-u*(1/A**2+m/D**3)
             +(2*(2+u)*((1-A+u)/D-1)+X2J+Y*Y/D)/A-diff/u)
        return (G-g)*mp.log(lam)**degree/lam
    return mp.quad(integrand,[0,U/(U+W),1])

class TestPS(unittest.TestCase):
    def test_exact(self):
        U,W,r,A,lam,n,K=sy.symbols("U W r A lam n K")
        W=K-U
        h=K**2-4*U*r
        p=U**2
        q=2*U*(2*r-K)
        m=U+lam*(W-U)
        u=A*r*lam
        P=2*r*U+u
        Q=r*(2-lam)
        Y=A*(Q-1)
        d=r*lam*(A+U-(2-lam)*(W-U))
        self.assertEqual(sy.expand(d+Q*m-P),0)
        f2=4*U*(W-r)*lam*(1-lam)
        self.assertEqual(sy.expand(m**2-f2-p-q*lam-h*lam**2),0)
        R=sy.expand((2*m-2*P-2*(2+u))/A-u/A**2-Q**2/u)
        T=sy.expand(A+(2*(2+u)*(1-A+u)+P**2+Y**2)/A+2*Q*P/u)
        H=sy.expand(-m*(u+P**2/u))
        a=4*h/(4*p*h-q*q)
        b=2*q/(4*p*h-q*q)
        k0,k1=sy.symbols('k0 k1')
        k={0:k0,1:k1}
        k[2]=(W-(n+sy.S.Half)*q*k1-n*p*k0)/((n+1)*h)
        k[-1]=(W-n*h*k1-(n-sy.S.Half)*q*k0)/((n-1)*p)
        k[-2]=(W-(n-1)*h*k0-(n-sy.Rational(3,2))*q*k[-1])/((n-2)*p)
        integr=sum(R.coeff(lam,i)/(n+i)+T.coeff(lam,i)*k[i]+
                  H.coeff(lam,i)*((a+b)/W-(n+i-1)*(a*k[i]+b*k[i-1])) for i in range(-1,3))
        C,B,D=rational(A,U,r,K,h)
        for mon,mults in ((k0,C),(k1,B),(1,D)):
            x=sy.diff(integr,mon) if mon!=1 else integr.subs({k0:0,k1:0})
            if mon==1:x=sy.cancel(n*x)
            for j,t in enumerate(mults):
                val=sy.diff(x,n,j).subs(n,0)/sy.factorial(j)
                self.assertEqual(sy.cancel(val-t),0)
        g=2*(r*r+(1-r)**2)*(U/A+A/U+2*(1-A-U)/(A*U))
        Kr=1-A+r*(A+U)
        self.assertEqual(sy.cancel((C[0]/U+D[0]-g).subs(K,Kr)),0)

    def test_numerical(self):
        rows=[]
        with mp.workdps(85):
            for args in [('0.36','0.51','0.29'),('0.17','0.04','0.94'),
                         ('0.83','0.98','0.11'),('0.91','0.72','0.00025')]:
                t,z,r=map(mp.mpf,args)
                ref=[direct(t,z,r,j) for j in range(-1,2)]
                with mp.workdps(55):
                    obs=integrated(t,z,r)
                    bf,cff=finite(t,z,r)
                errs=[abs(a-b)/max(abs(b),1) for a,b in zip(obs,ref)]
                self.assertLess(max(errs),mp.mpf('1e-35'))
                nums=lambda xs:[mp.nstr(x,42) for x in xs]
                rows.append(dict(t=args[0],z=args[1],r=args[2],analytic=nums(obs),
                    quadrature=nums(ref),error_over_max_1_abs_ref=nums(errs),
                    finite_density_Bf_Cff=nums([bf,cff])))
        report=dict(description="PS integral before multiplication by ((1-t)*r)^nu. [residue, finite, O(nu)]. Last field includes dt dr Jacobian. No color factors.",
                    dps_quadrature=85,lambda_cutoff="1e-52",dps_formula=55,rows=rows)
        (ROOT/'results/endpoints_ps_checks.json').write_text(json.dumps(report,indent=2)+'\n')
if __name__=='__main__': unittest.main()
