"""Good reduction and geometric simplicity certificate for the conditional sextic."""
from v7curve import sample,system,root,json
import sympy as s
from itertools import product
def count(f,p,n):
    d=next(t for t in range(2,p) if pow(t,(p-1)//2,p)==p-1)
    def mul(a,b):return ((a[0]*b[0]+d*a[1]*b[1])%p,(a[0]*b[1]+a[1]*b[0])%p)
    pts=list(product(range(p),range(p if n==2 else 1)))
    sq={mul(t,t) for t in pts}
    def points(h):return 1 if h==(0,0) else 2*int(h in sq)
    ans=points((f[0],0))
    for x in pts:
        y=(0,0)
        for a in f:
            b,c=mul(x,y);y=((a+b)%p,c)
        ans+=points(y)
    return ans
def cert():
    t,A,B,C=system(sample(5))
    f=A*B*C
    x,u=s.symbols('X u')
    order=[k for k in range(1,289) if s.totient(k)<=12]
    for p in s.primerange(5,140):
        if int(f.denom())%p==0:continue
        h=[(int(a.p)*pow(int(a.q),-1,p))%p for a in f.coeffs()[::-1]]
        if not h[0] or int(f.discriminant().p)%p==0:continue
        n,m=(count(h,p,i) for i in (1,2))
        a=p+1-n;b=(a*a-(p*p+1-m))//2
        F=x**4-a*x**3+b*x**2-p*a*x+p*p
        if not s.Poly(F,x).is_irreducible:continue
        res=s.Poly(s.resultant(F,F.subs(x,u*x),x),u)
        frac=res.exquo(s.Poly((u-1)**4,u))
        if any(frac.gcd(s.Poly(s.cyclotomic_poly(k,u),u)).degree() for k in order):continue
        psi=p*(u**4+1)-(b-2*p)*(u**3+u)+(a*a-2*b-2*p)*u**2
        assert all(s.gcd(psi,s.cyclotomic_poly(k,u))==1 for k in (1,2,3,4,5,6,8,10,12))
        return dict(prime=int(p),p_times_Stoll=str(psi),coefficients_descending=h,N1=n,N2=m,F=str(F),ratio_polynomial=str(frac.as_expr()),tested=order)
    raise ArithmeticError('inconclusive')
if __name__=='__main__':
    o=cert();print(o);(root/'results/v7jac.json').write_text(json.dumps(o,indent=1)+'\n')
