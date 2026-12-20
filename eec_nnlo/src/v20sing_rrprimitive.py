"""Joint exact radial-angular primitive, expressed by complete Abelian
integrals on separate curves of genus at most one. Fast 1D local series."""
from v20sing_rrresidue import *
from flint import arb

def exact(n,d):
    p,q=divmod(n,d)
    assert not q
    return p
def to_ap(p):
    return AP([acb(x)for x in p.coeffs()])
def factors(F):
    fs=set()
    for p in F:
        if p.degree()>0:
            _,fac=p.factor()
            fs.update(tuple(g.coeffs()) for g,n in fac)
    return [Poly(list(a))for a in fs]
class Primitive:
    def __init__(self,data):
        rows=[compact(v)for v in data]
        D=P1
        for a,b,p in rows:D*=exact(b,D.gcd(b))
        self.D=to_ap(D)
        self.N=[(to_ap(a*exact(D,b)),to_ap(f))for a,b,f in rows]
        self.poles=[]
        self.cuts=[acb(0),acb(1)]
        for p in factors([b for a,b,f in rows]+[f for a,b,f in rows]):
            for r,n in p.complex_roots():
                self.poles.append(r)
                if r.imag.contains(0) and 0<r.real<1:
                    if not any((r-h).contains(0)for h in self.cuts):self.cuts.append(r)
        self.cuts.sort(key=lambda a:float(a.real))
        self.bad=0.;self.steps=0
    def radius(self,x):
        return min([1.]+[float(abs(x-y))for y in self.poles if not (x-y).contains(0)])
    def local(self,a,d):
        self.steps+=1
        X=AP([a,d])
        denom=self.D(X).coeffs()
        shift=0
        while denom[shift].contains(0):shift+=1
        s=Jet([])
        for n,p in self.N:
            s+=Jet(n(X).coeffs())*Jet(p(X).coeffs()).sqrt()
        v=s/Jet(denom[shift:])
        if shift:self.bad=max(self.bad,max(float(abs(v[j]).upper())for j in range(shift)))
        return d*sum((v[j]/(j+1-shift)for j in range(shift,ctx.cap)),acb(0))
    def value(self,n=72,ratio=.44):
        self.steps=0;self.bad=0.
        ctx.cap=n
        ans=acb(0)
        for start,end in zip(self.cuts,self.cuts[1:]):
            a,b=start,end
            for k in range(5000):
                left=self.radius(a)*ratio;right=self.radius(b)*ratio
                if float((b-a).real)<=max(left,right):
                    if left>=right:ans+=self.local(a,b-a)
                    else:ans-=self.local(b,a-b)
                    break
                if left>=right:
                    ans+=self.local(a,acb(left));a+=acb(left)
                else:
                    ans-=self.local(b,-acb(right));b-=acb(right)
            else:raise ArithmeticError('unresolved radial cluster')
        assert ans.is_finite()
        return ans
def project(z,bx,kx,ky,L,tan,n=72,dps=102,ratio=.43,stats=False):
    """Eliminate both r and the full unobserved azimuth for a fixed
    shape. Includes channel multiplicities, /128, e and P, as in radial().
    The remaining integration measure is dP de dOmegaK/(4pi) dcos(theta)/2.
    Input coordinates are rationals (decimal strings or fraction strings)."""
    ctx.dps=dps
    q=tuple(Q(str(v))if '/' in str(v)or str(v).isdigit()else rational_arg(v)for v in (z,bx,kx,ky,L,tan))
    data=shape(*q)
    rows={}
    for ch in ('same','cross','qg'):
        N,D=combined(data,ch)
        vals,info=decompose(N,D)
        F=Primitive(vals)
        V=F.value(n,ratio)
        rows[ch]=dict(value=V,terms=info,steps=F.steps,negative=F.bad)if stats else V
    return rows
def rational_arg(v):
    from fractions import Fraction
    f=Fraction(str(v))
    return Q(f.numerator,f.denominator)
if __name__=='__main__':
    ctx.dps=102
    data=shape(*example()[:-1],Q(1,3))
    for ch in ('same','cross','qg'):
        st=time.perf_counter()
        n,d=combined(data,ch)
        vals,info=decompose(n,d)
        F=Primitive(vals)
        print(ch,'setup',time.perf_counter()-st,len(F.poles),len(F.cuts),flush=True)
        for deg in (44,72):
            ans=F.value(deg)
            print(deg,ans.real.str(30),F.steps,F.bad,time.perf_counter()-st,flush=True)
