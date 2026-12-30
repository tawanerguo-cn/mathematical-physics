"""General rational-z Hermite reduction of the outer GPL integral to simple poles.
All polynomial calculations are exact. The differential equation for each F_i
has only lower-weight entries. Descending reduction therefore terminates.
"""
from si3gpl import state,table,ROOT
from flint import fmpq_poly as P,fmpq as Q
from fractions import Fraction
from functools import lru_cache
import sys,json,time
one=P([1]);p=P([0,1]);zero=P([])
def rat(s):
    f=Fraction(s)
    return Q(f.numerator,f.denominator)
def unit(a):
    assert a.degree()==0
    return a[0]
def exact(a,b):
    q,r=divmod(a,b)
    assert r==zero
    return q
def inv(a,b):
    g,u,v=a.xgcd(b)
    return (u/unit(g))%b
def add(f,g):
    a,b=f;c,d=g
    if a==zero:return g
    if c==zero:return f
    h=b.gcd(d);b0=exact(b,h);d0=exact(d,h)
    t=a*d0+c*b0
    if t==zero:return (zero,one)
    v=h.gcd(t)
    return exact(t,v),b0*exact(d,v)
def normalize(a,b):
    k=b[b.degree()]
    return (a/k,b/k)
def reduce(z):
    assert z>0 and z<1
    S,T,C=state()
    factors=[p,p-1,z*p-1,z*p*p-2*z*p+1,z*p*p-2*p+1,z*p*p-(z+1)*p+z,z*z*p*p-(z+1)*p+1]
    invdf=[inv(f.derivative(),f) for f in factors]
    for i,f in enumerate(factors):
        for g in factors[:i]:assert f.gcd(g).degree()==0
    @lru_cache(None)
    def zp(i):return z**i
    def poly(g):
        d=[Q(0)]*(1+max(i for a,b,i,j in g))
        for a,b,i,j in g:d[i]+=zp(j)*a/b
        return P(d)
    R=[(zero,one)]*len(S)
    for (i,*D),(w,s,(g,l)) in zip(C,table()):
        R[i]=normalize(poly(g),poly(l))
    B=[];A=[]
    def pack(h):return [str(t) for t in h.coeffs()]
    for i in range(len(S)-1,-1,-1):
        a,b=R[i]
        if a==zero:continue
        top,r=divmod(a,b)
        v=(top.integral(),one)
        left=b;simple=(zero,one)
        for j,f in enumerate(factors):
            m=0
            while left.degree()>=f.degree():
                d,e=divmod(left,f)
                if e!=zero:break
                m+=1;left=d
            if m==0:continue
            h=f**m
            num=(r*inv(exact(b,h),h))%h
            while m>1:
                t=(-(num*invdf[j])/(m-1))%f
                num=exact(num+(m-1)*t*f.derivative(),f)-t.derivative()
                m-=1
                if t!=zero:v=add(v,(t,f**m))
            assert num.degree()<f.degree()
            if num!=zero:
                A.append((i,j,pack(num)))
                simple=add(simple,(num,f))
        assert left.degree()==0
        g,h=normalize(*v)
        # Exact reconstruction of the entire row before moving down the triangular matrix.
        l,u=simple
        assert (a*u-l*b)*h**2==b*u*(g.derivative()*h-h.derivative()*g)
        if g==zero:continue
        B.append((i,pack(g),pack(h)))
        for j,k,c,d in T[i]:
            f=factors[k]
            R[j]=add(R[j],(-g*f.derivative()*Q(c,d),h*f))
    return dict(z=str(z),boundary=B,simple=A,states=len(S),identity_checked=True)
if __name__=='__main__':
    t=time.time()
    for u in sys.argv[1:] or ['1/2']:
        h=reduce(rat(u))
        print(u,len(h['boundary']),len(h['simple']),time.time()-t,flush=True)
        (ROOT/('results/si3hermite_'+u.replace('/','_')+'.json')).write_text(json.dumps(h,separators=(',',':'))+'\n')
