"""Exact log^2 z and log z coefficients of the gluon-pair vector singlet cut at O(z^0)."""
from si3check import *
from si3scalar import lv,ls,lt,lu,Be,Bt,Bu,I
import sympy as sp
from functools import lru_cache
from math import factorial
X,Y,A,n=sp.symbols('x y R n')
Z2=sp.pi**2/6
Z3=sp.zeta(3)
H=sp.harmonic
def polynomial(h,k):
    return Q(R.from_dict({m[:2]+(0,)+m[3:]:c for m,c in h.terms() if m[2]==k}))
def series(f,klo,khi):
    c=min(m[2] for m,d in f.q.terms())
    assert not f.p or min(m[2] for m,d in f.p.terms())>=klo+c
    b=[polynomial(f.q,c+j) for j in range(khi-klo+1)]
    r={}
    for k in range(klo,khi+1):
        r[k]=(polynomial(f.p,c+k)-sum(b[j]*r[k-j] for j in range(1,k-klo+1)))/b[0]
    return r
def no_negative(M):
    w=1-x-y
    # Series of log v and derivative of B_e through O(z).
    l=[lv,x*y/w,-(x*y/w)**2/2]
    a=[Q(0)]
    for i in range(2):
        v0=Q(0)
        for c,b in ((x,lt),(y,lu),(x*y,lt+lu)):
            v0+=(1 if c==x*y else -1)*sum((l[j]-(b if j==0 else 0))*(x*y/c)**(i-j)/c for j in range(i+1))
        a.append(x*y*v0/(i+1))
    d=[Q(0)]+[(1-x**i-y**i)/i for i in range(1,4)]
    out=[Q(0) for i in range(2)]
    for i,V in [(0,[1]),(1,l),(3,[lt]),(4,[lu]),(5,a)]:
        for j,D in [(0,[1]),(1,d)]:
            low=-(2+(i==5)+j)
            for e,f in series(M[i][j],low,-1).items():
                for b,g in enumerate(V):
                    for h,k in enumerate(D):
                        m=e+b+h
                        if m>=0 or k==0 or g==0:continue
                        assert m>=-2
                        out[m+2]+=f*g*k
    assert out[0]==0 and out[1]==0
    return [0,0]
def logs(M):
    r=x+y
    # lv,ls,lt,lu,Be,Bt,Bu,I encode log(1-R),log y,log t,log u,log x,T,U,Li2(R);
    # I**2 is a separate placeholder for log R.
    def bil(V,D):
        return x*x*y*y/2*sum(V[i]*series(M[i][j],0,0)[0]*D[j]
            for i in (0,1,2,3,4,6,7,8) for j in (0,2,3,4) if not (j==0 and i<6))
    V1=[0,0,1,0,0,0,lt-lv/2,lu-lv/2,-lv/r]
    V0=[1,lv,0,lt,lu,0,Bt,Bu,-2*I/r]
    D1=[0,0,-Q(1)/2,-Q(1)/2,-Q(1)/r]
    D0=[1,0,Be-lt,ls-lu,2*I**2/r]
    H2=bil(V1,D1)
    H1=bil(V0,D1)+bil(V1,D0)+2*(Be+ls)*H2
    def cv(p):
        return sum(sp.Rational(str(a))*X**i*(A-X)**j for (i,j,*_),a in p.terms())
    def collect(h):
        d={};out={}
        for m,c in h.p.terms():d.setdefault(m[3:],{})[m[:3]+(0,)*8]=c
        for key,ex in d.items():
            f=Q(R.from_dict(ex),h.q)
            key=''.join(x*k for k,x in zip(key,('v','y','t','u','x','T','U','I')) if k).replace('II','r')
            p=sp.cancel(cv(f.p)/cv(f.q))
            if 't' in key or 'T' in key:
                p=p.subs(X,A-X)
                key=key.translate(str.maketrans('tuxyTU','utyxUT'))
            k=''.join(sorted(key))
            out[k]=sp.cancel(out.get(k,0)+p)
        return out
    return collect(H2),collect(H1)
def pf(f):
    """One-index partial fractions. All sums start at n=1."""
    terms=[]
    for t0 in sp.Add.make_args(sp.apart(f,n)):
        if t0==0: continue
        a,b=t0.as_numer_denom()
        b=sp.Poly(b,n)
        k=int(b.degree())
        j=b.nth(k-1)/b.LC()/k
        assert j.is_integer and j>=0 and sp.expand(b.as_expr()-b.LC()*(n+j)**k)==0
        terms.append((a/b.LC(),int(j),k))
    assert sum(c for c,j,k in terms if k==1)==0
    return terms
@lru_cache(None)
def rational(f):
    return sum(c*((sp.zeta(k) if k>1 else 0)-H(j,k)) for c,j,k in pf(f))
@lru_cache(None)
def harmonic(f):
    res=0
    for c,j,k in pf(f):
        assert 1<=k<=2
        res+=c*((2*Z3 if k==2 else 0)-sum(H(i)/i**k for i in range(1,j+1)))
        res-=c*sum(rational(1/((n+l)*(n+j)**k)) for l in range(1,j+1))
    return res
def shift(f,j):
    return harmonic(f)+sum(rational(f/(n+l)) for l in range(1,j+1))
@lru_cache(None)
def moment(key,a,b):
    # r^a p^b on [0,1]^2, with X=r*p.
    a,b=map(int,(a,b));assert a>=0 and b>=0
    A=a+1;B=b+1
    v=-H(A)/(A*B)
    rv=H(A)/(A*A*B)-(Z2-H(A,2))/(A*B)
    f=1/(n*(n+A)*(n+B))
    if key=='v':return v
    if key=='rv':return rv
    if key=='vx':return rv-v/B
    if key=='vy':return rv-H(B)*v
    if key=='I':return (Z2-H(A)/A)/(A*B)
    if key=='u':return -rational(f)
    if key=='uv':return shift(f,A)
    if key=='ux':return rational(f/(n+A))+rational(f/(n+B))
    if key=='uy':return rational(f/(n+A))+shift(f,B)
    if key=='ru':return rational(f/(n+A))
    if key=='uu':return 2*(harmonic(f)-rational(f/n))
    if key=='U':
        val=sum(rational(1/((n+j-1)*(n+A-1)*(n+B-1))) for j in range(1,A+1))
        return rational(f/n)-Z2/(A*B)+val/A
    raise KeyError(key)
def integrate(d):
    d=d.copy();extra={}
    if 'tu' in d:
        assert sp.expand(d.pop('tu')+((1-X)**2+(1-A+X)**2)/4)==0
        extra['tu']=(-sp.Rational(1,16)+sum(c*moment('rv',i+1,0) for i,c in enumerate((1,-2,1))))/2
        for key,sig in [('uu',1),('uy',-1),('ru',1)]:
            d[key]=sp.cancel(d[key]-sig*(1-X)**4/(4*(A-1)))
        extra['res']=(Z2/25-rational(1/(n*n*(n+5)**2)))/4
    for key,c in d.items():
        val=0
        for t in sp.Add.make_args(sp.expand(c)):
            p=t.as_powers_dict()
            i=p.get(X,0);j=p.get(A,0)
            co=sp.cancel(t/(X**i*A**j))
            assert co.is_Rational
            val+=co*moment(key,i+j+1,i)
        extra[key]=sp.expand(val)
    return sp.expand(sum(extra.values())),{k:str(sp.expand(v)) for k,v in extra.items()}
def main():
    M=read()
    zeros=no_negative(M)
    out=dict(negative_powers=zeros)
    for k,h in zip((2,1),logs(M)):
        c,parts=integrate(h)
        print('log',k,c,sp.N(c,20),flush=True)
        out['log'+str(k)]=dict(exact=str(c),decimal=str(sp.N(c,40)),parts=parts,integrand={j:str(g) for j,g in h.items()})
    (ROOT/'results/si3small.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
