"""All CDR RV monomial kernels after angular integration, in original labels.
Default detectors 0,1. Inputs are v4moments.Term, positive rational parameters.
"""
from v18rv_geom import *
from v4moments import terms
from v15kernel import val,mp,prod,factorial,Q
from v16local import contour
from scipy.special import roots_jacobi
from math import comb
from itertools import product
def unit(h,j,l):
    """Analytic continuation of both Beta factors times 3F2(1), without factor 6."""
    assert j>=l>=0
    r=2*h+1+l;t=h+1+l;d=6*h+l
    if j==l:
        return mp.beta(r,4*h-1)*mp.beta(t,3*h-1-j)*mp.hyper([4*h-1,4*h-1,t],[d,4*h],1)
    n=j-l-1
    return mp.beta(r,4*h-1)*mp.beta(t,h+1)*mp.fsum(comb(n,u)*mp.rf(r,u)*mp.rf(t,u)*mp.gamma(d)*mp.gamma(d-r-t-u)/(mp.rf(r+1,u)*mp.gamma(d-r)*mp.gamma(d-t))for u in range(n+1))
def prepare(T,point,pair=(0,1)):
 e,M=T.ext,T.masks
 i,j=pair;k,l=[h for h in range(4)if h not in pair]
 x,*v=point
 a=dict(zip(sorted(set(e)),v));t=v[len(a):]
 assert len(t)==len(M)
 H=sum(t);R=1+x
 L=[sum(u for u,m in zip(t,M)if m>>j&1)/H for j in range(4)]
 axes=[i for i,n in enumerate(T.num+T.E)for _ in range(n)]
 X=ctx.get(tuple('g'+str(i) for i in range(len(axes))))
 src=X.gens();weights=[]
 for m,(a1,a2) in enumerate(edges):
    base=sum(u for q,u in a.items()if q>>a1&1 and q>>a2&1)
    base+=sum(t[p]*t[q]for p,q in combinations(range(len(M)),2) if m in mass(M[p]^M[q]))
    vec=[int(m==p)for p in range(6)]+[L[a1]*L[a2]]+[L[a1]if a2==p else L[a2]if a1==p else 0 for p in range(4)]
    weights.append(X.constant(base)+sum(u*vec[h]for u,h in zip(src,axes)))
 def w(i,j):return weights[edges.index(tuple(sorted((i,j))))]
 D=1+w(k,l)*R
 A=x*w(i,k)+w(i,l);B=x*w(j,k)+w(j,l)
 U=D*(1+A)*(1+B)
 V=R*(D*w(i,j)+x*w(i,k)*w(j,k)+w(i,l)*w(j,l)+w(k,l)*A*B)
 def sparse(P):
    return {sum(q<<i for i,q in enumerate(m)):c for m,c in P.terms()if max(m)<=1}
 d,u,b=map(sparse,[D,U,V])
 d0,u0,v0=map(val,(d.pop(0),u.pop(0),b.pop(0,0)))
 n=len(axes)
 def mul(p,q):
    r=Counter()
    for i,v in p.items():
        for j,w in q.items():
            if not i&j:r[i|j]+=v*w
    return r
 out={}
 Y={0:Q((-1)**n)}
 for i in range(n+1):
    Z=Y
    for j in range(n-i+1):
        W=Z
        for k in range(n-i-j+1):
            v0c=W.get(2**n-1,0)
            if v0c:out[i,j,k]=val(v0c)/d0**i/u0**(j+k)
            W=mul(W,b)
        Z=mul(Z,u)
    Y=mul(Y,d)
 ratio=1-v0/u0
 scale=val(x/R*prod(t)*H**(len(t)-4-2*T.m)*prod(a[m]for m in e)/prod(factorial(q-1)for q in Counter(e).values()))*d0**2/u0**3
 log=mp.log(val(x/(R**3*H**2))*d0/u0**2)
 def evaluate(b,z=None,quad=0):
    h=1+b;eta=2*h+1
    if z is not None:z=mp.mpf(z)
    coef=Counter()
    for (i,j,k),c in out.items():
        a=c*mp.binomial(2+b,i)*mp.binomial(-eta,j+k)*comb(j+k,k)
        for l in range(j+1):coef[j+k,l+k]+=a*(-1)**l*comb(j,l)
    if quad:
        def rule(x,y):
            p,w=roots_jacobi(quad,float(y-1),float(x-1))
            return (p+1)/2,w/2**float(x+y-1)
        r,w=rule(eta,4*h-1)
        if z is None:
            q,g=rule(h+1,h+1);t=q[:,None]*r[None,:];wt=6*g[:,None]*w[None,:]
        else:t=float(z)*r;wt=float((z*(1-z))**b)*w
        angular=mp.fsum(c*np.sum(wt*t**l*(1-t*float(ratio))**(-float(eta)-j)) for (j,l),c in coef.items())
    else:
        def hyp(j,l):
            a=mp.beta(eta+l,4*h-1)
            if z is None and ratio==1:return 6*unit(h,j,l)
            if z is None:return 6*a*mp.beta(h+1+l,h+1)*mp.hyper([eta+j,eta+l,h+1+l],[6*h+l,2*h+2+l],ratio)
            return a*(z*(1-z))**b*z**l*mp.hyp2f1(eta+j,eta+l,6*h+l,z*ratio)
        angular=mp.fsum(c*hyp(j,l)for (j,l),c in coef.items())
    weight=mp.fsum(val(c)*(-b)**i for i,c in enumerate(T.w.coeffs()))
    norm=mp.exp(-3*mp.euler*b)*mp.cospi(b)*mp.gamma(eta)/(h*mp.gamma(h)*mp.gamma(4*h-1))
    ans=norm*scale*mp.exp(b*log)*angular*weight
    if not mp.isfinite(ans):raise ArithmeticError("Use analytic continuation, avoid evaluating poles directly")
    return ans
 return evaluate
def select(src,c):
 T=next(terms(src,c))
 R=[Q(i+2,i+4)for i in range(1+len(set(T.ext))+len(T.masks))]
 return T,R
def run():
 mp.dps=35;res=[]
 for src,c in [('RVq','FAA'),('RVq','Fff'),('RVg','FAA'),('RVs','S')]:
    T,point=select(src,c);m=len(T.masks)
    pair=(2,3) if c=='Fff' else (0,1)
    U=prepare(T,point,pair)
    a=len(T.masks)-2-T.m
    # remove a pure local UV ray at A=-b
    assert a>=0
    if a==0:
        W=prepare(T,point[:-m]+[2*u for u in point[-m:]],pair)
        def F(b,z=None,quad=0):
            v=mp.power(2,2*b)
            return (U(b,z,quad)-v*W(b,z,quad))/(1-v)
    else:F=U
    values=[]
    for z in ('.01','.5','.99',None):
        b=mp.mpf('.21');value=F(b,z);q=F(b,z,144)
        dev=abs(value-q)/(abs(value)+mp.mpf('1e-30'))
        print(src,c,z,mp.nstr(value,7),mp.nstr(dev,5),flush=True)
        assert dev<1e-8
        row=dict(z=z,value=str(value),scaled=float(dev))
        if z=='.5' or z is None:
            g=lambda v:F(v,z)
            A=contour(g,12,'.02',int(a==0))
            B=contour(g,16,'.013',int(a==0))
            err=max(abs(i-j)/(1+abs(j))for i,j in zip(A,B))
            assert err<1e-11
            row.update(Laurent=list(map(str,B)),circle=float(err))
        values.append(row)
    res.append(dict(pair=pair,term=str(T),point=list(map(str,point)),UV=a==0,rows=values))
 (root/'results/v18rv.json').write_text(json.dumps(dict(scope='local angular kernels and C-weight at fixed parameters; UV ray subtracted for bubbles, not a full spectrum',samples=res),indent=1)+'\n')
if __name__=='__main__':run()
