"""Evaluate the 748 exact moving-letter functions at an interior anchor.
Segment decomposition of real regularized GPLs, with finite Taylor truncation
on both half-segments. The anchor is also used for a connection check."""
from v20four_k import jsonload,parse,lru_cache,root
from flint import arb as R,arb_series as Jet,ctx
from math import factorial
def evaluate(P,k,z):
    return sum((int(c.p)*k**j*z**l/int(c.q)for (_,j,l,*_),c in P.terms()),R(0))
def value(s,k,z):
    r=parse(s)
    return evaluate(r.num,k,z)/evaluate(r.den,k,z)
def power_words(letters,x,n):
    L=x.log()
    def build(w):
        a=[]
        p=len(w)
        active=all(letters[i].is_zero() for i in w)
        a.append([L**(p-j)/factorial(p-j)/factorial(j)if active else R(0)for j in range(p+1)])
        if not p:return a+[[R(0)]]*n
        lower=coefficients(w[1:])
        h=[R(0)]*p
        ratio=None if letters[w[0]].is_zero() else x/letters[w[0]]
        for j in range(1,n+1):
            if ratio is not None:
                h=[ratio*(u-v) for u,v in zip(h,lower[j-1])]
            else:h=lower[j]
            phi=[R(0)]*(p+1)
            for i in range(p-1,-1,-1):phi[i]=(h[i]-(i+1)*phi[i+1])/j
            a.append(phi)
        return a
    coefficients=lru_cache(None)(build)
    @lru_cache(None)
    def G(w):return sum(row[0]for row in (build(w)if len(w)>=3 else coefficients(w)))
    return G

def anchor(data,k,z,n):
    a=[value(s,k,z) for s in data['alphabet_t']]
    radius=min([1.0]+[float(abs(t-1))for t in a if not (t-1).is_zero()])
    p=R(3)/4 if radius>=1/3-1.e-14 else R(1)/(1+R(radius))
    if float(p)>.751:
        import math
        n=max(n,math.ceil(n*math.log(.75)/math.log(float(p))))
    f=power_words(a,p,n)
    g=power_words([1-r for r in a],1-p,n)
    @lru_cache(None)
    def G(w):
        return sum((-1)**i*g(w[:i][::-1])*f(w[i:]) for i in range(len(w)+1))
    @lru_cache(None)
    def log(s):return value(s,k,z).log()
    @lru_cache(None)
    def li(s):return R(2).zeta() if s=='1' else value(s,k,z).polylog(2)
    ans=[]
    for L,D,W in data['states']:
        t=G(tuple(W))
        for l in L:t*=log(l)
        for s in D:t*=li(s)
        ans.append(t)
    assert all(t.is_finite() for t in ans)
    return ans

def tensor(data,k,z,Phi):
    def P(p):
        a=[R(0)]*4
        for (_,j,l,m),c in p:
            a[m]+=K[j]*Z[l]*R(c)
        return Jet(a)
    K=[k**i for i in range(100)];Z=[z**i for i in range(100)]
    return [sum(Phi[i]*P(num)/P(den)[0] for i,num,den in row)for row in data['weights']]
def angular_reference(z,k,n=11):
    from v20four_uv import de
    from v20four_sphere import endpoint,col
    ctx.cap=4
    C,S=col(z,k)
    ctx.cap=3
    vals=[Jet([0])for _ in range(4)]
    for u,w in de(n,int(n*3.6)):
        V=endpoint(z,k,u)
        for i in range(4):vals[i]+=w/u*V[i]
    ctx.cap=4
    return [c+s/2+Jet([0,v[0],v[1],v[2]])for c,s,v in zip(C,S,vals)]
def checks():
    ctx.dps=104;ctx.cap=4
    data=jsonload('k')
    k=R(2)/5;z=R(1)/2
    v=anchor(data,k,z,330)
    h=R('1e-14')
    a=anchor(data,k+h,z,330);b=anchor(data,k-h,z,330)
    diffs={s:evaluate(parse(s).num.derivative(1),k,z)/value(s,k,z)for s in data['connection_polys']}
    d=[sum(v[t]*diffs[s]*u for t,s,u in row)for row in data['matrix']]
    check=max(float(abs((a[i]-b[i])/(2*h)-p).upper()) for i,p in enumerate(d))
    print('D',check,flush=True)
    W=tensor(data,k,z,v)
    A=angular_reference(z,k)
    err=max(float(abs(r[j]-s[j]).upper())for r,s in zip(A,W)for j in range(4))
    print('primitive',err,[[float(r[j]-s[j])for j in range(4)] for r,s in zip(A,W)],flush=True)
    assert check<1.e-16 and err<1.e-13
    return dict(k='2/5',z='1/2',series=330,connection_error=check,primitive_error=err,
                rows=[[r[j].str(24)for j in range(4)]for r in W])
if __name__=='__main__':
    import json
    (root/'results/v20four_anchor.json').write_text(json.dumps(checks(),indent=1)+'\n',encoding='utf-8')
