"""PP angular projection and exact rational reduction, using x=s_ag, y=s_bg."""
from v20na_proj import *
from flint import fmpq
from math import comb
from v20na_direct import ROOT,gzip,json
def coeffs(expr,k):
    idx=(0 if k==x else 1)
    ns=[{}for i in range(int(expr.degrees()[idx])+1)]
    for mm,a in expr.terms():
        m=list(map(int,mm));i=m[idx];m[idx]=0;ns[i][tuple(m)]=a
    return [T.from_dict(p)for p in ns]
def split(P,X,a):
    # a P(X)/(X(a-X))=P(0)/X + P(a)/(a-X) + polynomial
    rows=coeffs(P,X)
    if not rows:return zero,zero,zero
    poly=zero
    for i,w in enumerate(rows[2:]):
        poly-=w*sum((X**j*a**(i+1-j)for j in range(i+1)),zero)
    return rows[0],sum((p*a**i for i,p in enumerate(rows)),zero),poly
def negate(P,k):
    return P.compose(y,x,B,A,m,W,r)if k else P
def circ(n):
    # B^(2n) E[x^n | y]
    H=B*r*m*W+(A*B-2*m*W)*y
    Q=m*W*(A*B-m*W)*(r*B-y)*y
    return sum((H**(n-2*j)*Q**j*(comb(n,2*j)*comb(2*j,j)) for j in range(n//2+1)),zero)
def sine(P):
    # Circle average with no denominators other than powers of B
    ps=coeffs(P,x);n=len(ps)-1
    if n<0:return zero,one
    q=sum((p*circ(i)*B**(2*(n-i)) for i,p in enumerate(ps)),zero)
    return q,B**(2*n)
def avg(P):
    return sum((p*(r*B)**i/(i+1)for i,p in enumerate(coeffs(P,y))),zero)
def single(P,massive):
    p,d=sine(P)
    if not p:return zero,zero,one
    if not massive:return avg((p-p.subs({1:0}))//y),zero,d
    L=B+s
    R=sum((p*L**i for i,p in enumerate(coeffs(p,y))),zero)
    return avg((p-R)//(L-y)),R,d
def exact():
    p,L=projected(False)
    a=A+s;b=B+s
    aa,lb,P=split(p,x,a)
    # Both light and massive directions in each pair.
    XY,XM,X=split(aa,y,b)
    LY,LM,L=split(lb,y,b)
    Y,M,R=split(P,y,b)
    assert negate(XY,1)==XY and negate(LM,1)==LM and negate(XM,1)==LY
    assert negate(X,1)==Y and negate(L,1)==M
    den=(A+m)**2*(B+m)**2*s*(m*r)**4*m**2*a*b
    p,d=sine(R);H=avg(p);qs=[(H,d)]
    V,_,d=single(Y,False)
    qs.extend([(V,d),(negate(V,1),negate(d,1))])
    V,SM,d=single(M,True)
    qs.extend([(V,d),(negate(V,1),negate(d,1))])
    dc=prod(t for _,t in qs)
    c=sum((v*(dc//t)for v,t in qs),zero)
    ans=dict(C=(c,dc),SX=(negate(SM,1),negate(d,1)),SY=(SM,d),
             XY=(2*XY,r*r*m*W),XM=(XM,r*(A*b-r*m*W)),LY=(LY,r*(B*a-r*m*W)),LM=(LM,one))
    out={}
    for key,(M,d) in ans.items():
        D=d*den;g=M.gcd(D)
        out[key]=(M//g,D//g)
    return out

def store(name,records):
    rows={}
    for k,(p,d)in records.items():
        def conv(w):
            return [[*map(int,q[2:]),int(a.numerator),int(a.denominator)]for q,a in w.terms()]
        f,t=d.factor()
        print(k,len(p),f,t,flush=True)
        rows[k]=[conv(p/f),[[conv(g),int(n)]for g,n in t]]
    path=ROOT/('data/v20na_'+name+'.json.gz')
    path.write_bytes(gzip.compress(json.dumps(rows,separators=(',',':')).encode(),mtime=0))
def add(*terms):
    g=zero;D=one
    for t,q in terms:
        h=D.gcd(q);d=q//h
        g=g*d+(D//h)*t;D*=d
        h=g.gcd(D);g//=h;D//=h
    return g,D
def stable():
    p=exact()
    for a,b,k,l in [(A,B,'SX','LY'),(B,A,'SY','XM')]:
        d=a+s
        M,E=p[l]
        N,Q=add(p[k],(a*r*M,E))
        p['C']=add(p['C'],(N*(d**2+r*a*d/2+r**2*a**2/3),Q*d**3),
                          (-2*M*r*m*W,E*b*d))
        p[k]=add((N*(a*r)**3,Q*d**4))
        p[l]=add((-2*M*(r*m*W)**2,E*(b*d)**2))
    return p
if __name__=='__main__':store('pp',stable())
