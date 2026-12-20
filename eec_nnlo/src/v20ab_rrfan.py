"""Positive-coordinate charts for the remaining real PP/PG, PS and SS angular primitives.

All coefficients in this support algebra are positive. Unit factors may be
dropped. No cancellation of a leading monomial is assumed.
"""
from fractions import Fraction
from itertools import product,combinations,permutations
from functools import lru_cache
from math import prod,gcd
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def pareto(points):
    out=[]
    for p in sorted(set(points),key=lambda a:(sum(a),a)):
        if any(all(i<=j for i,j in zip(v,p)) for v in out):continue
        out.append(p)
    return tuple(sorted(out))
@lru_cache(None)
def mul(f,g):
    return pareto(tuple(tuple(x+y for x,y in zip(p,q)) for p in f for q in g))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def order(f,r):return min(dot(x,r) for x in f)
class F:
    def __init__(self,num,den=None):
        self.num=num
        self.den=den or ((0,)*len(num[0]),)
    def __mul__(self,q):return F(mul(self.num,q.num),mul(self.den,q.den))
    def __truediv__(self,q):return F(mul(self.num,q.den),mul(self.den,q.num))
    def __add__(self,q):
        if self.den==q.den:return F(pareto(self.num+q.num),self.den)
        return F(pareto(mul(self.num,q.den)+mul(q.num,self.den)),mul(self.den,q.den))
    def __pow__(self,k):
        assert k>0
        return self if k==1 else self*(self**(k-1))
    def val(self,r):return order(self.num,r)-order(self.den,r)
def standard(n):
    return tuple(tuple(int(j==i) for i in range(n)) for j in range(n))
def factors(kind,bits):
    n=len(bits)
    unit=F(((0,)*n,))
    axes=[F((v,)) for v in standard(n)]
    x=[(unit,v) if b else (v,unit) for v,b in zip(axes,bits)]
    Y={};chi={}
    def put(label,*vs):
        for i,f in enumerate(vs):Y[label+str(i)]=f
    def single(k,a,h):
        put(k,a,h)
        chi[k]=h/(a*a)
    def double(k,d,e,c):
        put(k,c)
        chi[k]=(d*e)/(c*c)
    if kind in ['PP','PG','GP']:
        # X=q*xi, Y=(1-X)/(1-zX) remains a unit. h=1-r. No upper split in xi.
        (X,_),(t,s),(h,r)=x
        W=t*t*X
        m=s
        A=t*X;B=t
        if kind=='GP':A,B=B,A
        a=m+A;b=m+B
        u=m*h
        put('external',X,t,s,r,h,W,A,B,a,b,m,u)
        m3=u+A;d3=h*a*m3
        put('L3',m3)
        single('3',m3,d3)
        if kind=='PP':
            m6=u+B;d6=h*b*m6
            put('L6',m6)
            single('6',m6,d6)
            double('36',d3,d6,h*a*m6+h*b*m3+r*r*m*W)
        else:
            # 1-rm=h+r(A+B+W).
            hi=h+r*(A+B+W);lo=h+r*W
            m4=hi;d4=h*hi+r*W
            put('L4',hi,lo,B+W)
            single('4',m4,d4)
            double('34',d3,d4,h*a*hi+m3*lo+r*r*m*W)
        return Y,chi,u
    if kind=='PS':
        (w,ow),(v,ov),(t,s),l=x
        g=w*v;d=ow+w*ov
        R=s+t*d
        A=w+ow*ov
        B=ow;C=ov
        D=s+t*B
        u=t*t*g
        S=s*R
        X=S/D
        alpha=t*X*A
        beta=t*(B*(s+t*R)+s*s*g)/D
        delta=t*t*s*R*C*B/D**2
        put('external',w,ow,v,ov,t,s,g,d,R,A,B,C,D,u,S,X,w+v)
    else:
        # X=q*xi, r=r0/2. Both d=1-g and 1-r are units.
        (X,_),(r,_),(t,s),l=x
        g=X
        R=unit
        S=s
        u=g*t*t
        alpha=t*(g*s+r)
        beta=t
        delta=t*t*r
        put('external',X,r,t,s,g,S,u)
    put('AB',alpha,beta,u+alpha,u+beta,delta)
    for idx,(v,h) in enumerate([l,l[::-1]] if kind=='PS' else [l]):
        name=str(idx)+'_'
        c=beta+v*alpha
        y=h*S
        mD=u+c
        dD=u*(u+c+S*v)
        mE=u+h*alpha+c+y
        dE=u+h*alpha
        D0=u+v*alpha;D1=u+beta
        E0=u+alpha;E1=u+h*alpha+beta+y
        put(name+'prop',v,h,c,y,u+c+S*v,S*v,D0,D1,E0,E1,h*alpha,h*(alpha+S),
            h*alpha+mD,h*(alpha+S)+mD)
        single(name+'D',mD,dD)
        single(name+'E',mE,dE)
        double(name+'same',dD,dE,dD+h*alpha*mD+y*D0)
        double(name+'opposite',dD,dE,
            u*u+u*c+beta*beta+(v*alpha)**2+v*delta+h*alpha*mD+y*D1)
    return Y,chi,u

def cut(M,p):
    vals=[dot(x,p) for x in M]
    i=next((i for i,c in enumerate(vals) if c>0),None)
    j=next((j for j,c in enumerate(vals) if c<0),None)
    if i is None or j is None:return [M]
    x=tuple(vals[i]*b-vals[j]*a for a,b in zip(M[i],M[j]))
    d=gcd(*x)
    new=tuple(i//d for i in x)
    return sum((cut(M[:k]+(new,)+M[k+1:],p) for k in (i,j)),[])
@lru_cache(None)
def refine(f,M):
    os=tuple(order(f,v) for v in M)
    if any(all(dot(k,v)==a for v,a in zip(M,os)) for k in f):return [M]
    candidates=[]
    for a,b in combinations(f,2):
        ray=tuple(i-j for i,j in zip(a,b))
        q=[dot(ray,v) for v in M]
        if min(q)<0<max(q):
            score=(sum(k>0 for k in q)*sum(k<0 for k in q),max(map(abs,q)))
            candidates.append((score,ray))
    _,p=min(candidates)
    return [x for t in cut(M,p) for x in refine(f,t)]
@lru_cache(None)
def det(M):
    n=len(M)
    return abs(sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))*
                       prod(M[i][p[i]] for i in range(n)) for p in permutations(range(n))))
def part(kind,bits):
    Y,chi,u=factors(kind,bits)
    groups=sorted({a for f in list(Y.values())+list(chi.values()) for a in (f.num,f.den) if len(a)>1},key=lambda x:(len(x),x))
    n=len(bits)
    charts=[standard(n)]
    for f in groups:
        charts=[c for M in charts for c in refine(f,M)]
    assert all(det(M)>0 for M in charts)
    assert sum(Fraction(det(M),prod(sum(a) for a in M)) for M in charts)==1
    out=[]
    for M in charts:
        for f in groups:
            os=[order(f,v) for v in M]
            assert any(all(dot(k,v)==a for v,a in zip(M,os)) for k in f)
        mu=[u.val(v) for v in M]
        ch={k:[f.val(v) for v in M] for k,f in chi.items()}
        assert min(mu)>=0 and all(min(row)>=0 for row in ch.values())
        active=[i for i in range(n) if any(p[i] for p in ch.values())]
        out.append(dict(M=M,mass=mu,chi=ch,split=active))
    return dict(kind=kind,bits=bits,charts=out)
def all_rows(kind):
    prefix={'PP':(0,),'PG':(0,),'GP':(0,),'PS':(),'SS':(0,0)}[kind]
    n=3 if kind in ['PP','PG','GP'] else 4
    return [part(kind,prefix+b) for b in product(range(2),repeat=n-len(prefix))]
def run():
    result={}
    for kind in ('PP','PG','GP','PS','SS'):
        rows=all_rows(kind)
        total=sum(len(r['charts']) for r in rows)
        refined=sum(2**len(h['split']) for r in rows for h in r['charts'])
        result[kind]=dict(count=total,refined_bound=refined,data=rows)
        print(kind,total,refined,max(max(sum(a) for a in h['M']) for r in rows for h in r['charts']),flush=True)
    path=ROOT/'data/v20ab_rrfan.json'
    path.write_text(json.dumps(result,separators=(',',':'))+'\n',encoding='utf-8')
if __name__=='__main__':run()
