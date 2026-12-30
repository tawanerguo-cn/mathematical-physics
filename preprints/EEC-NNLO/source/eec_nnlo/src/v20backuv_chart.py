"""Positive coordinates and exact polynomial support of the back-to-back T4 charts."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from functools import lru_cache
from math import comb,prod
from collections import Counter,defaultdict
from flint import fmpq as Q,fmpq_poly as P,fmpq_mpoly_ctx
import v20vseries_uvsource as src

U=P([0,1])
R=fmpq_mpoly_ctx.get(('e','r'))
e,r=R.gens()
one=R.constant(1)
coords={
 'B':(1-r,one,1-e,one),
 'L':(r,r+e,1-e**2,e),
 'H':(e*(1-r),r+e*(1-r),1-e,e)
}

@lru_cache(None)
def powers(c):
    n,d,z,j=coords[c]
    return [[p**i for i in range(68)]for p in (n,d,z)]
@lru_cache(800)
def kterm(c,j,m):
    assert 0<=j<=m
    a,b,_=powers(c)
    return a[j]*b[m-j]
def poly(c,terms,m=0,jac=False):
    a,b,h=powers(c)
    f=R.constant(0)
    table=defaultdict(lambda:R.constant(0))
    for v,q in terms:
        x=v[1];t=v[2]
        table[x]+=h[t]*q
    for x,w in table.items():f+=kterm(c,x,m)*w
    if jac:f*=coords[c][-1]
    return f
def leading(p):
    d=defaultdict(dict)
    for (i,j),q in p.terms():d[int(i)][int(j)]=q
    a,b=min(d),max(d)
    return a,tuple(P([d[i].get(k,0)for k in range(max(d[i],default=-1)+1)])for i in range(a,b+1))
def factor(p):
    return tuple((str(q),m)for q,m in p.factor()[1])
@lru_cache(None)
def pull(c,t):
    a=src.parse(t)
    def f(u):
        n=int(u.degrees()[1])
        return n,tuple((tuple(map(int,v)),q)for v,q in u.terms())
    x,u=f(a.num);y,v=f(a.den)
    d=max(x,y)
    return leading(poly(c,u,d)),leading(poly(c,v,d))
def weights(c,groups=None):
    @lru_cache(240)
    def den(d,m):return leading(poly(c,d,m))
    for (col,b,n,d),rows in (src.grouped().items()if groups is None else groups):
        m=max(max(q[1]for q,v in n)+2,max(q[1]for q,v in d))
        yield col,b,rows,leading(poly(c,n,m-2,True)),den(d,m)

def inspect(c):
    states,E,o=src.connection()
    for t in sorted(set(t for row in E for _,t,_ in row)):
        (a,x),(b,y)=pull(c,t)
        print(t,a-b,x[0],y[0])
    V=Counter();A=Counter()
    for col,b,L,(i,x),(j,y)in weights(c):
        V[i-j]+=1
        for q,m in factor(y[0]):A[q]=max(A[q],m)
    print('weights',c,A,V,flush=True)
    for kind in (0,1):
        print('heads',kind)
        vals=Counter()
        for t in sorted(set(p for st in states for p in st[kind])):
            (i,x),(j,y)=pull(c,t)
            a,b=[next(h for h,q in enumerate(w[0].coeffs())if q)for w in (x,y)]
            vals[i-j,a-b,str(x[0][a]/y[0][b])]+=1
        print(vals)
if __name__=='__main__':
    for c in coords:inspect(c)

