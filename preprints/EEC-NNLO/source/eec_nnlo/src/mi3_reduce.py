"""Exact all-epsilon beta and contiguous reduction with coefficients over Q(epsilon)."""
from mi3_project import FILE,ROOT,DIA
from functools import lru_cache
from flint import fmpq_poly as Q
from collections import defaultdict,Counter
import json
def simp(n,d):
    if not n:return Q(),Q([1])
    if d.is_zero():raise ZeroDivisionError()
    g=n.gcd(d)
    t=d.leading_coefficient()/g.leading_coefficient()
    return (n//g)/t,(d//g)/t
ZERO=(Q(),Q([1]));ONE=(Q([1]),Q([1]))
def mul(x,y):
    return simp(x[0]*y[0],x[1]*y[1])
def inv(x):
    if not x[0]:raise ZeroDivisionError()
    return x[1],x[0]
def scale(x,v):return (x[0]*v,x[1])
def add(x,y):return simp(x[0]*y[1]+y[0]*x[1],x[1]*y[1])
@lru_cache(None)
def shift(b,k):
    # Pochhammer (b*(1-epsilon))_k
    if k<0:
        return Q([1]),mult(b,k,0)
    return mult(b,0,k),Q([1])
def mult(b,lo,hi):
    p=Q([1])
    for j in range(lo,hi):p*=Q([b+j,-b])
    return p
@lru_cache(None)
def beta(p,q,i,j):
    return mul(mul(shift(p,i),shift(q,j)),inv(shift(p+q,i+j)))
@lru_cache(None)
def tri(A,B,C,p,q):
    # A,B,C are shifts w.r.t. 2b,b,b. Return rational, multiplier of J/G
    if not p:return mul(beta(1,1,B,C),beta(2,2,A,B+C-q)),0
    if not q:return mul(beta(2,1,A,B),beta(1,3,C,A+B-p)),0
    assert p==q==1
    if A> -1:
        x,h=tri(A-1,B,C,1,1)
        return add(x,scale(tri(A-1,B,C,1,0)[0],-1)),h
    if C>0:
        x,h=tri(A,B,C-1,1,1)
        return add(x,scale(tri(A,B,C-1,0,1)[0],-1)),h
    assert A==-1 and C==0
    if B==0:return ZERO,1
    x,h=tri(A,B-1 if B>0 else B+1,C,1,1)
    y=min(B,B-1 if B>0 else B+1)
    t=add(tri(A,y,C,0,1)[0],tri(A,y,C,1,0)[0])
    return add(t,scale(x,-1)),-h

@lru_cache(None)
def ang(rank,n,pw,ia,iA,it,iT,iv,iy,iw,nl,g):
    d=mul(beta(1,2,ia,iA),beta(1,1,it,iT))
    # rank -> 1/b, ncos2 -> 1/(2b)
    assert n<=1
    d=mul(d,(Q([4,-2])**pw,Q([1,-1])**(rank+n)*2**n))
    u,h=tri(1+iv,iy,iw,nl,-g)
    return (mul(d,u),scale(d,h) if h else ZERO)
def weights(name):
    a,b=name.split('_')
    # four times CF^2 f, CF CA f. Projection removes antisymmetric P*S on summed l,h.
    def vector(x):
        if x.startswith('A'):return 1,0,1
        if x=='B3':return 1,0,-1
        if x=='SL':return 0,1,-1
        if x=='SR':return 0,1,1
        return 0,0,2
    (p,s,w),(P,S,W)=vector(a),vector(b)
    m=2 if a!=b else 1
    return (4*m*p*P,4*m*s*S,m*(w*W-p*P-s*S))
def serial(tab):
    out=[]
    for k,(n,d) in sorted(tab.items()):
        if not n:continue
        a=n.numer()*d.denom();b=d.numer()*n.denom()
        out.append([list(k),[int(t) for t in a],[int(t) for t in b]])
    return out
def getpole(x):
    return max(next(i for i,n in enumerate(b) if n)-next(i for i,m in enumerate(a) if m) for _,a,b in x)
RED=ROOT/'results/mi3_reduced.json'
def reduce():
    obj=json.loads(FILE.read_text())['pairs']
    ans={};group=[defaultdict(lambda:ZERO) for _ in range(3)]
    for name,terms in obj.items():
        coeff=defaultdict(lambda:ZERO)
        for v,n in terms:
            rank,cos,power,z,oz,x,y=v[:7]
            u,h=ang(rank,cos,power,*v[7:])
            for i,c in enumerate([u,h]):
                if c[0]:
                    k=(z,oz,x,y,i)
                    coeff[k]=add(coeff[k],scale(c,n))
        ans[name]=serial(coeff)
        for g,weight in zip(group,weights(name)):
            if weight:
                for k,c in coeff.items():g[k]=add(g[k],scale(c,weight))
    agg={name:serial({k:mul(c,(Q([1]),Q([4]))) for k,c in g.items()}) for name,g in zip(['P','S','CA'],group)}
    print('coefficients',sum(map(len,ans.values())),sum(map(len,agg.values())))
    print('poles',[(k,getpole(v)) for k,v in ans.items() if v])
    print('sums',[(k,getpole(v),sum(t[-1] for t,p,q in v)) for k,v in agg.items()])
    RED.write_text(json.dumps(dict(indices='z,1-z,xA,xB,J/G; integer numerator and denominator in epsilon ascending',
                                    pairs=ans,groups=agg),separators=(',',':'))+'\n')
if __name__=='__main__':reduce()
