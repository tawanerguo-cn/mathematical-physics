"""Face formula for [epsilon]K3q;3+4 and the missing forward delta pieces.

Residue at alpha=-3*b is a finite Taylor coefficient before the Horn sum.
No finite part of a two-regulator integral is needed on this path.
"""
from v20mellin import *
from v20horn import rational_part,tail,majorant,truncated
from v20sector import Pull
from flint import arb,arb_series,ctx
from math import factorial
import gzip

@lru_cache(None)
def degrees(cut):
    return json.loads(gzip.decompress((results/('v20degrees_mellin_'+cut+'.json.gz')).read_bytes()))

def candidate(cut,idx,n=3):
    """Zero-based indices of all possible rays for alpha=-n*b."""
    e,M,V=directions(cut)[idx]
    L,S=degrees(cut)[idx]
    j=1+int(cut=='RR')
    return [i for i,(v,l,s)in enumerate(zip(V,L,S))if v[j]>0 and l<=2*v[j] and s==n*v[j]]

def axes(B,w,n):
    return [i for i,(a,s,v)in enumerate(zip(B.a,B.slope,w))if v>0 and a<=2*v and s==(1+n)*v]

def remove(x,i):return x[:i]+x[i+1:]
def collect(P,i,m):
    return {remove(k,i):v for k,v in P.items() if k[i]==m}
def extract(B,w,i,n=3):
    """Yield complete positive-polynomial blocks on a *simple* pole.
    For n=3 this holds on the entire RR and RV supports.
    """
    assert axes(B,w,n)==[i]
    d=2*w[i]-B.a[i]
    assert d>=0
    a=remove(tuple(q-2*v for q,v in zip(B.a,w)),i)
    S=remove(tuple(q-(n+1)*v for q,v in zip(B.slope,w)),i)
    P=[collect(p,i,0)for p in B.P]
    work=[(d,list(B.power),[],B.factor/w[i])]
    def steps(u):
        return [(j,collect(u,i,j))for j in sorted({k[i]for k in u if k[i]<=d})]
    for g in B.numer:
        options=steps(g)
        work=[(h-j,m,F+[v],f)for h,m,F,f in work for j,v in options if j<=h]
    if d:
        for k,p in enumerate(B.P):
            for j,v in steps(p):
                if not j:continue
                temp=[]
                for h,m,F,f in work:
                    mm=m.copy();val=f
                    for t in range(h//j+1):
                        if val:temp.append((h-t*j,mm.copy(),F+[v]*t,val))
                        val=-val*Poly([mm[k],B.rate[k]])/(t+1)
                        mm[k]+=1
                work=temp
    for h,m,F,f in work:
        if not h and f:
            yield Block(B.cut,B.color,Q(1,2),a,S,tuple(m),B.rate,P,F,f).check()

def stream3(cut,idx,colour=None,sector_ids=None,term_ids=None):
    """(cone id, source term id, derivative term id, block) on alpha=-3b."""
    ids=set(candidate(cut,idx))
    if not ids:return
    f,V=mfamily(cut,idx)
    t=Pull(V,f.P)
    for j,K in enumerate(t.cones()):
        if sector_ids is not None and j not in sector_ids:continue
        I=ids.intersection(K)
        if not I:continue
        assert len(I)==1
        i=K.index(next(iter(I)))
        c,w=geom(f,V[list(K)])
        for k,row in enumerate(f.expanded(colour)):
            if term_ids is not None and k not in term_ids:continue
            B=c.block(row)
            if B.a[i]>2*w[i]: continue
            for l,A in enumerate(extract(B,w,i)):yield j,k,l,A

def scale3(B,cap):
    if B.cut not in ('RR','RV'):raise ValueError(B.cut)
    b=arb_series([0,1],prec=cap)
    l=-3*arb.const_euler()-sum(s*arb(m).log()for m,s in zip(B.mass,B.rate))
    x=b*l+(3+2*b).lgamma()+(2+4*b).lgamma()-(1+b).lgamma()-(5+8*b).lgamma()
    return x.exp()/(1+b)*((arb.pi()*b).cos()if B.cut=='RV'else arb('0.5'))
def residue(A,N,order=1,positive=False,with_tail=False):
    p=A.poles;cap=p+order+1
    if cap<1:return arb(0)
    q=rational_part(A,N,order,positive)
    y=arb_series([arb(a)for a in q.coeffs()],prec=cap)*scale3(A,cap)
    val=y[cap-1]
    # |Beta(2+4b,3+4b)| <= 1 for |b|<=1/8, versus 4^r in the bound.
    return val+arb(0,tail(A,N,order))if with_tail else val

def jet_e1(A,N,positive=False,with_tail=False):
    return -16*residue(A,N,1,positive,with_tail)
def contact_increment(A,N,positive=False,with_tail=False):
    return residue(A,N,1,positive,with_tail)/3
