"""CDR direct q qbar Q Qbar g spin sums. FFf and FAf, Born factors per rr_all3.
poly(D,J=1) returns two phase_mom3.ctx(5) polynomials. Finite J uses -g for both vectors.
"""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, combinations
from pathlib import Path
from math import prod
import json,time
from phase_mom3 import ctx,F
from abrr_wick import pairings
ROOT=Path(__file__).resolve().parents[1]
FILE=ROOT/'results/cdrq5_kernel.json'
# All outgoing. Indices 0..4 label q, qbar, Q, Qbar, g.
PAIRS=list(combinations(range(5),2))
def vec(mask):
    return [(i,1) for i in range(5) if mask>>i&1]
V=[vec(t) for t in (1,2,4,8,16,17,14,30,18,20,24)]+[
   [(2,-2),(3,-2),(4,-1)],[(2,1),(3,1),(4,-1)],[(2,1),(3,1),(4,2)],
   vec(29),vec(13)]
H,G,X,Y=20,21,22,23
def diagrams():
    # name, primary gamma chain, secondary gamma chain, free vector on G if any,
    # sign, three propagator masks, projections on P,S,2W
    rows=[]
    def R(tag,U,sign,den):
        L=(1,0,1 if tag[0]=='A' else -1)
        rows.append((tag,U,(X,),None,sign,den,L))
    R('A1',(G,5,X,14,H), 1,(17,29,12))
    R('A2',(G,5,H,6,X),-1,(17,14,12))
    R('A3',(H,7,G,6,X), 1,(30,14,12))
    R('B1',(X,15,G,14,H), 1,(13,29,12))
    R('B2',(X,15,H,8,G),-1,(13,18,12))
    R('B3',(H,7,X,8,G), 1,(30,18,12))
    for side,J,sign,h in [('a',(X,14,H),1,29),('b',(H,7,X),-1,30)]:
        def sub(u):return tuple(u if v==X else v for v in J)
        rows.extend([
            ('SL'+side,J,(G,9,X),None,sign,(h,20,28),(0,1,-1)),
            ('SR'+side,J,(X,10,G),None,-sign,(h,24,28),(0,1,1)),
            ('T1'+side,J,(X,),11,sign,(h,12,28),(0,0,2)),
            ('T2'+side,sub(12),(G,),None,sign,(h,12,28),(0,0,2)),
            ('T3'+side,sub(G),(13,),None,sign,(h,12,28),(0,0,2))])
    return rows
DIA=diagrams()
def weights(i,j):
    p,s,w=DIA[i][-1];P,S,W=DIA[j][-1]
    n=1 if i==j else 2
    return 4*n*(p*P+s*S),n*(w*W-p*P-s*S)

@lru_cache(None)
def contractions(A,B,ext):
    # Normalized traces: unit traces 4*4 cancel the four factors 1/2.
    # All gamma Lorentz symbols >=20, momentum placeholders 0..7.
    out=Counter()
    def terms(w):
        for sign,row in pairings(tuple(range(len(w)))):
            yield sign,tuple((w[i],w[j]) for i,j in row)
    right=list(terms(B))
    for c,a in terms(A):
        for d,b in right:
            edges=list(a+b+ext);power=0
            for v in (H,G,X,Y):
                touched=[t for t in edges if v in t]
                if not touched:continue
                for t in touched:edges.remove(t)
                if len(touched)==1:
                    assert touched[0]==(v,v)
                    power+=1
                else:
                    assert len(touched)==2
                    edges.append(tuple(sum(t)-v for t in touched))
            assert len(edges)==4
            out[power,tuple(sorted(tuple(sorted(p)) for p in edges))]+=c*d
    return [(p,t,n) for (p,t),n in sorted(out.items()) if n]

def template(i,j):
    _,a,b,e,sign,d,_=DIA[i]
    _,c,f,g,s,h,_=DIA[j]
    def adj(x):return tuple(Y if v==X else v for v in x[::-1])
    mom=[]
    def index(x):
        if x>=20:return x
        mom.append(x)
        return len(mom)-1
    A=tuple(map(index,(0,)+a+(1,)+adj(c)))
    B=tuple(map(index,(2,)+b+(3,)+adj(f)))
    ext=tuple((index(l),G) for l in [e,g] if l is not None)
    assert len(mom)==8
    return (A,B,ext),mom,sign*s,tuple(sorted(d+h))

@lru_cache(None)
def dot(i,j):
    return sum((s*t*ctx(5).gen(PAIRS.index(tuple(sorted((a,b))))) for a,s in V[i] for b,t in V[j] if a!=b),ctx(5).constant(0))
def new():return ctx(5).constant(0)
def generate():
    codes={};kernels=[];rows=[]
    for i,j in combinations_with_replacement(range(len(DIA)),2):
        k,mom,sign,d=template(i,j)
        if k not in codes:
            codes[k]=len(kernels)
            kernels.append(contractions(*k))
        rows.append([i,j,codes[k],mom,sign,d,weights(i,j)])
    return dict(note='FFf,FAf. Diagram indices are zero-based. Dot products in kernels are DOUBLED. Row weights include interference and 4x color. Overall factor 1/128.',
                rows='i,j,kernel,momentum sequence,sign,six denominator masks,weights',vectors=V,diagrams=DIA,kernels=kernels,pairs=rows)
@lru_cache(None)
def load():
    return json.loads(FILE.read_text()) if FILE.is_file() else generate()

@lru_cache(None)
def blocks():
    # coalesce equal denominator patterns at each D power
    data=load()
    out=defaultdict(new)
    for i,j,k,mom,sign,d,w in data['pairs']:
        if not any(w):continue
        for power,t,n in data['kernels'][k]:
            term=prod(dot(mom[a],mom[b]) for a,b in t)*int(sign*n)
            for l,h in enumerate(w):
                if h:out[tuple(d),power,l]+=h*term
    return [(d,p,l,w) for (d,p,l),w in sorted(out.items()) if w]

@lru_cache(None)
def mass(mask):
    return sum((t for (i,j),t in zip(PAIRS,ctx(5).gens()) if mask>>i&1 and mask>>j&1),new())
def poly(D,J=1):
    """Two polynomials in s12,s13,s14,s15,s23,s24,s25,s34,s35,s45. D may be fmpq."""
    if type(J) is not int or J<1:raise ValueError('J must be a positive integer')
    D=F(D)
    @lru_cache(None)
    def prop(h):
        y=1-mass(h)
        return sum((y**k for k in range(J)),new())
    numer=defaultdict(new)
    for d,p,l,w in blocks():numer[d,l]+=w*(D**p)
    out=[new(),new()]
    for (d,l),w in numer.items():
        out[l]+=w if J==1 else w*prod(prop(h) for h in d)
    return tuple(v*F(1,128) for v in out)

def numeric(S,D=4,J=None,pairs=False):
    """Unregulated by default, no division by 32 for individual diagram pairs."""
    if J is not None and (type(J) is not int or J<1):raise ValueError('J must be None or a positive integer')
    @lru_cache(None)
    def ip(i,j):
        return sum(s*t*S[PAIRS.index(tuple(sorted((a,b))))] for a,s in V[i] for b,t in V[j] if a!=b)
    @lru_cache(None)
    def prop(mask):
        y=sum(t for (i,j),t in zip(PAIRS,S) if mask>>i&1 and mask>>j&1)
        return 1/y if J is None else sum((1-y)**r for r in range(J))
    data=load();out=[0,0];P={}
    for i,j,k,mom,sign,d,w in data['pairs']:
        v=sum(n*D**power*prod(ip(mom[a],mom[b]) for a,b in t) for power,t,n in data['kernels'][k])
        y=sign*v*prod(prop(h) for h in d)
        P[i,j]=y
        for l,h in enumerate(w):out[l]+=y*h
    if pairs:return P
    return tuple(t/128 for t in out)
def main():
    start=time.time()
    obj=generate()
    FILE.write_text(json.dumps(obj,separators=(',',':'))+'\n')
    print(len(DIA),'Lorentz pieces',len(obj['pairs']),'pairs',len(obj['kernels']),'templates',sum(map(len,obj['kernels'])),'terms',time.time()-start,flush=True)
    x=blocks()
    print(len(x),'aggregate blocks',sum(len(v) for d,p,l,v in x),'D-monomials',time.time()-start,flush=True)
    for D,J in [(4,1),(F(7,2),1),(6,2)]:
        y=poly(D,J)
        print(D,J,[len(t) for t in y],time.time()-start,flush=True)
if __name__=='__main__':main()
