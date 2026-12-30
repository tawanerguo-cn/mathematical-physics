"""Exact w GPL to x=1/p HPL converter. Endpoint constants by shuffle regularization."""
from ps_generate import Fr, ZERO, one, p, poles, encode, ONE
from flint import fmpq
from collections import defaultdict,Counter
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
src=json.loads((ROOT/'results/ps_gpl.json').read_text())
base=src['basis']
nbase=len(base)
e=poles[1]
incoming=[[] for _ in base]
for i,j,k,r in src['connection']:incoming[i].append((j,k,r))

def unpack(row):
    def poly(t):return sum((p**k*h/d for k,h,d in t),ZERO)
    return poly(row[0])/poly(row[1])
def accum(dst,src,c):
    if not c:return
    for key,v in src.items():
        if v:dst[key]+=v*c

@lru_cache(None)
def jet(edge,i,n,d):
    # regularized local solution x^n log^d|x|, x=w-edge
    if d>3:return {}
    if n==0 and d==0:return {i:one}
    out=defaultdict(Fr)
    if n==0:
        for j,k,b in incoming[i]:
            if k==edge:accum(out,jet(edge,j,0,d-1),Fr(b)/d)
    else:
        accum(out,jet(edge,i,n,d+1),-Fr(d+1)/n)
        for j,k,b in incoming[i]:
            if k==edge:accum(out,jet(edge,j,n,d),Fr(b)/n)
            else:
                for l in range(1,n+1):
                    accum(out,jet(edge,j,n-l,d),-Fr(b)/((e[k]-edge)**l*n))
    return {j:r for j,r in out.items() if r}

def boundary(P,edge):
    row=defaultdict(Fr)
    for i,k,m,c in P:
        r=unpack(c)
        if k==edge:
            if m<=0:accum(row,jet(edge,i,-m,0),r)
        else:row[i]+=r*(edge-e[k])**m
    return row

@lru_cache(None)
def initial(i):
    # CT at w=0, keyed by powers of ln z, zeta_2 and zeta_3
    alpha,m=base[i]
    if alpha>=0:
        if alpha!=1:return {}
        return {'g':{(0,1,0):one},'cg':{(1,1,0):one},'rg':{(1,1,0):one},
                'gg':{(0,1,0):-Fr(10)/3,(0,0,1):Fr(-2)}}.get(m,{})
    if m=='X':return {(0,1,0):one}
    if m in ['Y','F']:return {}
    return {(m.count('c')+m.count('r'),0,0):(-Fr(5)/3)**m.count('g')}

@lru_cache(None)
def path(i):
    # matrix product along the GPL word
    ans=defaultdict(Fr)
    for c,v in initial(i).items():ans[(),c]=v
    for j,k,b in incoming[i]:
        for (word,c),v in path(j).items():ans[(k,)+word,c]+=b*v
    return {k:v for k,v in ans.items() if v}

@lru_cache(None)
def mzv(word):
    if not word:return F(1)
    if len(set(word))==1:return F(0)
    if word[0]==1 or word[-1]==0:
        a=word[0]==1
        u=word[1:] if a else word[:-1]
        sh=Counter(u[:j]+(int(a),)+u[j:] for j in range(len(word)))
        n=sh.pop(word)
        return -sum(v*mzv(w) for w,v in sh.items())/n
    return {(0,1):F(-1),(0,0,1):F(-1),(0,1,1):F(1),
            (0,0,0,1):F(-2,5),(0,0,1,1):F(1,10),(0,1,0,1):F(3,10),(0,1,1,1):F(-2,5)}[word]

# dlog of e_i-e_j in terms of dx/x, dx/(x-1), dx/(x+1)
@lru_cache(None)
def logdiff(i,j):
    if i==j:return Counter()
    d=e[i]-e[j]
    assert d.d.is_one()
    f=d.n
    out=Counter()
    for v in (0,1,-1):
        while f.degrees()[2]>0:
            m,r=divmod(f,(p-v).n)
            if r:break
            out[0]-=1
            if v:out[v]+=1
            f=m
    assert f.is_constant()
    return out

@lru_cache(None)
def hpl(wrd):
    # tuple (x word, exponent of zeta2, exponent of zeta3)
    if all(j<2 for j in wrd):
        n=len(wrd); c=mzv(wrd)
        return {((),{0:0,2:1,3:0,4:2}.get(n,0),int(n==3)):c} if c else {}
    out=defaultdict(F)
    t=(1,)+wrd+(0,)
    for i,q in enumerate(wrd):
        weights=logdiff(t[i],q).copy();weights.subtract(logdiff(q,t[i+2]))
        for k,v in weights.items():
            if not v:continue
            for (w,a,b),f in hpl(wrd[:i]+wrd[i+1:]).items():out[(k,)+w,a,b]+=v*f
    return {k:v for k,v in out.items() if v}

def generate(k):
    terms=defaultdict(Fr)
    h=src[str(k)]
    for i,t in boundary(h['P'],1).items():accum(terms,path(i),t)
    for i,t in boundary(h['P'],0).items():
        for c,v in initial(i).items():terms[(),c]-=t*v
    for i,j,v in h['Q']:
        fac=unpack(v)
        for (w,c),r in path(i).items():terms[(j,)+w,c]+=r*fac
    out=defaultdict(Fr)
    for (w,(l,m,n)),t in terms.items():
        if not t:continue
        for (word,m2,n2),v in hpl(w).items():
            out[word,l,m+m2,n+n2]+=t*v.numerator/v.denominator
    rows=[]
    print('weight stage',k,'raw',sum(bool(t) for t in terms.values()),'HPL',sum(bool(t) for t in out.values()))
    for (word,l,m,n),q in sorted(out.items()):
        if q:
            assert not word or word[-1]!=0
            rows.append([word,l,m,n,encode(q)])
    return rows

if __name__=='__main__':
    ans=[generate(k) for k in range(3)]
    (ROOT/'results/ps_hpl.json').write_text(json.dumps(ans,default=int,separators=(',',':')))
