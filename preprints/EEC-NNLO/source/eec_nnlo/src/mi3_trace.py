"""CDR coefficients for a specified labelled PG subset. See derivations/mi3.md."""
from itertools import combinations,combinations_with_replacement,product
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
import json
from abrr_wick import pairings
ROOT=Path(__file__).resolve().parents[1]
PFILE=ROOT/'results/mi3_trace.json'
# basis 0,1,2,3,4 = i,k,l,h,j. Four vectors in units Q=1.
# 5= i+j, 6=k+l+h, 7=k+l+h+j, 8=k+j, 9=l+j, 10=h+j
# 11=-2K-j, 12=K-j, 13=K+2j; Lorentz indices 20=photon, 21=g, 22 & 23=internal
V=[[(j,1)] for j in range(5)]+[[(j,1) for j in t] for t in [(0,4),(1,2,3),(1,2,3,4),(1,4),(2,4),(3,4)]]+[
    [(2,-2),(3,-2),(4,-1)],[(2,1),(3,1),(4,-1)],[(2,1),(3,1),(4,2)]]
X,H,G=22,20,21
# order: first and second quark line, gluon vector if external to traces, sign, denominator
DIA={
 'A2': ((G,5,H,6,X),(X,),None,-1,'Rms'),
 'A3': ((H,7,G,6,X),(X,),None,+1,'Qms'),
 'B3': ((H,7,X,8,G),(X,),None,+1,'Qks'),
 'SL': ((H,7,X),(G,9,X),None,-1,'Qlt'),
 'SR': ((H,7,X),(X,10,G),None,+1,'Qht'),
 'T1': ((H,7,X),(X,),11,-1,'Qst'),
 'T2': ((H,7,12),(G,),None,-1,'Qst'),
 'T3': ((H,7,G),(13,),None,-1,'Qst')}
# R=sij, m=sklh, s=slh, Q=1-x_i, k,l,h=sjk,sjl,sjh, t=sjlh
PAIRS=list(combinations(range(5),2))
@lru_cache(None)
def dotmul(i,j):
    out=Counter()
    for a,sa in V[i]:
        for b,sb in V[j]:
            if a!=b:out[PAIRS.index(tuple(sorted((a,b))))]+=sa*sb
    return out
@lru_cache(None)
def expand(word):
    out=Counter({():1})
    for i,j in word:
        tmp=Counter()
        for k,n in dotmul(i,j).items():
            for old,m in out.items():
                tmp[tuple(sorted(old+(k,)))]+=n*m
        out=tmp
    return out

@lru_cache(None)
def trace(word):
    # Tr gamma string, stripped 4.
    out=Counter()
    for s,ps in pairings(tuple(range(len(word)))):
        a=tuple(sorted(tuple(sorted((word[i],word[j]))) for i,j in ps))
        out[a]+=s
    return {a:s for a,s in out.items() if s}
def raw(a,b):
    pu,qu,e,s,d=DIA[a];pv,qv,f,t,h=DIA[b]
    def adj(u):return tuple(23 if x==22 else x for x in u[::-1])
    P=trace((0,)+pu+(1,)+adj(pv));L=trace((2,)+qu+(3,)+adj(qv))
    basis=Counter()
    for u,i in P.items():
        for v,j in L.items():
            edges=list(u+v)
            if e is not None:edges.append((e,G))
            if f is not None:edges.append((f,G))
            power=0
            for k in (20,21,22,23):
                le=[p for p in edges if k in p]
                if not le:continue
                for p in le:edges.remove(p)
                if len(le)==1:
                    assert le[0]==(k,k)
                    power+=1
                else:
                    assert len(le)==2
                    edges.append(tuple(sorted(sum(p)-k for p in le)))
            assert len(edges)==4
            basis[power,tuple(sorted(edges))]+=i*j
    out=Counter()
    for (power,edges),m in basis.items():
        if m:
            for q,n in expand(edges).items():out[power,q]+=n*m*s*t
    return {k:c for k,c in out.items() if c}
def generate():
    out={}
    for a,b in combinations_with_replacement(DIA,2):
        tab=raw(a,b)
        out[a+'_'+b]=[[p,v,m] for (p,v),m in sorted(tab.items())]
    return out
def load():
    return json.loads(PFILE.read_text())['pairs']
def write():
    obj=generate()
    print(len(obj),sum(map(len,obj.values())))
    PFILE.write_text(json.dumps(dict(dimension='D=4-2 epsilon',labels='i k l h j',dots=PAIRS,diagrams=DIA,
                                    description='Dpower, four s_ab indices into dots, integer coefficient. No propagators or interference factor included.',
                                    pairs=obj),separators=(',',':'))+'\n')
if __name__=='__main__':write()
