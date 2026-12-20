"""Exact CDR primary-current tensor, obtained from 21 Dirac traces."""
from functools import lru_cache
from collections import Counter,defaultdict
from itertools import permutations,combinations_with_replacement
import json
from abrr_tree import ROOT
import numpy as np
# External p1,p2,g,K. Use raw Minkowski dots Q²=1, K²=s.
BASIS=((0,1),(0,2),(1,2),(0,3),(1,3),(2,3),(3,3))
TAU=tuple(combinations_with_replacement(range(3),2))
# Slash momenta as sums of legs
V=((0,),(1,),(0,2),(0,3),(0,2,3),(1,2),(1,3),(1,2,3))
# External gamma labels 8=photon, 9=gluon, 10=massive link. Negative signs from propagators.
def vertices():
    for G,H in [(9,10),(10,9)]:
        a,b=(2,6) if G==9 else (3,5)
        yield (G,a,H,4,8),(a,4),1
        yield (G,a,8,b,H),(a,b),-1
        yield (8,7,G,b,H),(7,b),1
@lru_cache(None)
def pairings(I):
    if not I:return ((1,()),)
    return tuple(((-1)**(j-1)*sg,((I[0],I[j]),)+p)
                 for j in range(1,len(I)) for sg,p in pairings(I[1:j]+I[j+1:]))
def contract(word,mode):
    # mode=0 computes -g contraction, mode=1 contracts with n n, n^2=-1.
    out=Counter()
    for sign,pairs in pairings(tuple(range(12))):
        edges=[(word[i],word[j]) for i,j in pairs]
        loops=0
        val=sign*(1 if mode else -1)
        for k in range(8,11-mode):
            paths=[e for e in edges if k in e]
            for e in paths:edges.remove(e)
            if len(paths)==1:
                assert paths[0]==(k,k)
                loops+=1
            else:
                assert len(paths)==2
                edges.append(tuple(sum(e)-k for e in paths))
        out[loops,tuple(sorted(tuple(sorted(e)) for e in edges))]+=4*val
    return {k:v for k,v in out.items() if v}
@lru_cache(None)
def expand(edges):
    acc={((),()):1}
    for i,j in edges:
        if i==10:
            assert j==10
            acc={k:-v for k,v in acc.items()}
        elif j==10:
            out=Counter()
            for (x,y),c in acc.items():
                for h in V[i]:
                    if h!=3:out[x,tuple(sorted(y+(h,)))]+=c
            acc=out
        else:
            out=Counter()
            for a in V[i]:
                for b in V[j]:
                    if a==b and a!=3:continue
                    k=BASIS.index(tuple(sorted((a,b))))
                    for (x,y),c in acc.items():out[tuple(sorted(x+(k,))),y]+=c
            acc=out
    return acc
@lru_cache(None)
def generate():
    diagrams=list(vertices())
    poly=Counter()
    for i,j in combinations_with_replacement(range(6),2):
        a,b,h=diagrams[i]
        u,v,l=diagrams[j]
        word=(0,)+a+(1,)+u[::-1]
        den=tuple(sorted(b+v))
        for mode in (0,1):
            for (loops,edges),m in contract(word,mode).items():
                factor=m*h*l*(1 if i==j else 2)
                for (x,t),c in expand(edges).items():
                    col=0 if mode==0 else (1 if not t else 2+TAU.index(t))
                    poly[den,col,loops,x]+=factor*c
    return {k:c for k,c in poly.items() if c}
CACHE=ROOT/'results'/'abrr_tensor.json'
@lru_cache(None)
def load():
    if not CACHE.is_file():return generate()
    record=json.loads(CACHE.read_text())
    return {(tuple(a),b,c,tuple(d)):m for a,b,c,d,m in record['terms']}
@lru_cache(None)
def matrix(D=4):
    if not np.isfinite(D) or D<=2:raise ValueError('D>2')
    P=load()
    den=sorted({v[0] for v in P})
    mon=sorted({v[-1] for v in P})
    mat=np.zeros((len(den),8,len(mon)))
    for (d,j,k,e),c in P.items():mat[den.index(d),j,mon.index(e)]+=c*D**k
    return den,mon,mat
def tensor(p,D=4):
    """p shape (n,4,4): p1,p2,g,K. Return H(-g), H(nn) const and 6 n_i n_j terms."""
    den,mon,mat=matrix(D)
    raw=np.array([(p[:,i]*p[:,j]*[1,-1,-1,-1]).sum(axis=1) for i,j in BASIS])
    a,b,c,h,j,l,s=raw
    propagators=[None,None,2*b,2*h+s,2*(b+h+l)+s,2*c,2*j+s,2*(c+j+l)+s]
    M=np.array([np.prod(raw[list(e)],axis=0) for e in mon])
    B=np.array([1/np.prod([propagators[k] for k in row],axis=0) for row in den])
    out=np.einsum('im,ijk,km->mj',B,mat,M,optimize='greedy')
    return out
if __name__=='__main__':
    P=generate()
    data={'definitions':'[propagator indices, tensor column, D power, dot indices, integer]. Each term divides by the product of the four vector squares.',
          'vectors':V,'external_order':['p1','p2','k','K'],'dot_indices':BASIS,'quadratic_pairs':TAU,
          'columns':'0=H(-g), 1=constant H(nn), 2..7 multiply (n.pi)(n.pj), no extra multiplicity',
          'terms':[[*key,c] for key,c in sorted(P.items())]}
    CACHE.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print(len(P),matrix()[2].shape)
