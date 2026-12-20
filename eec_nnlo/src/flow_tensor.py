"""Restore all K.n contributions for a Ward-shifted spacelike analyzing vector.
No projection n.K=0 or n.n=-1 in the resulting tensor.
"""
import abrr_wick as wick
from itertools import combinations_with_replacement
from collections import Counter
from functools import lru_cache
from pathlib import Path
import numpy as np, json
TAU=tuple(combinations_with_replacement(range(4),2))
ROOT=Path(__file__).resolve().parents[1]
CACHE=ROOT/'results/flow_tensor.json'
def build():
    # Reuse only the pairings and contracted-Dirac trace machinery. For Born
    # eliminate gluon 9 and contract the photon at label 8 only.
    def borncontract(word,mode):
        out=Counter()
        for sign,pairs in wick.pairings(tuple(range(8))):
            edges=[(word[i],word[j]) for i,j in pairs]
            val=-sign*(1 if mode else -1)  # photon -g
            for k in ([8] if mode else [8,10]):
                paths=[e for e in edges if k in e]
                for e in paths:edges.remove(e)
                if len(paths)==1:val*=4
                else:edges.append(tuple(sum(e)-k for e in paths))
            out[tuple(sorted(tuple(sorted(e)) for e in edges))]+=4*val
        return out
    @lru_cache(None)
    def expand(edges):
        acc=Counter({((),()):1})
        for i,j in edges:
            if i==10: acc=Counter({k:-v for k,v in acc.items()})
            elif j==10:
                out=Counter()
                for (x,y),c in acc.items():
                    for h in wick.V[i]:out[x,tuple(sorted(y+(h,)))]+=c
                acc=out
            else:
                out=Counter()
                for a in wick.V[i]:
                    for b in wick.V[j]:
                        if a==b and a!=3:continue
                        k=wick.BASIS.index(tuple(sorted((a,b))))
                        for (x,y),c in acc.items():out[tuple(sorted(x+(k,))),y]+=c
                acc=out
        return acc
    data={}
    for name,diags in [('B',[((10,3,8),(3,),1),((8,6,10),(6,),-1)]),('P',list(wick.vertices()))]:
        result=Counter()
        for i,j in combinations_with_replacement(range(len(diags)),2):
            a,b,h=diags[i];u,v,l=diags[j]
            word=(0,)+a+(1,)+u[::-1]
            den=tuple(sorted(b+v))
            for mode in (0,1):
                if name=='P':
                    edgeset=Counter()
                    for (loops,edges),m in wick.contract(word,mode).items():edgeset[edges]+=4**loops*m
                else:edgeset=borncontract(word,mode)
                for edges,m in edgeset.items():
                    if m==0:continue
                    factor=m*h*l*(1 if i==j else 2)
                    for (x,t),c in expand(edges).items():
                        col=0 if mode==0 else (1 if not t else 2+TAU.index(t))
                        result[den,col,x]+=factor*c
        data[name]=[[*k,v] for k,v in sorted(result.items()) if v]
    CACHE.write_text(json.dumps(data,separators=(',',':'))+'\n')
    return data
@lru_cache(None)
def table(name):
    terms=(json.loads(CACHE.read_text()) if CACHE.exists() else build())[name]
    den=sorted({tuple(x[0]) for x in terms})
    mon=sorted({tuple(x[2]) for x in terms})
    mat=np.zeros((len(den),12,len(mon)))
    for d,i,r,m in terms:mat[den.index(tuple(d)),i,mon.index(tuple(r))]+=m
    return np.array(den),np.array([list(k)+[7]*(3-len(k)) for k in mon]),mat.reshape(-1,len(mon))

def contracted(name,raw,H,nn):
    # raw Minkowski dots a.b, a.g, b.g, a.K, b.K, g.K, u, 1.
    ab,x,y,a,b,c,u,U=raw
    prop=np.array([U,U,2*x,2*a+u,2*(x+a+c)+u,2*y,2*b+u,2*(y+b+c)+u])
    d,m,M=table(name)
    w=1/(prop[d[:,0]]*prop[d[:,1]])
    if name=='P':w=w/(prop[d[:,2]]*prop[d[:,3]])
    num=raw[m[:,0]]*raw[m[:,1]]*raw[m[:,2]]
    t=np.einsum('ij,ikj->kj',w,(M@num).reshape(len(d),12,-1))
    return t[0],t[1]*nn+sum(t[2+k]*H[i]*H[j] for k,(i,j) in enumerate(TAU))
if __name__=='__main__':
    data=build()
    print({k:len(v) for k,v in data.items()})
