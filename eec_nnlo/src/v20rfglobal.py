"""Finite masks for arbitrary powers of the four-parton cluster."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import json
from v20rfour import base_rows,results
from v20jetr import make,ring,fkey,getset,pp,deg,split,reduce1,order

def support():
    tab=Counter();physical=Counter()
    for j,I,J,P in base_rows():
        for c,k,x,d,n,q in P:
            p=tuple(i for i,t in enumerate(d) if t<0)
            tab[tuple(sorted(set(I)-{15})),p,tuple(sorted(set(J)))] += 1
            physical[I,p,tuple(sorted(set(J)))] += 1
    return tab,physical

def larger(key):
    return tuple(frozenset(x)for x in key)
def maximal(T):
    return [k for k in sorted(T) if not any(k!=h and
            all(x<=y for x,y in zip(larger(k),larger(h))) for h in T)]
def data(key):
    I,p,J=key
    x=ring().gens()
    U,F,_=make(I+(15,),p)
    w=[sum(x[i]for i in range(4)if j>>i&1) for j in (15,)+J]
    return getset([U,F,*w]),tuple(range(4+len(I)))+tuple(7+i for i in p)

def display(K):
    return [str(pp(k))for k in sorted(K)]
def write():
    T,physical=support()
    Z=maximal(T)
    print(len(T),sum(T.values()),len(Z),flush=True)
    dest=results/'v20rfglobal_masks.json'
    dest.write_text(json.dumps(dict(support=[[*k,v]for k,v in sorted(T.items())],
                                    physical=[[*k,v]for k,v in sorted(physical.items())],maximal=Z),separators=(',',':'))+'\n',encoding='utf8')
def read():
    T=json.loads((results/'v20rfglobal_masks.json').read_text(encoding='utf8'))
    return [tuple(map(tuple,k))for k in T['maximal']]
if __name__=='__main__':
    write()
    for k in read():
        K,J=data(k)
        print(k,len(K),[j for j in J if all(deg(f)[j]<=1 for f in K)],flush=True)
