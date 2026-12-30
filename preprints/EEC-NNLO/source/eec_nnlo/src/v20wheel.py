"""Three angular poles 02,13,23 as independent Gaussian conductances."""
from v20lastpath import *
from itertools import permutations,combinations
@lru_cache(None)
def starpoly(edges):
    g=ring().gens()
    def tree(det):
        value=ring().constant(0)
        for sel in product(range(2),repeat=len(edges)):
            groups={i:{i}for i in range(4)}
            if det:groups[0]=groups[1]={0,1}
            f=1
            for j,b in zip(edges,sel):
                if b:
                    i,k=ang[j]
                    if groups[i]==groups[k]:break
                    T=groups[i]|groups[k]
                    for l in T:groups[l]=T
                    f*=g[7+j]
            else:
                for i in range(4):
                    if i==min(groups[i]):f*=sum(g[j]for j in groups[i])
                value+=f
        return value
    return tree(False),tree(True)
def graphs(P=(0,3,4),I=(13,15),J=(5,)):
    g=ring().gens();x,y,r,s,u=g[:5]
    U,F=starpoly(P)
    def chosen(m):
        v=sum(g[j]for j in range(4)if m>>j&1)
        if 13 in I and m&2:v+=u*y
        if 7 in I and m&8:v+=u*s
        return v
    return (U,F,x+y+r+s,chosen(15),1+u,*map(chosen,J))
def Kgraph(P=(0,3,4),I=(13,15),J=(5,)):
    return getset(graphs(P,I,J))
def tree_order(K,modes):
    S=[]
    for j in modes:
        if any(deg(f)[j]>1 for f in K):continue
        T=reduce1(K,j)
        neg=sum(any(c<0 for u,c in f) for f in T)
        S.append((len(T),j,neg))
    return sorted(S)
