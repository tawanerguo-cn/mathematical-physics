"""Positive star-triangle charts for the three angular propagators."""
from v20raychoose import *
from v20tree import Geometry
from itertools import permutations

def probe(edge=1,J=5):
    x,y,r,s,u,v,t=ring().gens()[:7]
    # 02 as one-leaf whose parent is 0. 3 couples 0 and 1.
    # r the untransmitted mass of leg 2, s the one of leg 3, v,k,l the transfers.
    k,l=ring().gens()[7:9]
    X,Y=x+v+k,y+l
    H=X+Y
    z=H+r+s
    P=X*Y*s+H*k*l
    B=[x,y,r+v,s+k+l,X,Y,H,z,P,z+u*y,u+1]
    if J==5:B+=[x+v+r]
    elif J==13:B+=[x+v+r+s+k+l]
    return B,(0,1,2,3,4,5,7,8)

def test(B,M):
    K=getset(B)
    P=firsts(K,M,False,12000)
    print(P[:1],flush=True)
    if P:return
    def go(K,modes,path):
        if len(path)>=depth:
            return path,K
        found=None
        for j in modes:
            u=next_all(K,j)
            if not u:continue
            F,L=u
            x=go(L,modes-{j},path+(j,))
            if x and (not found or len(x[0])>len(found[0])):found=x
            if x and len(x[0])>=depth:return x
        return found or (path,K)
    depth=7
    v,K=go(K,set(M),())
    print(v,[str(pp(x))for x in K])
if __name__=='__main__':
    for J in (None,5,13):
        test(*probe(J=J))
