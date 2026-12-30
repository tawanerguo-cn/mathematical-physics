"""Exact pointwise comparison of two box-to-triangle maps before taking periods."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rnags00_form import *
from math import prod
def sample(S,D,point):
    p=[sum(Q(c)*prod(x**int(e)for x,e in zip(point,u)if e)for u,c in f)for f in Set(D).keys]
    a=Mat(8,2)
    @lru_cache(None)
    def ip(i,n):return p[i]**n
    for k,m in S.items():a+=m*prod(ip(i,n)for i,n in enumerate(k)if n)
    return a
def test():
    M,E=list(groups())[70]
    T=cached(M,E,70)
    log=[]
    for c,n,slice_ in ((4,0,None),(2,0,60)):
        selected=[(k,v)for k,v in T.items()if k[0]==c and (c==4 or k[1][0]==-2)]
        block=dict(selected[:slice_])
        Y=parent(M,block,n)
        rank=cap_for(c,n)
        report('source',c,n,len(block))
        D,A=packbeta(Y,0,rank)
        C,B=packed(Y,0,rank)
        assert C==D
        pts=[tuple(Q(2+j+i,5+2*i)for i in range(5))for j in (0,1)]
        for v in pts:
            x=sample(A,D,v)
            y=sample(B,C,v)
            assert x==y,(x,y)
        log.append([c,n,len(block),rank,len(A),len(B),16*len(pts)])
        report('equal',log[-1])
    atomic(results/'v20rnags00_form_check.json',dict(columns=['colour','n','input','degree','direct','physical','equalities'],values=log))
if __name__=='__main__':test()

