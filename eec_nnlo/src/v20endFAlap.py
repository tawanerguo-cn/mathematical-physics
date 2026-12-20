"""Common-pair gauge. Schwinger determinant of the three angular vectors."""
from v20endFAtpath import lap
from v20stage import *

def stages1(k,path=(5,6,4,0,1,2,3),N=4):
    F=lap(k)
    x,y,r,s,e,m,d=ring().gens()[:7]
    X=x*(1+s)if k&1 else x
    Y=y*(1+r)if k&2 else y
    D={}
    for g,n in [(X,2),(Y,2),(r,0),(s,0),(e,2),(m,3),(d,0),*zip(F,(-1,-2,-8))]:
        add(D,g,eye(1)*n)
    Z=MZV(N)
    C=Z.base
    levels=[]
    for i,j in enumerate(path):
        bad=[str(pp(q))for q in D if deg(q)[j]>1]
        if bad:
            print('bad',j,len(bad),bad[:1])
            break
        L=Stage(D,path[i:])
        print(j,L.n,L.s,L.r0,L.r1,L.flags,flush=True)
        if L.dim>300:break
        D,C=L.advance(C,Z)
        if j in (4,0,1):print([(str(pp(q)),a.rank()) for q,a in D.items()if len(q)>1],flush=True)
        levels.append(L)
    return levels
if __name__=='__main__':stages1(3)
