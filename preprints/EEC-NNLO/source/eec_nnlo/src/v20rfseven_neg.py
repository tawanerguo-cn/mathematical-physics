"""Simple pole in x2=w2+L2 integrated at fixed q=x+L2.
The two periods are 1 and H=2F1(1,2b;1+2b;q/(q+r))-1.
"""
from v20rfseven_leaf import *
from v20rfbeam_extra_base import make_input,split,orientation
from copy import copy
@lru_cache(None)
def moment(a,h):
    t=defaultdict(Rat)
    for j in range(h):t[h-j,j,0,0]+=(-1)**j*beta_shift(a,h-1-j)
    sg=(-1)**h
    t[-a,h,a,0]+=one*Q(sg,2)
    t[-a,h,a,1]+=one*Q(sg,2)
    for j in (range(a+1)if a>=0 else range(a+1,0)):
        v=one/2 if j==0 else b/(j+2*b)
        t[j-a,h,a-j,0]+=v*(-sg if a>=0 else sg)
    return [(k,v)for k,v in t.items()if v]
def first(X):
    R=Chart((0,1),(13,));Q0=Chart((1,),(13,))
    E=R.expression(X)
    K=R.R.K
    x,y,r,s=ring().gens()[:4];m=ring().gens()[7]
    a,h,u=(K.lookup[fkey(t)]for t in (x,m,r+m))
    U=copy(Q0.R)
    U.D={**U.D,fkey(x+r):Mat([[1]])}
    U.K=V=Set(U.D);U.axis=[V.lookup.get(fkey(t))for t in U.g]
    ix,ir,ixr=(V.lookup[fkey(t)]for t in (x,r,x+r))
    fixed=[]
    for i,f in enumerate(K.keys):
        if i in (h,u):assert not R.R.D[f];continue
        P=pp(f)
        if i!=a:assert P.derivative(0)==P.derivative(7)
        w=fkey(ring().from_dict({t:v for t,v in f if not t[7]}))
        fixed.append((i,V.lookup[w]))
    T=[defaultdict(Rat),defaultdict(Rat)];count=0
    for k,w in E.items():
        if k[u]!=-1:continue
        count+=1
        q=[0]*V.n
        for i,j in fixed:q[j]+=k[i]
        for (dx,dr,df,c),z in moment(k[a],k[h]):
            l=q[:];l[ix]+=dx;l[ir]+=dr;l[ixr]+=df
            T[c][tuple(l)]+=z*w
    X0=T[0].keys()|T[1].keys()
    for G in T:
        for k in X0-G.keys():G[k]=Rat([])
    D,F=U.lean(T[0]);D1,G=U.lean(T[1]);assert D1==D
    P={f:eye(2)*int(g[0,0])for f,g in D.items()}
    P[fkey(x+r)]=Mat([[0,0],[2,2]])
    P[fkey(x)]+=Mat([[0,0],[0,-2]])
    P[fkey(r)]+=Mat([[0,0],[-2,0]])
    return P,(F,G),tuple(sorted(U.vars)),count
def get_input(c):
    V=orientation(split()[1])['01_13'][c]
    return first(make_input(V))
def orders(D,var):
    return [q for q in paths(D,var)if 0 in q[1]and(2 not in q[1]or q[1].index(0)<q[1].index(2))]
if __name__=='__main__':
    for c in [int(x)for x in sys.argv[1:]]or [0,1,2]:
        D,(F,G),var,w=get_input(c)
        V=orders(D,var)
        print(c,w,len(F),len(G),V[:3],flush=True)
        if V:print(check(D,{**F,**G},V[0][1]))
