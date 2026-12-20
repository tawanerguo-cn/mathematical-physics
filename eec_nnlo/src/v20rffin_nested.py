"""Resolve nested external energy sums before evaluating the independent leaves."""
if __name__=='__main__':
    from v20rffin_guard import limit
    limit()
from v20rffin import *


def lower(J,x):
    if len(set(J))<2:
        yield J,x,1
        return
    a,b=sorted(set(J))
    assert a&b==a and (b-a).bit_count()==1
    i=(b-a).bit_length()-1
    X=list(x);X[i]-=1
    for m,t in ((b,1),(a,-1)):
        q=list(J);q.remove(m)
        for n,z,c in lower(tuple(q),tuple(X)):yield n,z,c*t


def separate(k,U):
    I,p,J=k
    T=defaultdict(lambda:defaultdict(Q))
    for c,b,x,d,v in U:
        for n,y,t in lower(J,x):
            assert degree(I,n,y)==degree(I,J,x)
            T[n][c,b,y,d]+=v*t
    return [((I,p,n),[(*u,a)for u,a in V.items()if a])for n,V in T.items()]


def two_leaves(k,U,cols):
    I,p,J=k
    assert p==(0,3)
    D,E=forest(k,U,cols)
    if 12 not in J:return parts(D,E,p)
    K=Set(D);x,y,r,s,u,v,t,a,g,z,e,w=ring().gens()
    i=K.lookup.get(fkey(r+a));j=K.lookup.get(fkey(s+e))
    if i is None or j is None:return parts(D,E,p)
    h=K.lookup[fkey(r+a+s+e)]
    T=defaultdict(Poly)
    for mon,c in E.items():
        stack=[mon]
        while stack:
            q=stack.pop()
            if q[i]>=0 or q[j]>=0:T[q]+=c
            else:
                for l in (i,j):
                    m=list(q);m[l]+=1;m[h]-=1
                    stack.append(tuple(m))
    return [v for keep in (False,True)for A in [{q:t for q,t in T.items()if (q[i]<0)==keep and t}]
            if A for v in parts(D,A,p)]


def nested(k,U,cols):
    return 'nested',[(D,E,o)for key,T in separate(k,U)for D,E,o in two_leaves(key,T,cols)]


if __name__=='__main__':run(which=[(0,3)],planner=nested,show=True)
