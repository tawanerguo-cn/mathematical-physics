"""Verify exact derivatives of rational test functions on both sparse rays."""
from v20endFAhor import *
def derivative(L,i,root,h,m):
    # g=t^m (t-r_root)^h goes to zero at both endpoints, m>0 and m+h<0.
    E=[0]*len(L.keys)
    E[L.pos[root]]=h
    E[L.pos[0]]=m
    W=[]
    def add(E,i,k,v):
        W.append([i,E[:],[[[0,0,k],str(v)]]])
    for j,c in [(root,h),(0,m)]:
        e=E.copy()
        e[L.pos[j]]-=1
        if not isinstance(L,Horizontal):
            a=L.lead[j]
            c*=a[0]
            for p,k in L.passive:e[p]+=a[1][k]
        add(e,i,0,c)
    for j,M in enumerate(L.M):
        e=E.copy()
        e[L.pos[j]]-=1
        fac=Q(1)
        if isinstance(L,Horizontal):pass
        else:
            a=L.lead[j]
            fac=a[0]
            for p,k in L.passive:e[p]+=a[1][k]
        for idx,c in M[i]:add(e,idx,1,c*fac)
    A=L.apart({'rows':W})
    B=L.reduce(A)
    return B

if __name__=='__main__':
    L=Vertical(0,False)
    H=Horizontal(L)
    for M in (L,H):
        for i in (0,25):
            for j in range(1,M.s):
                B=derivative(M,i,j,-3,2)
                print(M.n,i,j,summary(B),flush=True)
                if B:
                    k=next(iter(B))
                    print(k,B[k][0],str(next(iter(B[k][1].values())))[:100])
                    raise AssertionError(B.keys())
