"""Greedy exact numerator identities with integer-packed support.
Only accept a change if it reduces the number of nonzero rational rows.
"""
from v20rhard_compact import shifts
from v20rayform import Set
from collections import defaultdict
def reduce0(A,D,show=False):
    if len(A)<8000:return A
    K=Set(D);B=16;N=K.n;mask=(1<<B)-1
    base=sum(1<<(B*j+B-1)for j in range(N))
    def code(v):return sum(i<<(B*j)for j,i in enumerate(v))
    def decode(p):
        x=tuple(int(a)-32768 for a in memoryview(p.to_bytes(2*N,'little')).cast('H'))
        assert max(map(abs,x))<1000
        return x
    T={base+code(e):v for e,v in A.items()if v}
    for j,((p,u),(q,v)) in shifts(K.keys):
        if p!=1 or q!=1:continue
        assert u[j]==v[j]==-1
        x,y=code(u),code(v)
        groups=defaultdict(dict)
        for k,w in T.items():groups[(k>>(j*B))&mask][k]=w
        low=min(groups);high=max(groups)
        if high==low:continue
        left=len(T);limit=left+min(left//4,18000)
        for i in range(high,low,-1):
            L=groups.pop(i,{})
            H=groups[i-1]
            left-=len(L)+len(H)
            for k,w in L.items():
                for h in (k+x,k+y):
                    if h in H:
                        z=H[h]+w
                        if z:H[h]=z
                        else:del H[h]
                    else:H[h]=w
            left+=len(H)
            if left>limit:break
        else:
            if len(groups[low])<len(T):
                T=groups[low]
                if show:print('fold',j,len(T),flush=True)
    if len(T)>=len(A):return A
    return {decode(k):w for k,w in T.items()}
