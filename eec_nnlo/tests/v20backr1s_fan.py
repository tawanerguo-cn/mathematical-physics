"""Enumerate the tau^2 Newton faces of each normalized four-body loop."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backm4_chart import matched,relabel
from v20input import results,getlines
from itertools import combinations
from functools import cache
from flint import fmpz_mat,fmpq_mat
from collections import Counter
import json

@cache
def sectors(M):
    n=len(M)
    L=[(tuple(int(i==j)for j in range(n))+(0,),0)for i in range(n)]
    for i,j in combinations(range(n),2):
        m=M[i]^M[j]
        if m.bit_count()<2:continue
        L.append((tuple(int(k==i or k==j)for k in range(n))+(-1,),-int(m in(5,10))))
    out=set()
    for T in combinations(L,n+1):
        A=fmpz_mat([list(v)for v,c in T])
        if not A.det():continue
        b=A.inv()*fmpq_mat([[c]for v,c in T])
        if b[n,0]!=2:continue
        w=tuple(b[j,0]for j in range(n+1))
        if all(sum(x*y for x,y in zip(v,w))>=c for v,c in L):
            assert sorted(w[:-1])==[0]+[1]*(n-1)
            out.add(w.index(0))
    return tuple(sorted(out))

def verify():
    active={(i,tuple(p),c):g for i,r,j,c,p,E,N,edge,g in matched()if c>=0}
    missing=[];seen=set()
    for i,(E,M,rows)in enumerate(getlines('RV')):
        for p in ((0,1,2,3),(0,1,3,2)):
            H=tuple(relabel(p,t)for t in M)
            for c in sectors(H):
                key=(i,p,c)
                seen.add(key)
                if key not in active:
                    missing.append((i,p,c,H,E))
    assert set(active)<=seen
    print('regions',len(seen),'active',len(active),'beyond',len(missing),missing[:3])
    out=dict(all=len(seen),active=len(active),omitted=missing)
    (results/'v20backr1s_fan.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':verify()

