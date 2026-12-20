"""Full Newton fan of the balanced RV face and its chi poles."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20fan import dd
from v20input import results,getlines,edges,colors
from itertools import combinations,product
from functools import cache
from collections import Counter,defaultdict
from fractions import Fraction
import numpy as np
import json,time
from flint import fmpz_mat
masks=(3,5,9,6,10,12,7,11,13,14,15)
def geometry(M,chart):
    n=len(M);H=np.eye(n+2,dtype=np.int64)
    Z=np.zeros(n+2,dtype=np.int64)
    a,c,u=chart
    X,Y,T=(h if l==0 else Z for h,l in zip(H[:3],chart))
    A,B,V=(h if l==1 else Z for h,l in zip(H[:3],chart))
    m={3:[A+B],5:[A+Y+V],9:[A+Y+T],6:[X+B+T],10:[X+B+V],12:[X+Y],
       7:[A+V,B+T],11:[A+T,B+V],13:[Y],14:[X],15:[Z]}
    U=[Z,*H[3:]]
    F=[U[i]+U[j]+d for i,j in combinations(range(n),2)
       if (k:=M[i]^M[j]).bit_count()>1 for d in m[k]]
    return H,U,F,m,X+Y+2*A+2*B+T+V,X+Y+3*A+3*B+T+V

@cache
def chartfan(M,chart):
    H,U,F,m,Q,K=geometry(M,chart)
    p=[np.unique(v,axis=0)for v in (U,F,m[7],m[11])]
    eye=np.eye(len(p),dtype=np.int64)
    rows=np.vstack([np.c_[P,np.tile(eye[i],(len(P),1))]for i,P in enumerate(p)]+[
        np.c_[H[:3],np.zeros((3,len(p)),dtype=np.int64)]])
    W=dd(rows);n=H.shape[0]
    W=W[np.any(W[:,:n],axis=1)]
    R=W[:,:n]
    data=[R@P.T for P in p]
    assert np.array_equal(W[:,n:],-np.stack([t.min(1)for t in data],axis=1))
    v=R@np.array(U).T
    v-=np.min(v,axis=1,keepdims=True)
    F0=data[1].min(1)-2*data[0].min(1)
    rhs=R@Q
    base=R@K+v.sum(1)-(len(M)-2)*F0
    rates=np.stack([(R@np.array(m[k]).T).min(1)for k in masks],axis=1)
    out=[]
    for i in range(len(R)):
        if not rhs[i]:continue
        chi=Fraction(-int(F0[i]),int(rhs[i]))
        out.append((str(chi),tuple(map(int,R[i,:3])),tuple(map(int,v[i])),int(F0[i]),
                    int(base[i]),tuple(map(int,rates[i]))))
    return tuple(out)
def inventory():
    rows=[];all0=Counter();leading=Counter();new=Counter()
    start=time.monotonic()
    for i,(e,M,_)in enumerate(getlines('RV')):
        M=tuple(M)
        seen=set()
        for chart in product((0,1),repeat=3):
            for chi,r,w,f,K,rates in chartfan(M,chart):
                bound=K-sum(rates[masks.index(j)]for j in e)
                coord=tuple(q*(1-2*j)for q,j in zip(r,chart))
                key=chi,coord,w,f,bound,rates[:6]
                if key in seen:continue
                seen.add(key)
                all0[chi]+=1
                if bound>0:continue
                leading[chi]+=1
                if chi not in ('-1','0')and (chi!='-2'or coord[:2]!=(0,0)):new[chi,coord,bound]+=1
                rows.append((i,*key))
    print('all',all0,'leading',leading,'risky',new,flush=True)
    print('time',time.monotonic()-start,'kg',len(rows))
    out=dict(all=all0,candidate=leading,extra=[[*k,v]for k,v in new.items()],rows=rows)
    (results/'v20backr1s_chi.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':inventory()

