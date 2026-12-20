"""Collect linearly dependent rational monomials before consecutive integrations."""
from v20rvjet_aweight import *
from collections import defaultdict
def compress(R0,stage):
    # Atomic identities. Each factor is one minus a product of the remaining ones.
    rel=[[(5,(0,3)),(4,(0,2)),(3,(2,)),(1,(0,)),(7,(6,))],
         [(5,(0,3)),(4,(0,2)),(3,(2,)),(1,(0,))],[(2,(0,)),(1,(0,))]][stage]
    for i,adj in rel:
        w=defaultdict(dict);lo={};ha=2 if stage==2 and i==2 else 1
        for k,v in R0.items():
            p,a,g=k
            if v.length():
                w[p[i]][k]=v
                id0=a,g
                lo[id0]=min(lo.get(id0,p[i]),p[i])
        R0={}
        while w:
            j=max(w)
            T=w.pop(j)
            for (p,a,g),v in T.items():
                if not v.length():continue
                if j==lo[a,g]:
                    R0[p,a,g]=v
                else:
                    z=list(p);z[i]-=1
                    addterm(w[j-1],(tuple(z),a,g),v*ha)
                    for k in adj:z[k]+=1
                    addterm(w[j-1],(tuple(z),a,g),-v)
    return R0
def summary(T):
    return len(T),[(min(x),max(x))for x in zip(*(p for p,k,g in T))],min((v.valuation()for v in T.values()),default=-1)
def stage0(E,T):
    t=time.time()
    T=compress(T,0)
    print('input',summary(T),time.time()-t,flush=True)
    Y={}
    for (powers,k,G),v in T.items():
        if not v.length():continue
        for (key,y),w in E.reduce(0,powers[6:],k//4).items():
            idx=key*4+k%4
            addterm(Y,(add(powers[:6],y),idx,G),v*w)
    print('raw',summary(Y),time.time()-t,flush=True)
    Y=compress(Y,1)
    print('compact',summary(Y),time.time()-t,flush=True)
    return Y
if __name__=='__main__':
    E=BoxEuler(0)
    T=stage0(E,weights(1)[0])
    print('keys',len({(p[2:],k)for p,k,g in T}),flush=True)
    for p,k,g in list(T)[:4]:
        print(p,k,len(E.reduce(1,p[2:],k)),flush=True)
