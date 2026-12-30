"""Forward exact pole recurrence. Coalesce equal powers before each degree change."""
from v20rayform import Reduction,acc,plus,power,iszero,Mat
from collections import defaultdict
from functools import lru_cache
from v20jetdbl import cap,Q
from v20jetdbl_run import initial_table,projected,read,Seven,layers,coefficients,perf_counter
@lru_cache(None)
def shift(m):return Mat([[int(i==j+m)for j in range(cap)]for i in range(cap)])

def fast(tab,L,report=False):
    R=Reduction(L,cap-1)
    # Key n is degree for regular monomials and -degree-2 for higher poles.
    tasks=defaultdict(dict)
    out={}
    def push(i,n,v,y):
        acc(tasks[i,n],v,y)
    for d,a in tab.items():
        for i,n,(c,r) in R.split(d):push(i,n,r,a*c)
    if report:print('partial',sum(map(len,tasks.values())),flush=True)
    while True:
        orders=[(n,i)for i,n in tasks if n!=-1]
        if not orders:break
        n,i=max(orders,key=lambda k:abs(k[0]+1))
        m=n+1
        ends={}
        if i:
            assert n<-1
            c,v=power(R.delta[0,i],m)
            acc(ends,(v,0),R.H0*(-c))
        elif n<0:
            for (v,a),P in R.ends(False,-m,0).items():acc(ends,(v,a),-P)
        else:
            for (v,a),P in R.ends(True,m,0).items():acc(ends,(v,a),P)
        mons={}
        for j in range(R.s):
            if i==j or iszero(L.M[j]):continue
            d=[0]*R.s;d[i]=m;d[j]-=1
            for a,u,(c,r)in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert m>0 and c==1 and not any(r)
                    continue
                assert abs(u+1)<abs(m)
                acc(mons,(a,u,r),-c*L.M[j])
        W=L.right if n>=0 else L.M[i]
        decay=Q(-1,m)
        for v,y in tasks.pop((i,n)).items():
            # G=b*Y*(m+b*W)^-1
            G=(shift(1)*y)*Q(1,m)
            if iszero(G):continue
            nx=G
            for _ in range(cap-2):
                nx=(shift(1)*nx*W)*decay
                if iszero(nx):break
                G=G+nx
            for (v0,k),P in ends.items():
                if k<cap and not iszero(P):acc(out,plus(v,v0),shift(k)*G*P)
            for (a,u,r),D in mons.items():push(a,u,plus(v,r),G*D)
    for (i,n),group in tasks.items():
        assert n==-1
        for v,x in group.items():
            acc(out,v,x*R.E[i])
    R.frac.cache_clear();R.ends.cache_clear();R.red.cache_clear()
    return {v:y for v,y in out.items()if not iszero(y)}

def compute(T,id0,tab,Z,report=False):
    W=initial_table(T,id0,tab[0]);t0=perf_counter()
    for i,L in enumerate(tab):
        W=fast(W,L,report)
        if report:print(id0,i,len(W),round(perf_counter()-t0,2),flush=True)
    assert list(W)==[()]
    H=coefficients(W[()],tab[-1].out,Z,Z.N)
    print('numeric',id0,[str(x.evalf(10)if x else 0)for x in H],flush=True)
    return H
if __name__=='__main__':
    Z=Seven();st=layers(Z);T,cnt=projected(read())
    for ID in [(1,(7,),4),(2,(),4),(1,(),4)]:
        H=compute(T,ID,st,Z,True)
        from v20jetdbl import results
        import json
        (results/f'v20jetdbl_part{ID[0]}_{len(ID[1])}.json').write_text(json.dumps(list(map(str,H)))+'\n',encoding='utf8')


