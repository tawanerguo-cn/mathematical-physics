"""Five positive rays with angular and fraction transport kept separate."""
from v20endFAang import *
from v20rayform import Reduction,Set,acc,plus,power,iszero,Mat
from time import perf_counter
import json

@lru_cache(None)
def shift(m):
    return Mat([[int(i==j+m)for j in range(cap)]for i in range(cap)])
def fast(tab,L,report=False):
    """Forward IBP as in v20jetdbl_fast, with a weight-eight Taylor table."""
    R=Reduction(L,cap-1)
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
            d=[0]*R.s
            d[i]=m
            d[j]-=1
            for a,u,(c,r)in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert m>0 and c==1 and not any(r)
                    continue
                assert abs(u+1)<abs(m)
                acc(mons,(a,u,r),-c*L.M[j])
        W=L.right if n>=0 else L.M[i]
        decay=Q(-1,m)
        for v,y in tasks.pop((i,n)).items():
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
        for v,x in group.items():acc(out,v,x*R.E[i])
    R.frac.cache_clear()
    R.ends.cache_clear()
    R.red.cache_clear()
    return {v:y for v,y in out.items()if not iszero(y)}

@lru_cache(None)
def layers(external=False,weight=8):
    Z=MZV(weight)
    D,C=start(Z)
    F=factors()
    if not external:D.pop(fkey(F[13]))
    # First ray is purely angular. The spectator letters are passive in x.
    L0=Stage(D,(0,4,2,3,1))
    A,C=L0.advance(C,Z)
    # Extract pure C dependence of the angular system.
    I=eye(L0.out.nrows())
    EE={}
    for i,(f,d) in enumerate(zip(F,(2,-4,3,0,0,0,-1,2,0,0,1,-2,1,0,0,-8,1))):
        if i in (0,1,4,5) or (not external and i==13):continue
        add(EE,f,eye(1)*d)
    add(EE,1+2*F[2],zero(1))
    assert set(EE)==set(A)
    angD={}
    for k,v in A.items():
        x=v-I*EE[k][0,0]
        if x:angD[k]=x
    path=(4,2,3,1)
    L=[L0]
    B=Z.base
    for j in range(3):
        P=Stage(EE,path[j:])
        EE,B=P.advance(B,Z)
        L.append(P)
    return Z,L,angD,C,EE,B

def table0(R,L):
    K=Set(L.D)
    ix=[K.lookup.get(fkey(f))for f in factors()]
    W={}
    for (j,key),row in R.items():
        d=[0]*K.n
        for k,e in zip(ix,key):
            if e:d[k]+=e
        a=tuple(d)
        if a not in W:W[a]=Mat(cap,4)
        assert row.prec>=cap
        for i,c in enumerate(row.coeffs()[:cap]):
            if c:W[a][i,j]+=c
    return W

def red1(index=61,color=4,log=True):
    tic=perf_counter()
    Z,L,angD,C,EE,B=layers(index%1000==62)
    R,count=initial_rows(index,color)
    W=table0(R,L[0])
    if log:print(index,color,'initial',count,len(R),len(W),round(perf_counter()-tic,2),flush=True)
    del R
    T=fast(W,L[0],log)
    del W
    if log:print('angular',len(T),C.nrows(),round(perf_counter()-tic,2),flush=True)
    output=[]
    for j in range(C.nrows()):
        U={}
        for k,v in T.items():
            col=Mat([[v[i,j]]for i in range(cap)])
            if col:U[k]=col
        sizes=[len(U)]
        if not U:continue
        for l in L[1:]:
            U=fast(U,l,False)
            sizes.append(len(U))
        if log:print(index,color,j,sizes,round(perf_counter()-tic,2),flush=True)
        for k,M in U.items():
            for i,row in enumerate(M.tolist()):
                for r,c in enumerate(row):
                    if c:output.append([j,list(k),i,r,str(c)])
    if log:print('final',len(output),Counter(r[2]for r in output),flush=True)
    data=dict(index=index,color=color,records=count,rows=output)
    (results/f'v20endFAred_{index}_{color}.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf-8')
    return data
if __name__=='__main__':
    import sys
    for idx in map(int,sys.argv[1:]):red1(idx)
