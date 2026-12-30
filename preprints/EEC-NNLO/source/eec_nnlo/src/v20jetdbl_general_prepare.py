"""Fast terminal recurrence applied on the left, avoiding a large identity and endpoint matrices."""
from v20last import *
from v20raypush import jump
from pathlib import Path
import gzip,json,time
from types import SimpleNamespace
from v20star import Star
root=Path(__file__).resolve().parents[1]
def _value(f):return Q(sum(f.coeffs()))if f else Q(0)
def roots(L):
    if hasattr(L,'root_values'):return L.root_values
    return tuple(-_value(b)/_value(a)for a,b in L.F)
def advance_row(V,m,M):
    cap=V.nrows()
    F=V*Q(1,m);T=F
    for j in range(cap-1):
        T=(jump(1,cap)*T*M)*Q(-1,m)
        if iszero(T):break
        F=F+T
    return F

def terminal(tab,L,report=False):
    cap=next(iter(tab.values())).nrows()
    K=Set(L.D);ix=[K.lookup.get(f)for f in L.keys]
    rs=roots(L);aa=[_value(a)for a,b in L.F]
    assert len(set(rs))==L.s and rs[0]==0
    def shift1(V):return jump(1,cap)*V
    @lru_cache(None)
    def split1(d):
        inv=[i for i,n in enumerate(d)if n<0]
        pos=[i for i,n in enumerate(d)if n>0]
        if len(inv)+len(pos)<=1 and(not pos or pos[0]==0):
            i=inv[0]if inv else 0
            return {(i,d[i]):Q(1)}
        T=defaultdict(Q)
        def add1(u,f=1):
            for k,w in split1(tuple(u)).items():T[k]+=f*w
        u=list(d)
        if len(inv)>=2:
            i,j=inv[:2]
            f=1/(rs[i]-rs[j])
            u[j]+=1;add1(u,f)
            u[j]-=1;u[i]+=1;add1(u,-f)
        else:
            j=inv[0]if inv else 0
            i=next(i for i in pos if i!=j)
            u[i]-=1;add1(u,rs[j]-rs[i])
            u[j]+=1;add1(u)
        return {k:v for k,v in T.items()if v}
    work={};ends={}
    for h,V in tab.items():
        d=tuple(h[j]if j is not None else 0 for j in ix)
        c=prod(a**n for a,n in zip(aa,d))
        for key,z in split1(d).items():acc(work,key,V*(c*z))
    if report:print('terminal poles',len(work),flush=True)
    while True:
        other=[(i,n)for i,n in work if n!=-1]
        if not other:break
        i,n=max(other,key=lambda z:abs(z[1]+1))
        m=n+1;R=work.pop((i,n))
        G=advance_row(shift1(R),m,L.right if n>=0 else L.M[i])
        if iszero(G):continue
        if i:acc(ends,(False,0,0),G*(-(-rs[i])**m))
        elif m<0:acc(ends,(False,-m,0),-G)
        else:acc(ends,(True,m,0),G)
        for j,M in enumerate(L.M):
            if j==i:continue
            d=[0]*L.s;d[i]=m;d[j]=-1
            H=G*M
            for (a,t),w in split1(tuple(d)).items():
                if (a,t)==(i,n):
                    assert m>0 and w==1
                else:acc(work,(a,t),H*(-w))
    rows0=[zero(cap,L.n),zero(cap,L.n)]
    while ends:
        side,d,r=max(ends,key=lambda k:(k[1],-k[2]))
        R=ends.pop((side,d,r));X=-L.right if side else L.left
        if r>=(L.r1 if side else L.r0)or r>=cap:continue
        if d==0:
            for j in range(r):R=R*X
            rows0[side]+=R
            continue
        G=advance_row(R,d,-X)
        acc(ends,(side,d,r+1),-shift1(G))
        for j in range(1,L.s):
            H=shift1(G)*L.M[j]
            for k in range(1,d+1):
                t=-rs[j]**(k if side else -k)
                acc(ends,(side,d-k,r),H*t)
    h0,h1=rows0
    V=[work.get((i,-1),zero(cap,L.n))-h0*L.M[i] for i in range(L.s)]
    if L.r1:V.append(h0+h1)
    return join(*[T.transpose()for T in V]).transpose()

def prepare(key,order,show=False,mode=Star,col=0,raw=None):
    ctx.cap=max(14,ctx.cap)
    N=len(order)+2
    if mode is None:
        D={f:exact(q)for f,q in initial(*key).items()}
        E=Set(D).input(*key,order,col,q=raw)
    else:
        T=mode(*key)
        D,E=T.lean(T.expression(col,raw))
    A=vectors(E,N)
    Z=mzv(N);C=Z.base
    st=time.perf_counter()
    for i,j in enumerate(order):
        if not A:return [sy.S.Zero]*(N+1)
        L=Stage(D,order[i:])
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        if show:print('stage',j,len(A),L.n,L.s,L.r0,L.r1,L.flags,round(time.perf_counter()-st,1),flush=True)
        if i==len(order)-1:break
        D,C=L.advance(C,Z,drop)
        A=forward(A,L,False)
    h=terminal(A,L,show)
    n=next((i for i,r in enumerate(h.tolist())if any(r)),N)
    if show:print('end',L.dim,N-n,'seconds',round(time.perf_counter()-st,1),flush=True)
    return L,C,Z,h,N-n

def pack(M):
    return [M.nrows(),M.ncols(),[[(k,int(f.p),int(f.q))for k,f in enumerate(row)if f]for row in M.tolist()]]
def unpack(z):
    n,m,V=z;A=Mat(n,m)
    for i,row in enumerate(V):
        for k,num,den in row:A[i,k]=Q(num,den)
    return A
def save(path,L,C,Z,h,m):
    d=dict(roots=list(map(str,roots(L))),M=list(map(pack,L.M)),D0=pack(L.D0),D1=pack(L.D1),P1=pack(L.P1),r1=L.r1,
           C=pack(C),h=pack(h),N=Z.N,m=m)
    with gzip.open(path,'wt',encoding='utf8')as f:json.dump(d,f,separators=(',',':'))
def load(path):
    with gzip.open(path,'rt',encoding='utf8')as f:d=json.load(f)
    n=d['C'][0];r=d['r1'];s=len(d['M'])
    L=SimpleNamespace(n=n,s=s,M=list(map(unpack,d['M'])),root_values=tuple(map(Q,d['roots'])),
                      D0=unpack(d['D0']),D1=unpack(d['D1']),P1=unpack(d['P1']),r1=r,q=s+int(r>0),dim=n*(s+int(r>0)))
    return L,unpack(d['C']),mzv(d['N']),unpack(d['h']),d['m']
sample=root/'build/v20jetdbl_general_jr.json.gz'
if __name__=='__main__':
    T=prepare(((13,15),(2,),(6,14)),(4,1,9,3,0),True,mode=Star,col=0)
    save(sample,*T)

