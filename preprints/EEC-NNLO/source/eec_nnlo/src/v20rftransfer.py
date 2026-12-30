"""Integer ray transport with endpoint jets kept as extra nodes."""
from v20rthree_native import driver,seq,denom,encode_matrix,integer
import v20rhard_fast as F
import io
from math import lcm
from v20rayform import eye,power
from functools import lru_cache
def instructions(R,N,tasks):
    L=R.L
    plans={}
    pending=set(tasks)
    Wset=set();I=eye(L.n)
    while pending:
        i,n=max(pending,key=lambda t:abs(t[1]+1))
        pending.remove((i,n))
        m=n+1
        if not m:
            P=R.E[i]
            plans[i,n]=(0,None,[(None,0,R.one[1],P)] if P else [])
            continue
        out=[]
        if i:
            c,v=F.power(R.delta[0,i],m)
            P=R.H0*(-c)
            if P:
                out.append((None,0,v,P))
        else:
            e=int(n>=0)
            if (L.r1 if e else L.r0):
                label=(e,abs(m),0)
                Wset.add(label)
                out.append((label,0,R.one[1],I if e else -I))
        for j,U in enumerate(L.M):
            if i==j or not U:
                continue
            d=[0]*R.s
            d[i]=m
            d[j]=-1
            for a,u,(c,r)in R.frac(tuple(d)):
                if (a,u)==(i,n):
                    assert m>0 and c==1 and not any(r)
                    continue
                assert abs(u+1)<abs(m) and (a,u)not in plans
                out.append(((a,u),0,r,U*(-c)))
                pending.add((a,u))
        W=L.right if n>=0 else L.M[i]
        plans[i,n]=(m,W,out)
    # The row entering (e,d,r) already contains b^r.
    while Wset:
        e,d,r=max(Wset,key=lambda t:(t[1],-t[2],t[0]))
        Wset.remove((e,d,r))
        X=-L.right if e else L.left
        H=R.H1 if e else R.H0
        out=[]
        if not d:
            P=X**r*H
            if P:out.append((None,0,R.one[1],P))
            plans[e,d,r]=(0,None,out)
            continue
        if r+1<min(N+1,L.r1 if e else L.r0):
            idx=(e,d,r+1)
            out.append((idx,0,R.one[1],-I))
            Wset.add(idx)
        for j in range(1,L.s):
            if not L.M[j]:continue
            for k in range(1,d+1):
                q,y=power(R.delta[j,0],k if e else -k)
                idx=(e,d-k,r)
                assert idx not in plans
                out.append((idx,0,y,-q*L.M[j]))
                Wset.add(idx)
        plans[e,d,r]=(d,-X,out)
    T=M=E=1
    for m,W,out in plans.values():
        if m:
            M=lcm(M,abs(m))
            T=lcm(T,denom(W),*(denom(Y)for t,_,_,Y in out if t is not None))
        E=lcm(E,*(denom(Y)for t,_,_,Y in out if t is None))
    ids={v:i for i,v in enumerate(plans)}
    ids[None]=len(plans)
    text=[]
    for m,W,out in plans.values():
        text.append(seq([M//m if m else 0,len(out),encode_matrix(W,T)]))
        for t,j,v,P in out:
            fac=T if t is not None else T*E if m else E
            text.append(seq([ids[t],j,*v,encode_matrix(P,fac)]))
    return text,ids,integer(M*T),E

def block(R,N,nc,tab,split,folds,plan0=None):
    rules={}
    records=[]
    for k,M in tab.items():
        active=tuple(k[i] if i is not None else 0 for i in R.act)
        code=rules.setdefault(active,len(rules))
        y=[0]*R.y.n
        for j,r in R.hold:
            y[r]=k[j]
        records.append(seq([code,*y,*M.entries()]))
    sets=[split(k)for k in rules]
    subs={(i,n)for q in sets for i,n,c,v in q}
    if not subs:
        return {},0
    plan,ids,H,D=plan0 or instructions(R,N,subs)
    L=R.L
    m=R.y.n
    K=L.E.ncols()
    header=seq([N+1,nc,L.n,K,m,len(ids)-1,len(rules),len(tab),H])
    initial=[seq([len(r),*(j for i,n,c,v in r for j in (ids[i,n],integer(c),*v))]) for r in sets]
    src="\n".join([header,*initial,*plan,*folds,*records])+"\n"
    del records,initial,plan,sets
    out=driver()(src.encode("ascii"))
    del src
    if out.startswith(b"error "):
        if b"dense" in out and len(tab)>1:
            rows=list(tab.items());p=len(rows)//2
            B,h=block(R,N,nc,dict(rows[:p]),split,folds,plan0)
            C,g=block(R,N,nc,dict(rows[p:]),split,folds,plan0)
            for k,A in C.items():
                F.add0(B,k,A)
            return B,max(g,h)
        raise ArithmeticError(out)
    data=io.BytesIO(out)
    del out
    first=data.readline()
    common,peak=map(int,first.split())
    den=[common*D*H**t for t in range(N+1) for i in range(nc*K)]
    B={}
    z=F.Q(0)
    for line in data:
        arr=line.split()
        key=tuple(map(int,arr[:m]))
        nums=[F.Q(int(x),d) if x!=b"0" else z for x,d in zip(arr[m:],den,strict=True)]
        B[key]=F.Mat(nc*(N+1),K,nums)
    return B,peak
