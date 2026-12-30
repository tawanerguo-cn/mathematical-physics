"""Normalized double endpoint X=1,t=0 of the balanced face."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1s_chicure import *
from v20input import save_lines
from v20backm4_chart import relabel
def oriented(M,E,r):
    x,y,t=r;a=int(y==-1);v=int(t==-1)^a
    pi=(a,1-a,2+v,3-v)
    F=tuple(relabel(pi,q)for q in M)
    ext=tuple(sorted(relabel(pi,q)for q in E))
    order=tuple(masks.index(relabel(pi,i))for i in masks[:6])
    return ext,F,order
def polynomials(M,r,v,f,depth):
    n=len(v);c=v.index(0)
    # Set the first external scaled variable and beta_c to one.
    C=Ctx.get(tuple('h'+str(j)for j in range(4+n)))
    one=C.constant(1);g=C.gens()
    h,C0,C1,B,*z=g
    # Keep all loop parameters homogeneous.
    k=next(j for j,t in enumerate(r)if t)
    assert abs(r[k])==1
    W=[C0,C1];terms=[]
    for i,t in enumerate(r):
        p=one if i==k else W.pop()
        if t:
            a,b=h**abs(t)*p,one-h**abs(t)*p
            terms.extend((a,b)if t>0 else (b,a))
        else:terms.extend((p,one-p))
    X,A,Y,D,T,V=terms
    m={3:A*D,5:A*Y*V,6:D*X*T,9:A*Y*T,10:X*D*V,12:X*Y,
       7:A*V+D*T,11:A*T+D*V,13:Y,14:X,15:one}
    beta=[z[j]*h**u for j,u in enumerate(v)]
    H=sum(beta)
    F=sum(beta[i]*beta[j]*m[M[i]^M[j]]for i,j in combinations(range(n),2)
          if (M[i]^M[j]).bit_count()>1)//(h**f)
    def trunc(P):
        return C.from_dict({tuple(map(int,d)):q for d,q in P.terms()if d[0]<=depth})
    S=[]
    for j in masks[:6]:
        p=m[j];i=int(min(d[0]for d in p.monoms()))
        S.append(trunc(p//(h**i)))
    return C,one,B,h,z,trunc(F),trunc(H),S,trunc

def expand(M,r,v,f,Y):
    depth=-min(t[0]for t in Y)
    C,one,B,h,z,F,H,S,trunc=polynomials(M,r,v,f,depth)
    dmax=max(t[4]for t in Y)
    M0=max(2*d+sum(nu)for k,j,m,nu,d,q in Y)
    @cache
    def tensor(m):
        if not any(m):return one
        a=list(m)
        for i,t in enumerate(a):
            if t:
                a[i]-=1;return trunc(S[i]*tensor(tuple(a)))
    Y0=defaultdict(lambda:defaultdict(Q))
    for k,j,m,nu,d,q in Y:
        q=Q(q)
        n=tuple(nu)
        key=(d,M0-2*d-sum(nu),tuple(m))
        Y0[key][k+depth,0,0,j,*n]+=q
    Z=defaultdict(lambda:C.constant(0))
    for (d,w,m),T in Y0.items():
        Z[d,w]+=trunc(C.from_dict(dict(T))*tensor(m))
    P=C.constant(0)
    for (d,w),T in Z.items():
        if not T:continue
        for i in range(dmax-d):T*=len(M)-2-dmax+i-B
        for i in range(d):T=trunc(T*F)
        for i in range(w):T=trunc(T*H)
        P+=T
    assert all(d[0]==depth and sum(d[4:])==M0 for d in P.monoms())
    return dmax,P

def raw():
    D=json.loads((results/'v20backr1s_chi.json').read_text())
    active={(q,c)for q,(i,chi,*_)in enumerate(D['rows'])if chi=='-1/3'for c in range(7)}
    data=list(getlines('RV'))
    t0=time.monotonic()
    for i,T in groupby(lines(),lambda z:D['rows'][z[0]][0]):
        E,M,_=data[i];A=defaultdict(list)
        for q,col,Y in T:
            if (q,col) in active:A[q,col].extend(Y)
        for (q,col),Y in A.items():
            _,chi,r,v,f,K,w=D['rows'][q]
            e,m,pi=oriented(M,E,r)
            W=[(k,j,[a[pi.index(l)]for l in range(6)],nu,d,c)for k,j,a,nu,d,c in Y]
            dmax,P=expand(m,(-1,0,1),v,f,W)
            if not P:continue
            rr=-e.count(6)-e.count(9)
            yy=-sum(e.count(j)for j in (5,9,12,13))
            dd=2-sum(e.count(j)for j in (3,6,10,11))
            out=[]
            for key,z in P.terms():
                l,x,h,b,*nu=map(int,key)
                out.append([nu,b,x+rr,h+yy,dd-(x+rr)-1,-e.count(7),str(z)])
            yield [i,q,col,f,m,v,dmax,out]
        if i%100==0:print(i,round(time.monotonic()-t0),flush=True)
def moments():
    with gzip.open(results/'v20backr1s_all.jsonl.gz','rt',encoding='utf8')as f:
        for line in f:yield json.loads(line)
def profiles():
    A=Counter()
    for i,q,c,f,M,v,dmax,Y in moments():
        A[f,tuple(M),tuple(v),dmax]+=len(Y)
    print(sum(A.values()),len(A))
    for key,x in sorted(A.items()):print(key,x)
if __name__=='__main__':
    save_lines(results/'v20backr1s_all.jsonl.gz',raw())
    profiles()

